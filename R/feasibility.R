#' Check whether the pairwise associations are jointly feasible
#'
#' Each pairwise 2x2 table can be valid on its own while no distribution of
#' condition combinations satisfies all of them together. This function checks
#' the pairwise tables (from the crude pair rows, pooled where a pair has
#' several) and points to the pairs that conflict. Rows about combinations
#' or subgroups are checked by fitting the joint distribution, which
#' [deconflate()] does for the central estimate (up to 20 conditions).
#'
#' Two checks are available:
#' * `"triples"`: for every triple of conditions whose three pairs are all
#'   constrained, checks whether some probability of all three together
#'   makes every cell of the 2x2x2 table non-negative. This is exact for
#'   three conditions and a necessary condition in general. It needs no
#'   additional packages.
#' * `"lp"`: solves a linear programme over all 2^n combination
#'   probabilities that minimises the total absolute deviation from the
#'   pairwise joint probabilities, keeping marginals exact. A minimum of zero
#'   means the constraints are jointly feasible; otherwise the deviation
#'   needed for each pair identifies the conflicting associations. This is
#'   exact, and requires the `lpSolve` package.
#'
#' @param model A [dc_population()] or [dc_model()].
#' @param method `"auto"` (both checks if `lpSolve` is installed and the
#'   number of conditions is at most `max_lp_conditions`, otherwise triples
#'   only), `"triples"` or `"lp"`.
#' @param max_lp_conditions Largest number of conditions for the LP check.
#' @param tol Numerical tolerance.
#' @return A `dc_feasibility` object: `feasible` (`TRUE`, `FALSE`, or `NA`
#'   if only the necessary triple check ran and passed), `triples` (data
#'   frame of violating triples and their gaps), `lp` (`NULL` or a list with
#'   the minimum total deviation and per-pair deviations) and `method`.
#' @export
#' @examples
#' check_feasibility(example_supplement())
#'
#' # Three strongly linked conditions that cannot all be associated this way:
#' bad <- dc_population(
#'   dc_conditions(c("a", "b", "c"), c(0.5, 0.5, 0.5)),
#'   dc_associations(c("a", "a", "b"), c("b", "c", "c"), c(20, 20, 0.05))
#' )
#' check_feasibility(bad, method = "triples")
check_feasibility <- function(model, method = c("auto", "triples", "lp"),
                              max_lp_conditions = 14L, tol = 1e-9) {
  check_population(model)
  method <- arg_choice(method)
  ids <- model$conditions$condition
  P <- stats::setNames(model$conditions$prob, ids)
  pt <- pair_tables(model)
  triples <- triple_screen(pt, P, tol)

  run_lp <- method == "lp" ||
    (method == "auto" && length(ids) <= max_lp_conditions &&
       requireNamespace("lpSolve", quietly = TRUE))
  lp_res <- NULL
  if (run_lp) {
    if (!requireNamespace("lpSolve", quietly = TRUE)) {
      dc_stop("unsupported", "method = 'lp' requires the lpSolve package: install.packages('lpSolve').")
    }
    if (length(ids) > max_lp_conditions) {
      dc_stop("unsupported", sprintf("The LP check is limited to %d conditions (increase `max_lp_conditions`).", max_lp_conditions))
    }
    lp_res <- feasibility_lp(model, pt, P, tol)
  }

  feasible <- if (nrow(triples)) FALSE else if (!is.null(lp_res)) lp_res$feasible else NA
  structure(list(feasible = feasible, triples = triples, lp = lp_res,
                 method = if (run_lp) "lp + triples" else "triples"),
            class = "dc_feasibility")
}

# Triple screen: for every triple whose three pairs are constrained, is there
# a probability of all three that keeps the 2x2x2 table non-negative?
triple_screen <- function(pt, P, tol = 1e-9) {
  ids <- names(P)
  J <- matrix(NA_real_, length(ids), length(ids), dimnames = list(ids, ids))
  J[cbind(pt$condition1, pt$condition2)] <- pt$p11
  J[cbind(pt$condition2, pt$condition1)] <- pt$p11
  empty <- data.frame(condition1 = character(0), condition2 = character(0),
                      condition3 = character(0), gap = numeric(0), stringsAsFactors = FALSE)
  if (length(ids) < 3L) return(empty)
  cb <- utils::combn(length(ids), 3)
  a <- cb[1, ]; b <- cb[2, ]; c3 <- cb[3, ]
  pab <- J[cbind(a, b)]; pac <- J[cbind(a, c3)]; pbc <- J[cbind(b, c3)]
  Pa <- P[a]; Pb <- P[b]; Pc <- P[c3]
  lower <- pmax(0, pab + pac - Pa, pab + pbc - Pb, pac + pbc - Pc)
  upper <- pmin(pab, pac, pbc, 1 - Pa - Pb - Pc + pab + pac + pbc)
  bad <- !is.na(lower) & !is.na(upper) & lower > upper + tol
  if (!any(bad)) return(empty)
  data.frame(condition1 = ids[a[bad]], condition2 = ids[b[bad]], condition3 = ids[c3[bad]],
             gap = unname(lower[bad] - upper[bad]), stringsAsFactors = FALSE)
}

feasibility_lp <- function(model, pt, P, tol) {
  n <- length(P)
  cells <- condition_cells(n)
  cons <- pt[!is.na(pt$p11), , drop = FALSE]
  k <- nrow(cons)
  if (k == 0L) {
    return(list(feasible = TRUE, objective = 0, status = 0L, pairs = NULL))
  }
  nc <- nrow(cells)
  idx <- match(c(cons$condition1, cons$condition2), names(P))
  # Rows: total, marginals, pairs. Columns: cells, then (s+, s-) per pair.
  A <- matrix(0, 1 + n + k, nc + 2 * k)
  A[1, seq_len(nc)] <- 1
  for (i in seq_len(n)) A[1 + i, seq_len(nc)] <- cells[, i]
  for (r in seq_len(k)) {
    A[1 + n + r, seq_len(nc)] <- cells[, idx[r]] * cells[, idx[k + r]]
    A[1 + n + r, nc + 2 * r - 1] <- 1
    A[1 + n + r, nc + 2 * r] <- -1
  }
  rhs <- c(1, unname(P), cons$p11)
  obj <- c(rep(0, nc), rep(1, 2 * k))
  sol <- lpSolve::lp("min", obj, A, rep("=", nrow(A)), rhs)
  if (sol$status != 0) {
    return(list(feasible = FALSE, objective = NA_real_, status = sol$status,
                pairs = NULL))
  }
  s <- sol$solution[nc + seq_len(2 * k)]
  adj <- s[seq(2, 2 * k, 2)] - s[seq(1, 2 * k, 2)]   # achieved minus target
  pairs <- data.frame(condition1 = cons$condition1, condition2 = cons$condition2,
                      target_p11 = cons$p11, adjustment = adj,
                      stringsAsFactors = FALSE)
  pairs <- pairs[order(-abs(pairs$adjustment)), , drop = FALSE]
  rownames(pairs) <- NULL
  list(feasible = sol$objval <= tol, objective = sol$objval, status = sol$status,
       pairs = pairs)
}

#' @export
print.dc_feasibility <- function(x, ...) {
  verdict <- if (isTRUE(x$feasible)) "jointly feasible" else if (isFALSE(x$feasible))
    "NOT jointly feasible" else "no conflict found by the triple screen (necessary condition only)"
  cat(sprintf("<dc_feasibility> %s [%s]\n", verdict, x$method))
  if (nrow(x$triples)) {
    cat("\nConflicting triples:\n")
    print(utils::head(x$triples, 10), row.names = FALSE, digits = 3)
  }
  if (!is.null(x$lp) && isFALSE(x$lp$feasible) && !is.null(x$lp$pairs)) {
    cat(sprintf("\nMinimum total deviation from the pairwise tables: %.3g\n", x$lp$objective))
    cat("Pairs that must move (largest first):\n")
    p <- x$lp$pairs[abs(x$lp$pairs$adjustment) > 1e-9, , drop = FALSE]
    print(utils::head(p, 10), row.names = FALSE, digits = 3)
  }
  invisible(x)
}
