# Adjusted impacts constrained by sign -----------------------------------------
#
# deconflate(constraint = ) (design note section 25). Each single-condition
# adjusted impact must be on a stated side of no effect, or at it:
# "nonnegative" (>= 0; event impacts: HR >= 1), "nonpositive" (<= 0; HR <= 1)
# or "raw_sign" (the side of the condition's own raw estimate). Two uses:
#
# * the nearest inputs: the inputs closest to the entered ones, in units of
#   their own uncertainty, at which the constraint holds (the central
#   estimate under the constraint, and a diagnostic: which inputs must move,
#   and how far);
# * the draws: only draws in which the constraint holds are kept (the
#   inputs' distributions conditional on the constraint).
#
# Every uncertain input k is represented as in the draws, by its normal score
# z_k = qnorm(F_k(x_k)), F_k its distribution function. The nearest inputs
# minimise sum((z - z0)^2), z0 the scores of the entered values, subject to
# c(z) >= 0, c the constrained adjusted impacts (signed so that >= 0 is the
# allowed side; event impacts: the log hazard ratio). Method: sequential
# quadratic programming with a linearised constraint (a Jacobian by
# differences at every iteration; the quadratic problem solved on its dual
# by coordinate descent). Validated against scipy SLSQP in
# inst/validation/reference_v10_constraints.py.

nearest_h <- 0.05          # step of the differences, in SD
nearest_max_iter <- 20L    # iterations of the SQP
nearest_tol_z <- 1e-4      # convergence: largest change of a score between iterations
nearest_central_below <- 0.01  # central differences once the last step is below this (SD); forward before
nearest_z_max <- 5         # scores are kept within [-5, 5]
constraint_tol <- 1e-7     # a constrained value counts as at no effect within this (times its scale)
constraint_signs <- c("nonnegative", "nonpositive", "raw_sign")

#' Constraint: the sign of the adjusted impacts
#'
#' A constraint for [deconflate()]: every single-condition adjusted impact is
#' on a stated side of no effect, or at it.
#' * `"nonnegative"`: 0 or more (event impacts: an adjusted hazard ratio of
#'   1 or more). For impacts entered as losses (yield lost, days added,
#'   culling hazard ratios): no condition improves the outcome.
#' * `"nonpositive"`: 0 or less (event impacts: a hazard ratio of 1 or
#'   less). For protective factors (e.g. a vaccine) on the same scale.
#' * `"raw_sign"`: the side of no effect of the condition's own raw estimate
#'   (its row, or the pooled value of its rows; see `$adjusted$raw`), so the
#'   data set the direction, condition by condition. A condition without a raw
#'   value, or with a raw value at no effect, is not constrained.
#'
#' `deconflate(constraint = "nonnegative")` is short for
#' `deconflate(constraint = dc_constraint("nonnegative"))`. Interactions
#' (combination terms) are not constrained. Under the constraint,
#' [deconflate()] reports the central result at the nearest inputs that
#' satisfy it (see [dc_nearest_inputs()]), and keeps only the draws in which
#' it holds. See the section "Constraint on the sign of the adjusted
#' impacts" of [deconflate()].
#'
#' @param sign `"nonnegative"` (default), `"nonpositive"` or `"raw_sign"`:
#'   one value for every table, or a named vector by outcome with several
#'   impact tables (outcomes not named: `"nonnegative"`).
#' @param by_condition Signs for particular conditions, overriding `sign`: a
#'   named vector (condition id = sign, in every outcome), or a named list of
#'   such vectors by outcome, e.g. `c(VAC = "nonpositive")`.
#' @param exempt Conditions left unconstrained: condition ids (in every
#'   outcome), or a named list of condition ids by outcome.
#' @param draws How the draws under the constraint are made: `"auto"`
#'   (default: `"rejection"` when the constraint is expected to hold in at
#'   least 20% of ordinary draws, else `"targeted"`), `"targeted"` or
#'   `"rejection"`. See the section "Constraint on the sign of the adjusted
#'   impacts" of [deconflate()].
#' @param margin For targeted draws: the regions from which the draws are
#'   proposed, as widenings of the linearised limits in SDs of each
#'   constrained impact (default `c(0.1, 0.25, 0.5)`). Most draws (70%) come
#'   from the narrowest region, the rest evenly from the wider ones; every
#'   draw is checked on the full model, and the kept draws carry importance
#'   weights, so the results do not depend on the margins (only the number
#'   of runs needed does), as long as the region where the constraint holds
#'   lies within the widest one. `$constraint$draws$targeted` reports the
#'   weight from each region; a warning follows when the widest region
#'   carries much of it. A single value gives one region and equal weights.
#' @param start A saved [deconflate()] result computed with a constraint
#'   (or its [dc_nearest_inputs()]): the search for the nearest inputs
#'   starts from the inputs found there instead of the entered ones. When
#'   the model, the entered inputs and the constrained impacts are the same
#'   and the saved result is recent enough to hold the search's last
#'   linearisation (`$constraint$search`), the search is not repeated: one
#'   run checks that the constraint holds at the saved inputs. Otherwise
#'   (e.g. a sensitivity test that changes some inputs) the saved shifts,
#'   in SDs, are the starting point, and the search usually needs one or two
#'   iterations instead of several. The result is the same as without
#'   `start`, up to the search's tolerance.
#' @return A `dc_constraint` object.
#' @seealso [deconflate()], [dc_nearest_inputs()]
#' @export
#' @examples
#' dc_constraint()
#' dc_constraint("nonnegative", by_condition = c(d3 = "nonpositive"))
#' dc_constraint("raw_sign", exempt = "d2")
dc_constraint <- function(sign = "nonnegative", by_condition = NULL, exempt = NULL,
                          draws = c("auto", "targeted", "rejection"), margin = c(0.1, 0.25, 0.5), start = NULL) {
  draws <- arg_choice(draws)
  start <- constraint_start(start)
  if (!is.numeric(margin) || !length(margin) || length(margin) > 5L || anyNA(margin) || any(!is.finite(margin)) ||
      any(margin < 0) || anyDuplicated(margin)) {
    dc_stop("input", "`margin` must be one to five different numbers of 0 or more (SDs of each constrained impact).")
  }
  margin <- sort(margin)
  bad_sign <- function(x) !is.character(x) || !length(x) || anyNA(x) || !all(x %in% constraint_signs)
  if (bad_sign(sign)) {
    dc_stop("input", "`sign` must be \"nonnegative\", \"nonpositive\" or \"raw_sign\": one value, or one per outcome (a named vector).")
  }
  if (length(sign) > 1L && (is.null(names(sign)) || any(!nzchar(names(sign))))) {
    dc_stop("input", "With several values, `sign` is named by outcome, e.g. sign = c(yield = \"nonnegative\", gain = \"nonpositive\").")
  }
  named_signs <- function(v) !bad_sign(unlist(v)) && !is.null(names(v)) && all(nzchar(names(v)))
  if (!is.null(by_condition)) {
    ok <- if (is.list(by_condition)) {
      !is.null(names(by_condition)) && all(nzchar(names(by_condition))) && all(vapply(by_condition, named_signs, logical(1)))
    } else {
      named_signs(by_condition)
    }
    if (!ok) {
      dc_stop("input", "`by_condition` must be a named vector of signs (condition id = \"nonnegative\", \"nonpositive\" or \"raw_sign\"), or a named list of such vectors by outcome.")
    }
  }
  if (!is.null(exempt)) {
    ok <- if (is.list(exempt)) {
      !is.null(names(exempt)) && all(nzchar(names(exempt))) &&
        all(vapply(exempt, function(e) is.character(e) && !anyNA(e), logical(1)))
    } else {
      is.character(exempt) && !anyNA(exempt)
    }
    if (!ok) {
      dc_stop("input", "`exempt` must be condition ids (exempt in every outcome) or a named list of condition ids by outcome.")
    }
  }
  structure(list(sign = sign, by_condition = by_condition, exempt = exempt, draws = draws, margin = margin,
                 start = start),
            class = "dc_constraint")
}

# The `start` of dc_constraint(): from a saved result with a constraint (or
# its dc_nearest_inputs()), the shifts of the nearest inputs (SDs, by key)
# and, when saved, the search's last linearisation (search_info()).
constraint_start <- function(start) {
  if (is.null(start)) return(NULL)
  near <- if (inherits(start, "dc_nearest")) start else start$constraint$nearest
  if (!inherits(near, "dc_nearest") || is.null(near$inputs) || !nrow(near$inputs)) {
    dc_stop("input", "`start` must be a deconflate() result computed with a constraint (or its dc_nearest_inputs()), in which some input moved.")
  }
  list(shift = stats::setNames(near$inputs$shift_sd, near$inputs$key),
       search = if (!inherits(start, "dc_nearest")) start$constraint$search)
}

# "nonnegative (event impacts: HR >= 1)" and the like, for messages.
sign_text <- function(s) {
  switch(s,
    nonnegative = "nonnegative (event impacts: hazard ratio of 1 or more)",
    nonpositive = "nonpositive (event impacts: hazard ratio of 1 or less)",
    raw_sign = "on the side of no effect of each condition's raw estimate")
}

# The expected share of ordinary draws that satisfy the constraint, in words
# ("0.12%", "fewer than 1 in 20,000").
expected_text <- function(e) {
  if (!is.finite(e %||% NA_real_)) return("an unknown share")
  if (e <= 0) return(sprintf("fewer than 1 in %s", format(linear_n, big.mark = ",")))
  sprintf("about %.2g%%", 100 * e)
}

# A one-line description of a constraint.
constraint_text <- function(x) {
  s <- x$sign
  base <- if (is.null(names(s))) sprintf("adjusted impacts %s", sign_text(s[[1]])) else
    paste(sprintf("%s: %s", names(s), vapply(s, sign_text, character(1))), collapse = "; ")
  extra <- c(if (length(x$by_condition)) "signs set by condition", if (length(x$exempt)) "exempt conditions")
  if (length(extra)) base <- sprintf("%s; %s", base, paste(extra, collapse = ", "))
  base
}

#' @export
print.dc_constraint <- function(x, ...) {
  cat_wrapped(sprintf("Constraint on the sign of the adjusted impacts: %s.", constraint_text(x)))
  bd <- x$by_condition
  if (length(bd)) {
    txt <- if (is.list(bd)) {
      paste(sprintf("%s: %s", names(bd), vapply(bd, function(v) paste(sprintf("%s %s", names(v), v), collapse = ", "),
                                                 character(1))), collapse = "; ")
    } else paste(sprintf("%s %s", names(bd), bd), collapse = ", ")
    cat_wrapped(sprintf("By condition: %s.", txt))
  }
  ex <- x$exempt
  if (length(ex)) {
    txt <- if (is.list(ex)) paste(sprintf("%s: %s", names(ex), vapply(ex, paste, character(1), collapse = ", ")), collapse = "; ") else
      paste(ex, collapse = ", ")
    cat_wrapped(sprintf("Exempt: %s.", txt))
  }
  if (!is.null(x$start)) {
    cat_wrapped(sprintf("Search starts from a saved result (%d inputs).", length(x$start$shift)))
  }
  invisible(x)
}

# The `constraint` argument of deconflate(): NULL, a sign or a
# dc_constraint.
check_constraint <- function(constraint) {
  if (is.null(constraint)) return(NULL)
  if (is.character(constraint) && length(constraint) == 1L && constraint %in% constraint_signs) {
    return(dc_constraint(constraint))
  }
  if (inherits(constraint, "dc_constraint")) return(constraint)
  dc_stop("input", "`constraint` must be NULL, \"nonnegative\", \"nonpositive\", \"raw_sign\" or dc_constraint(...).")
}

# The side of no effect of each condition's raw estimate (+1, -1; 0 or NA:
# none), from a central result's $adjusted.
raw_directions <- function(res) {
  a <- res$adjusted
  a <- a[a$kind == "condition", , drop = FALSE]
  if (inherits(res, "dc_event_result")) {
    m <- ifelse(is.na(a$measure), "HR", a$measure)
    v <- vapply(seq_len(nrow(a)), function(i) if (is.finite(a$raw[i])) event_scale(a$raw[i], m[i]) else NA_real_,
                numeric(1))
  } else {
    v <- a$raw
  }
  stats::setNames(sign(v), a$condition)
}

# The constrained quantities: one row per outcome and condition, with the name
# of its quantity in a run's quantities (result_quantities(); with several
# outcomes prefixed "<outcome>:"), its sign (+1: nonnegative, -1:
# nonpositive) and whether it is compared on the log scale (event impacts:
# log hazard ratio). `models`: named list of models; `prefix`: several
# outcomes; `raws`: raw_directions() of each outcome's central result (for
# "raw_sign"), named as `models`.
constraint_targets <- function(constraint, models, prefix = TRUE, raws = NULL) {
  nm <- names(models)
  sg <- constraint$sign
  bd <- constraint$by_condition
  ex <- constraint$exempt
  if (!prefix && length(sg) > 1L) dc_stop("input", "With one impact table, `sign` is one value.")
  check_outcomes <- function(x, arg) {
    if (prefix && !is.null(names(x)) && (is.list(x) || identical(arg, "sign"))) {
      bad <- setdiff(names(x), nm)
      if (length(bad)) dc_stop("input", sprintf("`%s` names outcomes that are not impact tables of the model: %s.", arg, join_and(bad)))
    }
  }
  check_outcomes(sg, "sign")
  if (is.list(bd)) check_outcomes(bd, "by_condition")
  if (is.list(ex)) check_outcomes(ex, "exempt")
  if (!prefix && is.list(ex)) ex <- unlist(ex, use.names = FALSE)
  if (!prefix && is.list(bd)) bd <- unlist(unname(bd))
  ids <- models[[1]]$conditions$condition
  bad <- setdiff(c(if (is.list(ex)) unlist(ex, use.names = FALSE) else ex,
                   if (is.list(bd)) unlist(lapply(bd, names), use.names = FALSE) else names(bd)), ids)
  if (length(bad)) dc_stop("input", sprintf("`exempt` or `by_condition` names conditions that are not in the model: %s.", join_and(unique(bad))))
  rows <- lapply(nm, function(o) {
    m <- models[[o]]
    event <- impact_kind(m$impacts) == "event"
    base <- if (is.null(names(sg)) || !prefix) sg[[1]] else if (o %in% names(sg)) sg[[o]] else "nonnegative"
    exo <- if (is.list(ex)) ex[[o]] else ex
    bdo <- if (is.list(bd)) bd[[o]] else bd
    d <- setdiff(ids, exo)
    if (!length(d)) return(NULL)
    s <- stats::setNames(rep(base, length(d)), d)
    hit <- intersect(names(bdo), d)
    s[hit] <- bdo[hit]
    dirn <- vapply(d, function(x) {
      switch(s[[x]], nonnegative = 1, nonpositive = -1, {
        r <- raws[[o]][x]
        if (is.null(r) || !length(r) || is.na(r) || r == 0) NA_real_ else unname(r)
      })
    }, numeric(1))
    keep <- !is.na(dirn)
    if (!any(keep)) return(NULL)
    data.frame(outcome = if (prefix) o else NA_character_, condition = d[keep],
               quantity = paste0(if (prefix) paste0(o, ":") else "", "adjusted:", d[keep]),
               sign = unname(dirn[keep]), log = event, rule = unname(s[keep]), stringsAsFactors = FALSE)
  })
  tg <- do.call(rbind, rows)
  if (is.null(tg) || !nrow(tg)) dc_stop("input", "No condition is constrained (all exempt, or without a raw value for \"raw_sign\").")
  rownames(tg) <- NULL
  tg
}

# The constrained values of a run's quantities `q` (>= 0 where the
# constraint holds; NA where a quantity is missing or not finite).
constraint_values <- function(q, tg) {
  v <- unname(q[tg$quantity])
  out <- ifelse(tg$log, tg$sign * suppressWarnings(log(v)), tg$sign * v)
  out[!is.finite(out)] <- NA_real_
  out
}

# Does the constraint hold for a run's quantities? A logical per target, for
# the draws (NA counts as not holding).
constraint_holds <- function(q, tg) {
  cv <- constraint_values(q, tg)
  !is.na(cv) & cv >= 0
}

# min ||d||^2 subject to J d >= b, on its dual: d = J' lambda with lambda >= 0
# maximising b'lambda - lambda'G lambda / 2 (G = J J'), by coordinate
# descent. Constraints that no input moves (a zero row of J) are reported in
# `stuck` when they are violated (b > 0).
qp_min_norm <- function(J, b, max_sweeps = 100000L, tol = 1e-13) {
  m <- length(b)
  G <- J %*% t(J)
  dg <- diag(G)
  scale <- max(abs(dg), 1)
  lam <- numeric(m)
  stuck <- which(dg <= 1e-14 * scale & b > 0)
  converged <- FALSE
  for (s in seq_len(max_sweeps)) {
    old <- lam
    for (i in seq_len(m)) {
      if (dg[i] <= 1e-14 * scale) next
      lam[i] <- max(0, lam[i] + (b[i] - sum(G[i, ] * lam)) / dg[i])
    }
    if (max(abs(lam - old)) <= tol * max(1, max(abs(lam)))) {
      converged <- TRUE
      break
    }
  }
  list(d = drop(t(J) %*% lam), lambda = lam, converged = converged, stuck = stuck)
}

# The normal score of each input's value (clamped to [-z_max, z_max]; 0 when
# it cannot be computed), and back.
input_scores <- function(specs, x) {
  vapply(names(specs), function(k) {
    z <- tryCatch(stats::qnorm(specs[[k]]$p(x[[k]])), error = function(e) NA_real_)
    if (is.na(z)) 0 else min(max(z, -nearest_z_max), nearest_z_max)
  }, numeric(1))
}
score_inputs <- function(specs, z, x0) {
  x <- x0
  for (k in names(z)) x[[k]] <- specs[[k]]$q(stats::pnorm(z[[k]]))
  x
}

# The nearest inputs at which the constraint holds.
# `specs`: the distributions of the draws (named by key); `x0`: the entered
# value of every key; `evaluate(x)`: the run's quantities for inputs `x`
# (every key), or a condition if the run fails; `tg`: the targets.
# Returns z0, z, x (named), the constrained values before and after, the
# quantities at the solution, the iterations, the number of runs, whether
# it converged, and a message when it did not.
nearest_inputs <- function(specs, x0, evaluate, tg, start = NULL, cl = NULL) {
  movable <- names(specs)[!vapply(specs, function(d) identical(d$type, "fixed"), logical(1))]
  specs_m <- specs[movable]
  z0 <- input_scores(specs_m, x0)
  n_runs <- 0L
  cval <- function(z) {
    n_runs <<- n_runs + 1L
    q <- evaluate(score_inputs(specs_m, z, x0))
    if (inherits(q, "condition")) return(NULL)
    list(c = constraint_values(q, tg), q = q)
  }
  r0 <- cval(z0)
  if (is.null(r0) || anyNA(r0$c)) {
    return(list(z0 = z0, z = z0, x = x0, c0 = if (!is.null(r0)) r0$c, c = if (!is.null(r0)) r0$c, q = r0$q,
                iterations = 0L, runs = n_runs, converged = FALSE,
                message = "the model could not be adjusted at the entered inputs"))
  }
  tol_c <- constraint_tol * max(abs(r0$c), 1)
  J_last <- NULL
  # What identifies the problem for a later dc_constraint(start = ): the
  # entered values and the distributions (two quantiles) of the inputs that
  # move.
  x0m <- unlist(x0[movable])
  fp <- vapply(specs_m, function(s) s$q(c(0.1, 0.9)), numeric(2))
  out <- function(z, r, it, ok, msg = NULL) {
    list(z0 = z0, z = z, x = score_inputs(specs_m, z, x0), c0 = r0$c, c = r$c, q = r$q,
         iterations = it, runs = n_runs, converged = ok, message = msg, keys = movable, J = J_last,
         x0m = x0m, fp = fp)
  }
  if (all(r0$c >= -tol_c)) return(out(z0, r0, 0L, TRUE))
  if (!length(movable)) return(out(z0, r0, 0L, FALSE, "no input has a distribution"))
  t_start <- Sys.time()
  progress(sprintf("Nearest inputs: %d uncertain inputs; %d constrained impacts on the wrong side of no effect (largest gap %s).",
                   length(movable), sum(r0$c < -tol_c), fmt_num(max(-r0$c), 3)))
  zc <- z0
  rc <- r0
  last_step <- Inf
  # A saved result (dc_constraint(start = )): start from its shifts. The
  # same problem with its last linearisation saved: done, if the constraint
  # holds there. Otherwise central differences from the first iteration
  # (the start is near the solution).
  if (!is.null(start)) {
    common <- intersect(names(start$shift), movable)
    zs <- z0
    zs[common] <- pmin(pmax(z0[common] + start$shift[common], -nearest_z_max), nearest_z_max)
    rs <- if (length(common)) cval(zs)
    if (!is.null(rs) && !anyNA(rs$c)) {
      # The same problem: the same inputs that move, entered values,
      # distributions and targets, and the same constrained values at the
      # saved inputs (which also catches changed inputs without a
      # distribution).
      sv <- start$search
      same <- !is.null(sv$J) && identical(sv$keys, movable) && identical(sv$quantity, tg$quantity) &&
        identical(sv$sign, tg$sign) && length(sv$x0m) == length(x0m) &&
        isTRUE(all(abs(sv$x0m - x0m) <= 1e-12 * pmax(1, abs(x0m)))) &&
        identical(dim(sv$fp), dim(fp)) && isTRUE(all(abs(sv$fp - fp) <= 1e-12 * pmax(1, abs(fp)))) &&
        length(sv$c) == length(rs$c) && isTRUE(all(abs(sv$c - rs$c) <= 1e-6 * pmax(1, abs(sv$c))))
      if (same && all(rs$c >= -tol_c)) {
        J_last <- sv$J
        progress("  the saved nearest inputs satisfy the constraint (the same inputs): search not repeated.")
        return(out(zs, rs, 0L, TRUE, "the nearest inputs of the saved result (search not repeated)"))
      }
      progress(sprintf("  starting from the saved result (%d of %d inputs; largest gap there %s).",
                       length(common), length(movable), fmt_num(max(0, -rs$c), 3)))
      zc <- zs
      rc <- rs
      last_step <- 0
    } else {
      progress("  the model could not be adjusted at the saved inputs: starting from the entered inputs.")
    }
  }
  # With a cluster, the differences run on its workers (see parallel.R).
  if (!is.null(cl)) {
    f_run <- search_runner(specs_m, x0, evaluate)
    cluster_set(cl, f_run)
  }
  for (it in seq_len(nearest_max_iter)) {
    # Jacobian by differences: forward while the steps are large, central
    # near the solution (one-sided where a run fails).
    both <- last_step < nearest_central_below
    J <- matrix(0, length(tg$quantity), length(movable))
    if (!is.null(cl)) {
      J <- parallel_jacobian(cl, f_run, zc, rc, movable, both, tg, t_start, cval)
      n_runs <- n_runs + attr(J, "runs")
      attr(J, "runs") <- NULL
    } else for (j in seq_along(movable)) {
      if (j %% 50L == 0L) progress(sprintf("    differences: %d of %d inputs (%s)", j, length(movable), elapsed(t_start)))
      zp <- zc
      zm <- zc
      zp[j] <- min(zc[j] + nearest_h, nearest_z_max + nearest_h)
      zm[j] <- max(zc[j] - nearest_h, -nearest_z_max - nearest_h)
      rp <- cval(zp)
      rm <- if (both || is.null(rp) || anyNA(rp$c)) cval(zm)
      J[, j] <- if (!is.null(rp) && !is.null(rm) && !anyNA(rp$c) && !anyNA(rm$c)) {
        (rp$c - rm$c) / (zp[j] - zm[j])
      } else if (!is.null(rp) && !anyNA(rp$c)) {
        (rp$c - rc$c) / (zp[j] - zc[j])
      } else if (!is.null(rm) && !anyNA(rm$c)) {
        (rc$c - rm$c) / (zc[j] - zm[j])
      } else 0
    }
    J_last <- J
    # The quadratic problem in d = z - z0: J d >= J (zc - z0) - c(zc).
    qp <- qp_min_norm(J, drop(J %*% (zc - z0)) - rc$c)
    if (length(qp$stuck)) {
      who <- tg_label(tg[qp$stuck, , drop = FALSE])
      return(out(zc, rc, it, FALSE, sprintf("no uncertain input moves the adjusted impact of %s", who)))
    }
    zn <- pmin(pmax(z0 + qp$d, -nearest_z_max), nearest_z_max)
    names(zn) <- movable
    rn <- cval(zn)
    step <- 1
    while ((is.null(rn) || anyNA(rn$c)) && step > 1 / 1024) {
      step <- step / 2
      zn <- zc + step * (z0 + qp$d - zc)
      rn <- cval(zn)
    }
    if (is.null(rn) || anyNA(rn$c)) {
      return(out(zc, rc, it, FALSE, "the model could not be adjusted at the inputs of the next step"))
    }
    last_step <- max(abs(zn - zc))
    done <- all(rn$c >= -tol_c) && last_step < nearest_tol_z
    progress(sprintf("  iteration %d: step %s SD, distance %s SD, largest gap %s; %d runs, %s",
                     it, fmt_num(last_step, 3), fmt_num(sqrt(sum((zn - z0)^2)), 3),
                     fmt_num(max(0, -rn$c), 3), n_runs, elapsed(t_start)))
    zc <- zn
    rc <- rn
    if (done) return(out(zc, rc, it, TRUE))
  }
  ok <- all(rc$c >= -tol_c)
  out(zc, rc, nearest_max_iter, ok,
      if (ok) sprintf("the inputs still moved after %d iterations (the constraint holds)", nearest_max_iter) else
        sprintf("the constraint still fails after %d iterations", nearest_max_iter))
}

# The function that runs the model at scores `z` of the inputs that move
# (for the workers of a cluster): the run's quantities, or the condition.
search_runner <- function(specs_m, x0, evaluate) {
  force(specs_m)
  force(x0)
  force(evaluate)
  function(z) evaluate(score_inputs(specs_m, z, x0))
}

# The Jacobian of the constrained values by differences at `zc` (values
# `rc`), the runs shared out among the workers of `cl`, in blocks of 50
# inputs (with progress lines); attribute "runs": the number of runs.
# One-sided where a run fails, as in nearest_inputs(); a failed forward
# run with forward differences gets a backward run (here, on one core).
parallel_jacobian <- function(cl, f_run, zc, rc, movable, both, tg, t_start, cval) {
  J <- matrix(0, length(tg$quantity), length(movable))
  runs <- 0L
  to_c <- function(q) {
    if (inherits(q, "condition")) return(NULL)
    cv <- constraint_values(q, tg)
    if (anyNA(cv)) NULL else cv
  }
  blocks <- split(seq_along(movable), ceiling(seq_along(movable) / 50))
  for (bl in blocks) {
    pts <- list()
    for (j in bl) {
      zp <- zc
      zp[j] <- min(zc[j] + nearest_h, nearest_z_max + nearest_h)
      pts[[length(pts) + 1L]] <- zp
      if (both) {
        zm <- zc
        zm[j] <- max(zc[j] - nearest_h, -nearest_z_max - nearest_h)
        pts[[length(pts) + 1L]] <- zm
      }
    }
    out <- lapply(cluster_map(cl, pts, f_run), to_c)
    runs <- runs + length(pts)
    per <- if (both) 2L else 1L
    for (i in seq_along(bl)) {
      j <- bl[i]
      cp <- out[[per * (i - 1L) + 1L]]
      cm <- if (both) out[[per * i]]
      hp <- min(zc[j] + nearest_h, nearest_z_max + nearest_h) - zc[j]
      hm <- zc[j] - max(zc[j] - nearest_h, -nearest_z_max - nearest_h)
      if (is.null(cp) && !both) {
        zm <- zc
        zm[j] <- zc[j] - hm
        rm <- cval(zm)  # counted by cval() itself
        cm <- if (!is.null(rm) && !anyNA(rm$c)) rm$c
      }
      J[, j] <- if (!is.null(cp) && !is.null(cm)) {
        (cp - cm) / (hp + hm)
      } else if (!is.null(cp)) {
        (cp - rc$c) / hp
      } else if (!is.null(cm)) {
        (rc$c - cm) / hm
      } else 0
    }
    if (max(bl) %% 50L == 0L) progress(sprintf("    differences: %d of %d inputs (%s)", max(bl), length(movable), elapsed(t_start)))
  }
  attr(J, "runs") <- runs
  J
}

# "SCK" or "SCK (yield)" for targets.
tg_label <- function(tg) {
  join_and(ifelse(is.na(tg$outcome), tg$condition, sprintf("%s (%s)", tg$condition, tg$outcome)))
}

# Labels of the inputs of the draws: as input_labels(), with between-study
# deviates and, with several outcomes, the outcome's keys mapped to its
# model. `models`: named list; `keymap`: as in outcome_specs() (NULL: one
# model).
constraint_input_labels <- function(keys, models, keymap = NULL, risk_kinds = NULL) {
  first <- models[[1]]
  vapply(keys, function(k) {
    if (startsWith(k, "between:")) {
      rest <- substring(k, 9L)
      parts <- strsplit(rest, ":", fixed = TRUE)[[1]]
      if (parts[1] == "associations") return(sprintf("between-study deviate, association rows %s", row_ranges(parts[2])))
      if (length(parts) == 3L) return(sprintf("%s: between-study deviate, impact rows %s", parts[2], row_ranges(parts[3])))
      return(sprintf("between-study deviate, impact rows %s", row_ranges(parts[2])))
    }
    if (!is.null(keymap)) {
      for (o in names(keymap)) {
        km <- keymap[[o]]
        if (k %in% names(km)) {
          return(paste0(o, ": ", input_labels(models[[o]], unname(km[k]), risk_kinds[[o]] %||% "overall")))
        }
      }
    }
    input_labels(first, k, (risk_kinds %||% list("overall"))[[1]] %||% "overall")
  }, character(1), USE.NAMES = FALSE)
}

# The dc_nearest object: the inputs that move, the constrained values, the
# distance.
nearest_object <- function(nr, tg, specs, x0, labels) {
  keys <- nr$keys %||% character(0)
  shift <- nr$z[keys] - nr$z0[keys]
  tab <- data.frame(key = keys, input = labels[match(keys, names(labels))],
                    entered = unname(unlist(x0[keys])), nearest = unname(unlist(nr$x[keys])),
                    shift_sd = unname(shift), stringsAsFactors = FALSE)
  tab <- tab[order(-abs(tab$shift_sd)), , drop = FALSE]
  rownames(tab) <- NULL
  back <- function(cv) {
    if (is.null(cv)) return(rep(NA_real_, nrow(tg)))
    ifelse(tg$log, exp(tg$sign * cv), tg$sign * cv)
  }
  # Held at no effect: on the wrong side at the entered inputs, and at
  # no effect (to 1e-5 of its scale) at the nearest inputs.
  c0 <- nr$c0 %||% rep(NA_real_, nrow(tg))
  c1 <- nr$c %||% rep(NA_real_, nrow(tg))
  tol_c <- 1e-5 * max(abs(c0), 1, na.rm = TRUE)
  imp <- data.frame(outcome = tg$outcome, condition = tg$condition, measure = ifelse(tg$log, "HR", "impact"),
                    entered_inputs = back(nr$c0), nearest_inputs = back(nr$c),
                    at_no_effect = !is.na(c1) & abs(c1) <= tol_c & !is.na(c0) & c0 < -tol_c,
                    stringsAsFactors = FALSE)
  if (all(is.na(imp$outcome))) imp$outcome <- NULL
  structure(list(inputs = tab, impacts = imp,
                 distance = sqrt(sum(shift^2)), largest = if (length(shift)) max(abs(shift)) else 0,
                 converged = nr$converged, iterations = nr$iterations, runs = nr$runs,
                 message = nr$message),
            class = "dc_nearest")
}

#' The nearest inputs at which the constraint holds
#'
#' The inputs closest to the entered ones, each measured in SDs of its own
#' uncertainty, at which every constrained adjusted impact is on its side of
#' no effect (see [dc_constraint()]). It tells whether the evidence is
#' consistent with the constraint: if every input moves by less than about
#' 1 SD, adjusted impacts on the wrong side are within the uncertainty of the
#' inputs; if some input must move by 2 SD or more, the
#' inputs conflict with the constraint, and the inputs that move most are
#' where to look (study population, definition, adjustment).
#'
#' @details
#' Each uncertain input `x` (an input with a distribution, a between-study
#' deviate of pooled rows, the overall risk) is represented by its normal
#' score `z = qnorm(F(x))`, `F` its distribution function, as in the draws.
#' The nearest inputs minimise the sum of squared changes of the scores from
#' those of the entered values, subject to the constraint; the result is the
#' most likely set of inputs, under their distributions, at which the
#' constraint holds. Inputs without a distribution stay fixed. The problem is
#' solved by sequential quadratic programming (the constraint linearised by
#' central differences at each iteration), with every outcome together when
#' there are several (they share the prevalences and associations).
#'
#' @param x A [deconflate()] result computed with `constraint`.
#' @param all Show every input (default: those that move by at least 0.01
#'   SD).
#' @return A `dc_nearest` object: `inputs` (key, label, entered and nearest
#'   value, `shift_sd`), `impacts` (each constrained adjusted impact at the
#'   entered and at the nearest inputs, and whether it is held at no
#'   effect), `distance` (square root of the sum of squared shifts),
#'   `largest` (the largest absolute shift), `converged`, `iterations`,
#'   `runs` and `message`. When no inputs within reach satisfy the
#'   constraint (typically because an input that must move has no
#'   distribution), also `single`: for each impact on the wrong side of no
#'   effect, the inputs that would, each on its own with the other inputs
#'   as entered, bring it to no effect (up to five per condition, the
#'   smallest relative change first; inputs with and without a
#'   distribution): `input`, `key`, `entered`, `needed`, `shift_sd` (inputs
#'   with a distribution) and `distribution`.
#' @seealso [deconflate()], [dc_constraint()]
#' @export
dc_nearest_inputs <- function(x, all = FALSE) {
  nr <- x$constraint$nearest
  if (is.null(nr)) {
    dc_stop("input", "This result has no constraint: run deconflate(..., constraint = \"nonnegative\") (or another sign) first.")
  }
  if (!all) nr$inputs <- nr$inputs[abs(nr$inputs$shift_sd) >= 0.01, , drop = FALSE]
  nr
}

# "3,4,5,6,9" -> "3-6, 9".
row_ranges <- function(txt) {
  r <- suppressWarnings(sort(as.integer(strsplit(txt, ",", fixed = TRUE)[[1]])))
  if (!length(r) || anyNA(r)) return(txt)
  brk <- c(0L, which(diff(r) != 1L), length(r))
  paste(vapply(seq_len(length(brk) - 1L), function(i) {
    a <- r[brk[i] + 1L]
    b <- r[brk[i + 1L]]
    if (a == b) as.character(a) else sprintf("%d-%d", a, b)
  }, character(1)), collapse = ", ")
}

#' @export
print.dc_nearest <- function(x, digits = 3, n = 15L, ...) {
  fmt <- function(v) fmt_num(v, digits, na = "NA")
  im <- x$impacts
  held <- im[im$at_no_effect, , drop = FALSE]
  lab <- if (!is.null(held$outcome)) sprintf("%s (%s)", held$condition, held$outcome) else held$condition
  if (!nrow(held) && x$distance == 0) {
    cat_wrapped("Nearest inputs: the constraint holds at the entered inputs; no input moves.")
    return(invisible(x))
  }
  cat_wrapped(sprintf("Nearest inputs at which the constraint holds: distance %s SD, largest shift %s SD%s.",
                      fmt(x$distance), fmt(x$largest),
                      if (nrow(held)) sprintf("; held at no effect: %s", join_and(lab)) else ""))
  if (!isTRUE(x$converged)) {
    cat_wrapped(sprintf("Not converged: %s.", x$message %||% "see $message"))
  } else if (!is.null(x$message)) {
    cat_wrapped(sprintf("Search: %s.", x$message))
  }
  tab <- x$inputs
  if (nrow(tab)) {
    cat("\n")
    top <- tab[seq_len(min(n, nrow(tab))), , drop = FALSE]
    show <- data.frame(shift_sd = sprintf("%+.2f", top$shift_sd), entered = fmt(top$entered),
                       nearest = fmt(top$nearest), input = top$input, stringsAsFactors = FALSE)
    print(show, row.names = FALSE, right = FALSE)
    if (nrow(tab) > n) {
      cat_wrapped(sprintf("... and %d more inputs, each moving by %s SD or less (all in $inputs; print(x, n = ) for more).",
                          nrow(tab) - n, fmt(max(abs(tab$shift_sd[-seq_len(n)])))))
    }
  }
  cat("\n")
  ch <- im[!is.na(im$entered_inputs) & !is.na(im$nearest_inputs) &
             abs(im$nearest_inputs - im$entered_inputs) > 1e-9 * pmax(1, abs(im$entered_inputs)), , drop = FALSE]
  if (nrow(ch)) {
    cat("Adjusted results (entered inputs -> nearest inputs):\n")
    for (i in seq_len(nrow(ch))) {
      who <- if (!is.null(ch$outcome)) sprintf("%s (%s)", ch$condition[i], ch$outcome[i]) else ch$condition[i]
      cat(sprintf("  %s: %s%s -> %s\n", who, if (ch$measure[i] == "HR") "HR " else "", fmt(ch$entered_inputs[i]),
                  fmt(ch$nearest_inputs[i])))
    }
  }
  s <- x$single
  if (!is.null(s) && nrow(s)) {
    cat("\n")
    cat_wrapped("Single inputs that would, on their own (the other inputs as entered), bring each impact on the wrong side of no effect to no effect:", exdent = 0L)
    who <- if (!is.null(s$outcome)) sprintf("%s (%s)", s$condition, s$outcome) else s$condition
    show <- data.frame(condition = who, input = s$input, entered = fmt(s$entered), needed = fmt(s$needed),
                       shift_sd = ifelse(s$distribution, sprintf("%+.2f", s$shift_sd), "no distribution"),
                       stringsAsFactors = FALSE)
    print_blocks(show, keep = c("condition", "input"))
  } else if (!isTRUE(x$converged) && !is.null(x$single)) {
    cat_wrapped("No single input within its range brings the impacts on the wrong side of no effect to no effect.")
  }
  invisible(x)
}

# The central result at the nearest inputs: the adjusted values,
# contributions and totals of `res_c` (a run at the nearest inputs) in
# `res`, keeping the raw values and every other part of `res` (the
# estimates and heterogeneity describe the entered inputs). The result at
# the entered inputs is kept in `$unconstrained`.
merge_constrained <- function(res, res_c) {
  event <- inherits(res, "dc_event_result")
  res$unconstrained <- unclass(res)[intersect(c("adjusted", "contributions", "totals", "attributable"), names(res))]
  a <- res$adjusted
  ac <- res_c$adjusted
  k <- match(a$condition, ac$condition)
  cols <- intersect(c("adjusted", "ratio", "odds_ratio", "risk_alone", "rr_alone", "rd_alone", "or_alone"),
                    intersect(names(a), names(ac)))
  for (cc in cols) a[[cc]] <- ac[[cc]][k]
  if (event) {
    comp <- ifelse(a$measure %in% c("HR", "rate_ratio"), a$adjusted,
                   ifelse(a$measure == "RR", a$rr_alone, ifelse(a$measure == "OR", a$or_alone, a$rd_alone)))
    a$change <- ifelse(a$kind == "condition" & is.finite(comp) & !is.na(a$raw) & a$raw != 0, comp / a$raw - 1, NA_real_)
  } else {
    a$change <- ifelse(a$kind == "condition" & !is.na(a$raw) & a$raw != 0, a$adjusted / a$raw - 1, NA_real_)
  }
  res$adjusted <- a
  if (!is.null(res_c$contributions)) {
    cc <- res_c$contributions
    if (!is.null(res$contributions$raw_contribution)) {
      cc$raw_contribution <- res$contributions$raw_contribution[match(cc$condition, res$contributions$condition)]
    }
    res$contributions <- cc
  }
  if (!is.null(res$totals) && !is.null(res_c$totals)) {
    for (cc in setdiff(names(res_c$totals), "raw_total")) res$totals[[cc]] <- res_c$totals[[cc]]
  }
  if (event && !is.null(res_c$attributable)) {
    raw_ar <- res$attributable$summary$raw_attributable
    res$attributable <- res_c$attributable
    if (!is.null(raw_ar)) res$attributable$summary$raw_attributable <- raw_ar
    res$overall_risk <- res_c$overall_risk %||% res$overall_risk
  }
  if (!is.null(res_c$theta)) res$theta <- res_c$theta
  if (!is.null(res_c$level)) res$level <- res_c$level
  res
}

# Notes of a constrained result.
constraint_notes <- function(nr, dr_con = NULL, constraint = NULL) {
  what <- if (is.null(constraint)) "sign of the adjusted impacts" else constraint_text(constraint)
  im <- nr$impacts
  held <- im[im$at_no_effect, , drop = FALSE]
  lab <- if (!is.null(held$outcome)) sprintf("%s (%s)", held$condition, held$outcome) else held$condition
  out <- if (!nrow(held) && nr$distance == 0) {
    sprintf("Constraint (%s): it holds at the entered inputs, so the central result is unchanged.", what)
  } else {
    sprintf("Constraint (%s): the central result is at the nearest inputs at which it holds (distance %s SD, largest shift %s SD; see dc_nearest_inputs())%s.",
            what, fmt_num(nr$distance, 3), fmt_num(nr$largest, 3),
            if (nrow(held)) sprintf("; held at no effect: %s", join_and(lab)) else "")
  }
  if (!isTRUE(nr$converged)) out <- c(out, sprintf("The nearest inputs were not found exactly: %s.", nr$message %||% ""))
  if (!is.null(dr_con)) {
    out <- c(out, if (identical(dr_con$method, "targeted")) {
      tw <- dr_con$targeted
      mix <- if (!is.null(tw) && length(tw$margins) > 1L) {
        sprintf(" Proposed from regions widened by %s SD (%s of the draws); weighted (effective number of draws %.0f), with %.1f%% of the weight beyond the narrowest region and %.1f%% in the widest.",
                paste(format(tw$margins), collapse = ", "), paste(sprintf("%.0f%%", 100 * tw$proposals / max(1, sum(tw$proposals))), collapse = ", "),
                tw$ess, 100 * (1 - tw$weight[1]), 100 * tw$weight[length(tw$weight)])
      } else ""
      sprintf("Draws: targeted at the inputs that satisfy the constraint (linearised near the nearest inputs; %s of ordinary draws would satisfy it); %d of %d (%.0f%%) passed the check on the full model and were kept.%s",
              expected_text(dr_con$expected), dr_con$n_kept, dr_con$n_evaluated, 100 * dr_con$acceptance, mix)
    } else {
      sprintf("Draws: %d of %d (%.0f%%) satisfied the constraint and were kept.",
              dr_con$n_kept, dr_con$n_evaluated, 100 * dr_con$acceptance)
    })
  }
  out
}

# Warn when few draws satisfy the constraint.
constraint_draw_warning <- function(dr_con, n_draws) {
  if (is.null(dr_con)) return(invisible(NULL))
  v <- dr_con$violations
  top <- if (length(v)) {
    v <- sort(v[v > 0], decreasing = TRUE)
    if (length(v)) sprintf(" Most often on the wrong side: %s.",
                           paste(sprintf("%s (%.0f%%)", names(v)[seq_len(min(3L, length(v)))],
                                         100 * v[seq_len(min(3L, length(v)))]), collapse = ", "))
  }
  if (identical(dr_con$method, "targeted")) {
    # Targeted draws follow the input distributions restricted to the
    # linearised region; those that pass the full-model check follow them
    # restricted to where the constraint holds (within that region). A low
    # pass rate costs runs, not accuracy: warn only when too few were kept.
    if (dr_con$n_kept < n_draws) {
      dc_warn("constraint", sprintf("Only %d of the %d draws asked for passed the check on the full model (%d targeted draws tried, the most allowed by max_draws).%s",
                                    dr_con$n_kept, n_draws, dr_con$n_evaluated, top %||% ""))
    }
    tw <- dr_con$targeted
    if (!is.null(tw) && length(tw$margins) > 1L) {
      # The region where the constraint holds may reach beyond the widest
      # region if that region carries much of the weight; the intervals are
      # then imprecise if few draws carry the weight.
      wide <- tw$weight[length(tw$weight)]
      if (isTRUE(wide > targeted_wide_warn)) {
        dc_warn("constraint", sprintf("%.0f%% of the weight of the draws comes from the widest region (margin %s SD): the region where the constraint holds may reach beyond it, and the draws would then miss part of it. Rerun with wider margins, e.g. dc_constraint(margin = c(0.1, 0.3, 0.6, 1)).",
                                      100 * wide, format(tw$margins[length(tw$margins)])))
      } else if (isTRUE(tw$ess < targeted_ess_warn * min(n_draws, dr_con$n_kept))) {
        dc_warn("constraint", sprintf("The kept draws carry unequal weights (effective number of draws %.0f of %d kept): the region where the constraint holds reaches beyond the narrowest region, and few draws represent that part. The intervals are less precise than their number suggests; more draws (n_draws) help.",
                                      tw$ess, dr_con$n_kept))
      }
    }
    return(invisible(NULL))
  }
  if (dr_con$n_kept < n_draws) {
    dc_warn("constraint", sprintf("Only %d of the %d draws asked for satisfied the constraint (%d tried, the most allowed by max_draws): the inputs conflict with it; see dc_nearest_inputs().%s",
                                  dr_con$n_kept, n_draws, dr_con$n_evaluated, top %||% ""))
  } else if (dr_con$acceptance < 0.1) {
    dc_warn("constraint", sprintf("Only %.1f%% of the draws satisfied the constraint: the inputs conflict with it; see dc_nearest_inputs().%s",
                                  100 * dr_con$acceptance, top %||% ""))
  }
  invisible(NULL)
}

# The `max_draws` argument of deconflate().
check_max_draws <- function(max_draws, n_draws) {
  if (is.null(max_draws)) return(invisible(NULL))
  if (!is.numeric(max_draws) || length(max_draws) != 1L || !is.finite(max_draws) || max_draws != round(max_draws) ||
      max_draws < n_draws) {
    dc_stop("input", "`max_draws` must be a whole number, at least `n_draws`.")
  }
  invisible(NULL)
}

# The canonical key of an input of the draws ("impact:d1" -> "impacts:3").
draw_key_canonical <- function(k, model) {
  if (startsWith(k, "between:") || k %in% level_keys || grepl("^(prob|associations|impacts):", k)) return(k)
  tryCatch(canonical_key(k, model), deconflate_error = function(e) k)
}

# The entered value of every input of the draws (between-study deviates: 0;
# an input whose value is not found: the median of its distribution).
entered_inputs <- function(specs, value_of) {
  vapply(names(specs), function(k) {
    if (startsWith(k, "between:")) return(0)
    v <- tryCatch(value_of(k), error = function(e) NULL)
    if (is.null(v) || length(v) != 1L || !is.finite(v)) specs[[k]]$q(0.5) else v
  }, numeric(1))
}

# Evaluate a run for the nearest inputs: its quantities, or the condition.
quantities_or_condition <- function(run) {
  tryCatch(withCallingHandlers({
    q <- result_quantities(run())
    if (!all(is.finite(q))) dc_stop("nonfinite", "Non-finite results.")
    q
  }, deconflate_nonconvergence = function(w) {
    if (inherits(w, "warning")) invokeRestart("muffleWarning")
  }), deconflate_error = function(e) e)
}

# The constraint for one impact table: the nearest inputs, the central
# result there, and $constraint (targets, nearest, the inputs).
constrain_single <- function(model, plan, res, risk, dots, specs, tg, start = NULL, cl = NULL) {
  keys <- names(specs)
  ck <- vapply(keys, draw_key_canonical, character(1), model = model, USE.NAMES = FALSE)
  x0 <- entered_inputs(specs, function(k) input_value(model, ck[match(k, keys)], risk$value))
  frozen <- list(associations = res$pooling$frozen, impacts = res$row_se)
  joint_start <- if (!is.null(res$joint) && identical(res$joint$backend, "exact")) res$joint
  beta_start <- start_of(res)
  cache <- new.env(parent = emptyenv())
  # `x`: the inputs of the draws, and possibly inputs without a distribution
  # (canonical keys; the single-input values of single_input_fixes()).
  run_at <- function(x, central = FALSE) {
    nx <- names(x)
    m <- set_inputs(model, x[!(nx %in% level_keys)])
    lk <- nx[nx %in% level_keys]
    r <- if (length(lk)) x[[lk[1]]] else risk$value
    if (!is.null(r) && !level_ok(model, r)) {
      dc_stop("infeasible", sprintf("%s = %g is not a valid %s.", level_key(model), r,
                                    if (has_level(model)) "mean (within the bounds)" else "risk (between 0 and 1)"))
    }
    xp <- x[is_population_key(nx)]
    # The joint distribution depends only on the population's inputs: reused
    # while they do not change (e.g. for the impact rows' differences).
    jt <- if (!isTRUE(plan$shortcut) && !central && !is.null(cache$joint) && identical(cache$xp, xp)) cache$joint
    # A new joint distribution starts from the last one fitted (the inputs
    # differ little from one run to the next).
    js <- if (!is.null(cache$joint) && identical(cache$joint$backend, "exact")) cache$joint else joint_start
    out <- run_point(m, plan, risk = r, joint = jt, warn = FALSE, dots = dots, joint_start = js,
                     start = beta_start, frozen = frozen, central = central, raw = FALSE)
    if (!isTRUE(plan$shortcut) && !is.null(out$joint)) {
      cache$xp <- xp
      cache$joint <- out$joint
    }
    out
  }
  evaluate <- function(x) quantities_or_condition(function() run_at(x))
  nr <- nearest_inputs(specs, x0, evaluate, tg, start = start, cl = cl)
  labels <- stats::setNames(constraint_input_labels(ck, list(model), NULL, list(risk$kind %||% "overall")), keys)
  near <- nearest_object(nr, tg, specs, x0, labels)
  if (!constraint_reached(nr)) {
    cands <- fix_candidates(list(model), list(risk), specs, ck, prefix = FALSE)
    near$single <- single_input_fixes(evaluate, x0, specs, cands, tg, nr) %||% data.frame()
  }
  out <- res
  # The central result moves to the inputs found only if the constraint
  # holds there.
  holds <- constraint_reached(nr)
  moved <- holds && length(nr$keys) && any(abs(nr$z - nr$z0) > 0)
  if (moved && !is.null(nr$q)) {
    rc <- tryCatch(withCallingHandlers(run_at(nr$x, central = TRUE), deconflate_nonconvergence = function(w) {
      if (inherits(w, "warning")) invokeRestart("muffleWarning")
    }), deconflate_error = function(e) e)
    if (inherits(rc, "condition")) {
      dc_warn("constraint", sprintf("The model could not be adjusted at the nearest inputs (%s): the central result is at the entered inputs.",
                                    conditionMessage(rc)))
      moved <- FALSE
    } else {
      out <- merge_constrained(res, rc)
    }
  }
  if (!isTRUE(nr$converged)) {
    dc_warn("constraint", if (holds) {
      sprintf("The nearest inputs at which the constraint holds were found only approximately (%s): the central result is at the last inputs tried; see dc_nearest_inputs().",
              nr$message %||% "no convergence")
    } else {
      sprintf("No inputs within reach satisfy the constraint (%s): the central result is at the entered inputs. Inputs without a distribution do not move; dc_nearest_inputs() shows the single inputs (with or without a distribution) that would satisfy it on their own.",
              nr$message %||% "no convergence")
    })
  }
  out$constraint <- list(targets = tg, nearest = near, inputs = nr$x, search = search_info(nr, tg))
  out
}

# The constraint for several impact tables: the nearest inputs (every
# outcome together), the central result of each outcome there, and
# $constraint of each outcome.
constrain_outcomes <- function(models, results, risks, ks, dots, tg, start = NULL, cl = NULL) {
  specs <- ks$specs
  nm <- names(models)
  model_key <- function(k) {
    if (k %in% ks$population) return(list(o = nm[1], key = draw_key_canonical(k, models[[1]])))
    for (o in nm) {
      km <- ks$keymap[[o]]
      if (k %in% names(km)) return(list(o = o, key = draw_key_canonical(unname(km[k]), models[[o]])))
    }
    NULL
  }
  x0 <- entered_inputs(specs, function(k) {
    mk <- model_key(k)
    if (is.null(mk)) return(NULL)
    input_value(models[[mk$o]], mk$key, risks[[mk$o]]$value)
  })
  run <- outcomes_runner(models, results, risks, ks, dots, cache = TRUE)
  evaluate <- function(x) {
    tryCatch(withCallingHandlers(run(x)$q, deconflate_nonconvergence = function(w) {
      if (inherits(w, "warning")) invokeRestart("muffleWarning")
    }), deconflate_error = function(e) e)
  }
  nr <- nearest_inputs(specs, x0, evaluate, tg, start = start, cl = cl)
  keys <- names(specs)
  ck <- vapply(keys, function(k) if (k %in% ks$population) draw_key_canonical(k, models[[1]]) else k,
               character(1), USE.NAMES = FALSE)
  km_c <- lapply(ks$keymap, function(km) km)
  for (o in nm) {
    if (length(km_c[[o]])) km_c[[o]][] <- vapply(unname(km_c[[o]]), draw_key_canonical, character(1), model = models[[o]])
  }
  kinds <- lapply(risks, function(r) r$kind %||% "overall")
  labels <- stats::setNames(constraint_input_labels(ck, models, km_c, kinds), keys)
  near <- nearest_object(nr, tg, specs, x0, labels)
  if (!constraint_reached(nr)) {
    cands <- fix_candidates(models, risks, specs, ck, prefix = TRUE, keymap = ks$keymap)
    near$single <- single_input_fixes(evaluate, x0, specs, cands, tg, nr) %||% data.frame()
  }
  # The central result moves to the inputs found only if the constraint
  # holds there.
  holds <- constraint_reached(nr)
  moved <- holds && length(nr$keys) && any(abs(nr$z - nr$z0) > 0)
  if (moved && !is.null(nr$q)) {
    rc <- tryCatch(withCallingHandlers(run(nr$x, central = TRUE)$res, deconflate_nonconvergence = function(w) {
      if (inherits(w, "warning")) invokeRestart("muffleWarning")
    }), deconflate_error = function(e) e)
    if (inherits(rc, "condition")) {
      dc_warn("constraint", sprintf("The model could not be adjusted at the nearest inputs (%s): the central results are at the entered inputs.",
                                    conditionMessage(rc)))
      moved <- FALSE
    } else {
      for (o in nm) results[[o]] <- merge_constrained(results[[o]], rc[[o]])
    }
  }
  if (!isTRUE(nr$converged)) {
    dc_warn("constraint", if (holds) {
      sprintf("The nearest inputs at which the constraint holds were found only approximately (%s): the central results are at the last inputs tried; see dc_nearest_inputs().",
              nr$message %||% "no convergence")
    } else {
      sprintf("No inputs within reach satisfy the constraint (%s): the central results are at the entered inputs. Inputs without a distribution do not move; dc_nearest_inputs() shows the single inputs (with or without a distribution) that would satisfy it on their own.",
              nr$message %||% "no convergence")
    })
  }
  for (o in nm) {
    results[[o]]$constraint <- list(targets = tg[tg$outcome == o, , drop = FALSE], nearest = near, inputs = nr$x)
  }
  list(results = results, targets = tg, nearest = near, inputs = nr$x, search = search_info(nr, tg))
}

# Does the constraint hold at the inputs the search ended on?
constraint_reached <- function(nr) {
  !is.null(nr$c) && !anyNA(nr$c) && all(nr$c >= -constraint_tol * max(abs(nr$c0), 1))
}

# Inputs of the population (they change the joint distribution), by key.
is_population_key <- function(k) {
  k <- as.character(k %||% character(0))
  !(grepl("^impacts?:", k) | startsWith(k, "between:impacts:") | k %in% level_keys | grepl("^(risk|mean):", k))
}

# Single-input fixes ---------------------------------------------------------
#
# When no inputs within reach satisfy the constraint (typically because an
# input that must move has no distribution), each input on its own: the
# value at which a constrained impact that still fails reaches no effect,
# the other inputs as entered. Inputs with and without a distribution are
# searched: one run per input gives the slope of each failing impact (on
# the log scale for ratios and rates, the logit scale for probabilities,
# the natural scale otherwise); the five inputs per impact with the
# smallest relative change are refined by the secant method.

fix_top <- 5L          # inputs refined and reported per failing impact
fix_max_ratio <- 20    # ratios and rates: within a factor 20 of the entered value

# Candidate inputs: one row per input (condition values, association rows,
# impact rows, the overall risk of event impacts), with the key that sets it
# in a run (the key of the draws when it has a distribution, else its
# canonical key; with several outcomes "impacts:<outcome>:<row>" and
# "risk:<outcome>"), its value, measure, scale and label.
# `ck`: the canonical key of each key of the draws (population keys with
# several outcomes), in the order of names(specs).
fix_candidates <- function(models, risks, specs, ck, prefix = FALSE, keymap = NULL) {
  dist_key <- stats::setNames(names(specs), ck)
  fixed <- vapply(specs, function(d) identical(d$type, "fixed"), logical(1))
  first <- models[[1]]
  rows <- list()
  add <- function(key, canon, value, measure, label) {
    if (is.null(value) || length(value) != 1L || !is.finite(value)) return(invisible(NULL))
    dk <- if (canon %in% names(dist_key)) dist_key[[canon]] else NA_character_
    has <- !is.na(dk) && !fixed[[dk]]
    rows[[length(rows) + 1L]] <<- data.frame(set_key = if (!is.na(dk)) dk else key, key = key, value = value,
                                             measure = measure, label = label, distribution = has,
                                             stringsAsFactors = FALSE)
  }
  kind1 <- risks[[1]]$kind %||% "overall"
  d <- first$conditions
  for (i in seq_len(nrow(d))) {
    k <- paste0("prob:", d$condition[i])
    add(k, k, d$value[i], d$measure[i], input_labels(first, k, kind1))
  }
  a <- first$associations
  if (!is.null(a)) {
    for (i in seq_len(nrow(a))) {
      k <- paste0("associations:", a$row[i])
      add(k, k, a$value[i], a$measure[i], input_labels(first, k, kind1))
    }
  }
  for (o in names(models)) {
    m <- models[[o]]
    im <- m$impacts
    km <- if (!is.null(keymap)) keymap[[o]] else NULL
    for (i in seq_len(nrow(im))) {
      k <- paste0("impacts:", im$row[i])
      meas <- if (is.null(im$measure)) NA_character_ else im$measure[i]
      lab <- input_labels(m, k, risks[[o]]$kind %||% "overall")
      if (prefix) {
        key <- paste0("impacts:", o, ":", im$row[i])
        canon <- if (!is.null(km) && key %in% names(km)) key else paste0("-", key)
        add(key, canon, im$value[i], meas, paste0(o, ": ", lab))
      } else {
        add(k, k, im$value[i], meas, lab)
      }
    }
    rv <- risks[[o]]$value
    if (!is.null(rv) && !has_level(m)) {
      key <- if (prefix) paste0("risk:", o) else "risk"
      canon <- if (prefix && !is.null(km) && key %in% names(km)) key else if (!prefix) "risk" else paste0("-", key)
      lab <- level_label(risks[[o]]$kind %||% "overall", m)
      add(key, canon, rv, "risk", if (prefix) paste0(o, ": ", lab) else lab)
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# The scale of a candidate's search: "log" (ratios, rates, positive impacts
# on a ratio measure), "logit" (probabilities) or "linear"; and its range.
fix_scale <- function(measure) {
  if (is.na(measure)) return("linear")
  if (measure %in% c("OR", "RR", "HR", "rate_ratio", "OR_ratio", "incidence_rate")) return("log")
  if (measure %in% c("prevalence", "probability", "risk")) return("logit")
  "linear"
}
fix_to <- function(v, sc) switch(sc, log = log(v), logit = stats::qlogis(v), v)
fix_from <- function(t, sc) switch(sc, log = exp(t), logit = stats::plogis(t), t)
fix_in_range <- function(x, x0, sc, measure) {
  if (!is.finite(x)) return(FALSE)
  switch(sc,
    log = x >= x0 / fix_max_ratio && x <= x0 * fix_max_ratio,
    logit = x > 1e-4 && x < 1 - 1e-4,
    if (!is.na(measure) && measure %in% c("RD", "phi")) x > -1 && x < 1 else TRUE)
}

# The single-input values for the impacts that fail at the entered inputs
# `x0` (`nr$c0`). Returns a data frame: outcome
# (several outcomes), condition, input, key, entered, needed, shift_sd (inputs
# with a distribution), distribution; NULL if none is found.
single_input_fixes <- function(evaluate, x0, specs, cands, tg, nr) {
  if (is.null(cands) || !nrow(cands) || is.null(nr$c0)) return(NULL)
  tol <- constraint_tol * max(abs(nr$c0), 1)
  fail <- which(!is.na(nr$c0) & nr$c0 < -tol)
  if (!length(fail)) return(NULL)
  c0 <- nr$c0[fail]
  cval <- function(x) {
    q <- evaluate(x)
    if (inherits(q, "condition")) return(NULL)
    constraint_values(q, tg)[fail]
  }
  set <- function(k, v) {
    x <- x0
    x[[k]] <- v
    x
  }
  # Slopes: one run per candidate.
  t_start <- Sys.time()
  progress(sprintf("Single inputs: %d candidate inputs for %d impacts on the wrong side of no effect.", nrow(cands), length(fail)))
  est <- list()
  for (i in seq_len(nrow(cands))) {
    if (i %% 50L == 0L) progress(sprintf("    slopes: %d of %d inputs (%s)", i, nrow(cands), elapsed(t_start)))
    sc <- fix_scale(cands$measure[i])
    v0 <- cands$value[i]
    t0 <- fix_to(v0, sc)
    if (!is.finite(t0)) next
    h <- if (sc == "linear") 0.05 * max(abs(v0), 0.1) else 0.05
    v1 <- fix_from(t0 + h, sc)
    if (!fix_in_range(v1, v0, sc, cands$measure[i])) {
      h <- -h
      v1 <- fix_from(t0 + h, sc)
    }
    c1 <- cval(set(cands$set_key[i], v1))
    if (is.null(c1) || anyNA(c1)) next
    slope <- (c1 - c0) / h
    for (j in seq_along(fail)) {
      if (!is.finite(slope[j]) || abs(slope[j]) < 1e-12) next
      t_star <- t0 - c0[j] / slope[j]
      x_star <- fix_from(t_star, sc)
      if (!fix_in_range(x_star, v0, sc, cands$measure[i])) next
      rel <- if (sc == "linear") abs(t_star - t0) / max(abs(v0), 1e-8) else abs(t_star - t0)
      est[[length(est) + 1L]] <- data.frame(j = j, i = i, t0 = t0, t1 = t_star, slope = slope[j], rel = rel,
                                            sc = sc, stringsAsFactors = FALSE)
    }
  }
  if (!length(est)) return(NULL)
  est <- do.call(rbind, est)
  out <- list()
  for (j in unique(est$j)) {
    e <- est[est$j == j, , drop = FALSE]
    e <- e[order(e$rel), , drop = FALSE][seq_len(min(fix_top, nrow(e))), , drop = FALSE]
    for (r in seq_len(nrow(e))) {
      i <- e$i[r]
      sc <- e$sc[r]
      v0 <- cands$value[i]
      # Secant on the input's scale, from the entered value and the linear estimate.
      ta <- e$t0[r]
      ca <- c0[j]
      tb <- e$t1[r]
      ok <- FALSE
      for (s in 1:8) {
        xb <- fix_from(tb, sc)
        if (!fix_in_range(xb, v0, sc, cands$measure[i])) break
        cb <- cval(set(cands$set_key[i], xb))
        if (is.null(cb) || is.na(cb[j])) break
        cb <- cb[j]
        if (abs(cb) <= tol) {
          ok <- TRUE
          break
        }
        if (cb == ca) break
        tn <- tb - cb * (tb - ta) / (cb - ca)
        ta <- tb
        ca <- cb
        tb <- tn
      }
      if (!ok) next
      x_need <- fix_from(tb, sc)
      sk <- cands$set_key[i]
      sd <- if (cands$distribution[i]) {
        tryCatch(stats::qnorm(specs[[sk]]$p(x_need)) - stats::qnorm(specs[[sk]]$p(v0)), error = function(e) NA_real_)
      } else NA_real_
      out[[length(out) + 1L]] <- data.frame(outcome = tg$outcome[fail[j]], condition = tg$condition[fail[j]],
                                            input = cands$label[i], key = cands$key[i], entered = v0,
                                            needed = x_need, shift_sd = sd, distribution = cands$distribution[i],
                                            stringsAsFactors = FALSE)
    }
  }
  if (!length(out)) return(NULL)
  out <- do.call(rbind, out)
  if (all(is.na(out$outcome))) out$outcome <- NULL
  rownames(out) <- NULL
  out
}

# Progress messages of the long searches (nearest inputs, single-input
# values): shown in interactive sessions, or with
# options(deconflate.progress = TRUE).
progress <- function(msg) {
  if (isTRUE(getOption("deconflate.progress", interactive()))) message(msg)
  invisible(NULL)
}
elapsed <- function(t0) {
  s <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (s < 90) sprintf("%.0f s", s) else if (s < 7200) sprintf("%.1f min", s / 60) else sprintf("%.1f h", s / 3600)
}
progress_every <- 300   # seconds between progress lines of the draws

# Targeted draws under the constraint ------------------------------------------
#
# When few ordinary draws satisfy the constraint (several constrained
# impacts that each often fall on the wrong side), keeping only those that
# do needs too many runs. Near the nearest inputs z* the constrained impacts
# are close to linear in the normal scores: c(z) ~ c* + J (z - z*). Under
# that approximation the inputs under the constraint are z ~ N(0, I)
# truncated to J z >= b, b = J z* - c* (widened by `margin` SDs of each row;
# several margins: a mixture of such regions, with importance weights),
# which is sampled exactly in two parts: w = J z ~ N(0, J J') truncated to
# w >= b (a truncated multivariate normal in as many dimensions as there
# are constrained impacts, by Gibbs sampling: no runs of the model), then
# z | w = J' (J J')^-1 w + (I - J' (J J')^-1 J) e, e ~ N(0, I). Every draw is
# then run on the full model and kept only if the constraint holds there
# (the check of the approximation). Inputs without a role in J are drawn as
# usual. Design note section 27; prototype in
# inst/validation/reference_v10_targeted.py (agrees with rejection sampling).

targeted_burn <- 500L    # Gibbs sweeps before the first draw
targeted_ratio_n <- 10000L  # Gibbs draws per region for the ratios of the regions' masses
targeted_margins <- c(0.1, 0.25, 0.5)  # default margins of the targeted draws (SD)
targeted_wide_warn <- 0.05  # warn when the widest region carries more of the weight
targeted_ess_warn <- 0.5    # warn when the effective number of draws is below this share of the kept draws
targeted_thin <- 10L     # sweeps between draws
targeted_auto <- 0.2     # "auto": rejection when at least this share of ordinary draws is expected to pass

# What the draws (and a later dc_constraint(start = )) need from the
# nearest-inputs search: the scores at the entered and nearest inputs, the
# constrained values and the last linearisation, with the targets they refer
# to.
search_info <- function(nr, tg = NULL) {
  list(z0 = nr$z0, z = nr$z, c = nr$c, J = nr$J, keys = nr$keys, reached = constraint_reached(nr),
       quantity = tg$quantity, sign = tg$sign, x0m = nr$x0m, fp = nr$fp)
}

# The share of ordinary draws expected to satisfy the constraint, under the
# linearisation (Monte Carlo on w = J z only; no runs of the model).
linear_n <- 20000L
linear_acceptance <- function(J, b, n = linear_n) {
  W <- matrix(stats::rnorm(n * ncol(J)), n) %*% t(J)
  mean(apply(sweep(W, 2, b, ">="), 1, all))
}

# One draw of a standard normal truncated to [a, Inf), vectorised.
rtnorm_lower <- function(a) {
  pa <- stats::pnorm(a, lower.tail = FALSE)
  out <- stats::qnorm(stats::runif(length(a)) * pa, lower.tail = FALSE)
  out[!is.finite(out) | pa < 1e-300] <- a[!is.finite(out) | pa < 1e-300]
  out
}

# The generator of the targeted draws: a function(n) returning list(U, block)
# like draw_uniforms(), the uniforms of the inputs of the draws. NULL if it
# cannot be set up (then rejection is used).
#
# Linearised at the nearest inputs, the constraint on the scores z of the
# inputs that the search moved reads A z >= b0 (A: the independent rows of
# the Jacobian; b0 = A z* - c(z*)). Region k is that boundary widened by
# margin[k] SDs of each row's w = A z: P_k = {A z >= b0 - margin[k] sd(w)},
# nested (margins sorted). Component k of the proposal is N(0, I)
# restricted to P_k: w from its truncated normal (a Gibbs chain on the
# precision matrix, its own chain per component, carried over between
# calls), then z given w exactly. Each draw comes from component k with the
# planned share shares[k] (deterministic allocation, so the realised counts
# follow the shares). Inputs the search did not move are drawn as usual.
#
# Kept draws (those satisfying the constraint on the full model) are
# weighted by the balance heuristic of multiple importance sampling: the
# target is N(0, I) restricted to F (where the constraint holds) and the
# proposal density is sum_k pi_k phi(z) 1[z in P_k] / Z_k (pi_k: realised
# shares; Z_k: the N(0, I) mass of P_k), so a kept draw's weight is
# 1 / sum_{k: z in P_k} pi_k / rho_k, rho_k = Z_k / Z_1, and is the same for
# all draws in the same shell of the regions. rho_k comes from Gibbs draws
# of component k: Z_{k-1} / Z_k is the share of them inside P_{k-1}. The
# estimates are unbiased for every part of F inside the widest region,
# whatever the margins; the margins only change how many runs are needed.
# Attributes of the generator: `weights(U)` (normalised weights of the kept
# draws' uniforms) and `info(U, w)` (proposals, kept draws and weight by
# shell, the effective number of draws).
targeted_uniforms <- function(specs, search, margin, shares = NULL) {
  keys <- names(specs)
  J <- search$J
  if (is.null(J) || !length(search$keys) || !isTRUE(search$reached)) return(NULL)
  mv <- search$keys
  z_star <- search$z[mv]
  # Rows (constraints) that some input moves; independent rows only.
  keep <- which(sqrt(rowSums(J^2)) > 1e-10)
  if (!length(keep)) return(NULL)
  qa <- qr(t(J[keep, , drop = FALSE]), tol = 1e-9)
  idx <- keep[qa$pivot[seq_len(qa$rank)]]
  A <- J[idx, , drop = FALSE]
  S <- A %*% t(A)
  sd_w <- sqrt(diag(S))
  b0 <- ((J %*% z_star)[, 1] - search$c)[idx]
  Q <- solve(S)
  P <- t(A) %*% Q
  k <- length(b0)
  margin <- sort(unique(as.numeric(margin)))
  K <- length(margin)
  shares <- shares %||% margin_shares(K)
  shares <- shares / sum(shares)
  lower <- lapply(margin, function(m) b0 - m * sd_w)
  w0 <- (A %*% z_star)[, 1]
  # A Gibbs sweep of a chain's state w, truncated below at `lo`.
  sweep_once <- function(w, lo) {
    for (i in seq_len(k)) {
      s <- sqrt(1 / Q[i, i])
      mu <- -(sum(Q[i, ] * w) - Q[i, i] * w[i]) / Q[i, i]
      w[i] <- mu + s * rtnorm_lower((lo[i] - mu) / s)
    }
    w
  }
  state <- rep(list(pmax(w0, lower[[1]])), K)
  started <- logical(K)
  counts <- integer(K)
  comp_log <- integer(0)
  next_component <- function() {
    # The component furthest behind its planned share.
    j <- which.max(shares * (sum(counts) + 1) - counts)
    counts[j] <<- counts[j] + 1L
    comp_log <<- c(comp_log, j)
    j
  }
  # The last `n` proposals were not used (run_draws() stopped early): they
  # do not count in the shares of the components.
  trim <- function(n) {
    if (n <= 0L) return(invisible(NULL))
    last <- utils::tail(comp_log, n)
    for (j in last) counts[j] <<- counts[j] - 1L
    comp_log <<- utils::head(comp_log, length(comp_log) - n)
    invisible(NULL)
  }
  gen <- function(n) {
    Z <- matrix(NA_real_, n, length(mv), dimnames = list(NULL, mv))
    for (d in seq_len(n)) {
      j <- next_component()
      # The burn-in of a chain runs at its first use, after run_draws() has
      # set the seed.
      if (!started[j]) {
        for (r in seq_len(targeted_burn)) state[[j]] <<- sweep_once(state[[j]], lower[[j]])
        started[j] <<- TRUE
      }
      for (r in seq_len(targeted_thin)) state[[j]] <<- sweep_once(state[[j]], lower[[j]])
      w <- state[[j]]
      e <- stats::rnorm(length(mv))
      Z[d, ] <- (P %*% w)[, 1] + e - (P %*% (A %*% e))[, 1]
    }
    U <- matrix(stats::runif(n * length(keys)), n, length(keys), dimnames = list(NULL, keys))
    U[, mv] <- stats::pnorm(Z)
    list(U = U, block = NULL)
  }
  # rho_k = Z_k / Z_1, estimated once (after the draws, so they do not
  # change the draws' random numbers).
  rho <- NULL
  ratios <- function() {
    if (!is.null(rho)) return(rho)
    r <- numeric(K)
    r[1] <- 1
    share_in <- rep(NA_real_, K)
    for (j in seq_len(K)[-1]) {
      w <- state[[j]]
      for (it in seq_len(targeted_burn)) w <- sweep_once(w, lower[[j]])
      inside <- 0L
      for (it in seq_len(targeted_ratio_n)) {
        w <- sweep_once(sweep_once(w, lower[[j]]), lower[[j]])
        inside <- inside + all(w >= lower[[j - 1L]])
      }
      share_in[j] <- max(inside, 1L) / targeted_ratio_n
      r[j] <- r[j - 1L] / share_in[j]
    }
    rho <<- r
    attr(rho, "share_inside_previous") <<- share_in
    rho
  }
  # The innermost region of each draw (scores of the moved inputs).
  shell_of <- function(U) {
    if (!nrow(U)) return(integer(0))
    Zk <- stats::qnorm(U[, mv, drop = FALSE])
    W <- Zk %*% t(A)
    vapply(seq_len(nrow(W)), function(d) {
      hit <- which(vapply(lower, function(lo) all(W[d, ] >= lo - 1e-9), logical(1)))
      if (length(hit)) min(hit) else K
    }, integer(1))
  }
  weights <- function(U) {
    if (!nrow(U)) return(numeric(0))
    r <- ratios()
    pi_k <- if (sum(counts)) counts / sum(counts) else shares
    sh <- shell_of(U)
    den <- vapply(sh, function(s) sum(pi_k[s:K] / r[s:K]), numeric(1))
    w <- 1 / den
    w / sum(w)
  }
  info <- function(U, w) {
    sh <- shell_of(U)
    by <- function(v) vapply(seq_len(K), function(j) sum(v[sh == j]), numeric(1))
    list(margins = margin, shares = shares, proposals = counts,
         kept = as.integer(by(rep(1, length(sh)))), weight = by(w),
         rho = as.numeric(ratios()), ess = if (length(w)) 1 / sum(w^2) else 0)
  }
  attr(gen, "weights") <- weights
  attr(gen, "info") <- info
  attr(gen, "trim") <- trim
  gen
}

# The planned shares of the components of the targeted draws: 0.7 for the
# narrowest region, the rest split evenly among the wider ones.
margin_shares <- function(K) if (K == 1L) 1 else c(0.7, rep(0.3 / (K - 1L), K - 1L))

# The draws under a constraint: the method ("rejection" or "targeted") and,
# for targeted draws, the generator of their uniforms; with the expected
# share of ordinary draws that pass (under the linearisation).
constraint_draw_plan <- function(constraint, specs, search) {
  method <- constraint$draws %||% "auto"
  J <- search$J
  ok <- !is.null(J) && length(search$keys) && isTRUE(search$reached)
  expected <- if (ok) {
    tryCatch(linear_acceptance(J, (J %*% search$z[search$keys])[, 1] - search$c), error = function(e) NA_real_)
  } else NA_real_
  if (identical(method, "auto")) {
    method <- if (!ok || (is.finite(expected) && expected >= targeted_auto)) "rejection" else "targeted"
  }
  gen <- if (identical(method, "targeted")) {
    tryCatch(targeted_uniforms(specs, search, constraint$margin %||% targeted_margins), error = function(e) NULL)
  }
  if (identical(method, "targeted") && is.null(gen)) method <- "rejection"
  list(method = method, uniforms = gen, expected = expected)
}
