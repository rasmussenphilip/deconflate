#' Contribution table
#'
#' One row per condition with the raw estimate (of its row, when it has
#' exactly one), the adjusted value and the condition's contribution to the
#' total, at full precision, for export. The columns are the same for every
#' result of a model (intervals are `NA` without draws), so a script that
#' writes the table out does not depend on the run. Interactions are in the
#' result's `adjusted` table; their contributions are shared among their
#' conditions here.
#'
#' * Additive impacts: the contribution to the aggregate (its Shapley
#'   value, including any interaction share), in the units of the impacts.
#' * Event impacts: the adjusted hazard ratio (`adjusted`), the risk of an
#'   unit with only this condition and its risk ratio and risk difference
#'   against the condition-free group, the relative change from the raw
#'   estimate (on the raw estimate's measure), and the condition's share of the
#'   risk attributable to condition (`contribution`: Shapley allocation, as a
#'   proportion of units).
#'
#' `raw_contribution` is the condition's contribution with the conditions
#' unrelated (the same model without association rows; these add up to the
#' raw total or raw attributable risk).
#'
#' In both cases the contribution is split into the condition's own part
#' (`main`: its Shapley value with the interactions set to zero) and its
#' share of the interactions (`interaction`: the rest; for event impacts it
#' also holds the small changes the interaction terms make, through
#' non-additive risks, to conditions outside them). `share` is the
#' contribution as a fraction of the total.
#'
#' @param result A [deconflate()] result.
#' @return A data frame with the columns `condition`, (event impacts:
#'   `measure`), `raw`, `adjusted`, `adjusted_lower`, `adjusted_upper`,
#'   `adjusted_mean`, `adjusted_median`, `adjusted_q25`, `adjusted_q75`,
#'   `change`, (event impacts: `risk_alone`, `rr_alone`, `rd_alone`),
#'   `raw_contribution`, `contribution`, `contribution_lower`,
#'   `contribution_upper`, `contribution_mean`, `contribution_median`,
#'   `contribution_q25`, `contribution_q75`, `main`, `interaction`, `share`
#'   and `group` (with `deconflate(groups = )`: the condition's group, else
#'   `NA`). `adjusted` and `contribution` are the central values (at the
#'   central inputs, or at the nearest inputs under a constraint);
#'   `_lower` and `_upper` the 95% interval of the draws; `_mean`, `_median`,
#'   `_q25` and `_q75` the mean, median and quartiles of the draws (`NA`
#'   without draws).
#' @export
#' @examples
#' contribution_table(deconflate(example_supplement()))
contribution_table <- function(result) {
  if (inherits(result, "dc_outcomes")) {
    tabs <- lapply(names(result$results), function(o) {
      r <- result$results[[o]]
      t <- contribution_table(r)
      cbind(outcome = rep(o, nrow(t)), units = rep(r$units %||% NA_character_, nrow(t)), t,
            stringsAsFactors = FALSE)
    })
    return(rbind_fill(tabs))
  }
  if (!inherits(result, c("dc_result", "dc_event_result"))) {
    dc_stop("input", "`result` must come from deconflate().")
  }
  event <- inherits(result, "dc_event_result")
  a <- result$adjusted
  ct <- result$contributions
  ids <- if (!is.null(ct)) ct$condition else a$condition[a$kind == "condition"]
  k <- match(ids, a$condition)
  col <- function(tab, nm, rows) if (is.null(tab) || is.null(tab[[nm]])) rep(NA_real_, length(ids)) else tab[[nm]][rows]
  out <- data.frame(condition = ids, stringsAsFactors = FALSE)
  if (event) out$measure <- a$measure[k]
  out$raw <- a$raw[k]
  out$adjusted <- a$adjusted[k]
  out$adjusted_lower <- col(a, "lower", k)
  out$adjusted_upper <- col(a, "upper", k)
  for (s in c("mean", "median", "q25", "q75")) out[[paste0("adjusted_", s)]] <- col(a, s, k)
  out$change <- a$change[k]
  if (event) {
    out$risk_alone <- a$risk_alone[k]
    out$rr_alone <- a$rr_alone[k]
    out$rd_alone <- a$rd_alone[k]
  }
  j <- if (is.null(ct)) integer(0) else match(ids, ct$condition)
  out$raw_contribution <- col(ct, "raw_contribution", j)
  out$contribution <- col(ct, "contribution", j)
  out$contribution_lower <- col(ct, "lower", j)
  out$contribution_upper <- col(ct, "upper", j)
  for (s in c("mean", "median", "q25", "q75")) out[[paste0("contribution_", s)]] <- col(ct, s, j)
  out$main <- col(ct, "main", j)
  out$interaction <- col(ct, "interaction", j)
  out$share <- col(ct, "share", j)
  out$group <- condition_group(ids, result$settings$groups)
  rownames(out) <- NULL
  out
}

#' Summarise an adjustment result
#'
#' The full report of a [deconflate()] result, in sections that each fit
#' the console: the impacts, (event impacts: the risk of a unit with only
#' these conditions), the contributions, the totals, the ranks over the draws,
#' the diagnostics and the notes. `print(result)` gives the short overview;
#' [contribution_table()] the table for export.
#'
#' @param object A [deconflate()] result.
#' @param ... Unused.
#' @return A `summary.dc_result` list with `method`, `outcome`, `units`,
#'   `event`, `impacts` (one row per condition and interaction: raw, adjusted,
#'   interval, change and, when some term has several rows, `rows`),
#'   `alone` (event impacts: `risk_alone`, `rr_alone`, `rd_alone`),
#'   `contributions` (per condition: `contribution` with `lower` and `upper`,
#'   `main`, `interaction`, `share`), `groups` and `group_ranks` (with
#'   `deconflate(groups = )`; see [deconflate()]), `totals` (one row per quantity:
#'   `quantity`, `value` (the central value), `lower`, `upper` (the 95%
#'   interval of the draws), `mean`, `median`, `q25`, `q75` (the mean,
#'   median and quartiles of the draws; for the adjusted total or
#'   attributable risk only, `NA` elsewhere); additive impacts: raw total,
#'   adjusted total, interactions and the reduction; event impacts: overall,
#'   condition-free, attributable and raw attributable risk, the attributable
#'   fraction, the reduction and, when the Shapley allocation is incomplete,
#'   the part not allocated), `ranks` (with draws: how often each
#'   condition ranks 1st, 2nd, ... by contribution, and its mean rank; see
#'   `$ranks` of [deconflate()]), `diagnostics` (lines of text) and `notes`.
#' @export
summary.dc_result <- function(object, ...) {
  tt <- object$totals
  totals <- totals_rows(
    c("raw total", "adjusted total", "interactions", "reduction"),
    c(tt$raw_total %||% NA_real_, tt$adjusted_total, tt$interaction_total,
      reduction(tt$adjusted_total, tt$raw_total %||% NA_real_)),
    lower = c(NA, tt$adjusted_total_lower %||% NA, NA, NA),
    upper = c(NA, tt$adjusted_total_upper %||% NA, NA, NA),
    stats = lapply(stats::setNames(nm = c("mean", "median", "q25", "q75")),
                   function(s) c(NA, tt[[paste0("adjusted_total_", s)]] %||% NA, NA, NA)))
  summary_object(object, totals, event = FALSE)
}

#' @rdname summary.dc_result
#' @export
summary.dc_event_result <- function(object, ...) {
  s <- object$attributable$summary
  q <- c("overall risk", "condition-free risk", "attributable risk", "attributable fraction")
  v <- c(s$overall_risk, s$condition_free_risk, s$attributable, s$attributable_fraction)
  lo <- c(NA, NA, s$attributable_lower %||% NA, NA)
  hi <- c(NA, NA, s$attributable_upper %||% NA, NA)
  if (!is.null(s$raw_attributable)) {
    q <- c(q, "raw attributable risk", "reduction")
    v <- c(v, s$raw_attributable, reduction(s$attributable, s$raw_attributable))
    lo <- c(lo, NA, NA)
    hi <- c(hi, NA, NA)
  }
  if (isTRUE(abs(s$unallocated) > max(1e-8 * abs(s$attributable), 1e-12))) {
    q <- c(q, "not allocated")
    v <- c(v, s$unallocated)
    lo <- c(lo, NA)
    hi <- c(hi, NA)
  }
  st <- lapply(stats::setNames(nm = c("mean", "median", "q25", "q75")), function(k) {
    x <- rep(NA_real_, length(q))
    x[q == "attributable risk"] <- s[[paste0("attributable_", k)]] %||% NA_real_
    x
  })
  out <- summary_object(object, totals_rows(q, v, lo, hi, st), event = TRUE)
  out$units <- "hazard ratio; risks as proportions"
  if (identical(object$risk_given, "baseline")) {
    out$notes <- c("The condition-free risk was given; the model computed the overall risk.", out$notes)
  }
  out
}

# A ranks table (first column: the condition or group) as printed.
print_ranks <- function(r) {
  r <- r[order(r$mean_rank), , drop = FALSE]
  p <- as.matrix(r[, grep("^rank_", names(r)), drop = FALSE])
  tab <- data.frame(r[[1]], `mean rank` = sprintf("%.2f", r$mean_rank),
                    matrix(sprintf("%.2f", p), nrow = nrow(p), dimnames = list(NULL, sub("^rank_", "", colnames(p)))),
                    check.names = FALSE, stringsAsFactors = FALSE)
  names(tab)[1] <- names(r)[1]
  print(tab, row.names = FALSE, right = TRUE)
}

reduction <- function(adjusted, raw) if (isTRUE(abs(raw) > 0)) 1 - adjusted / raw else NA_real_

totals_rows <- function(quantity, value, lower, upper, stats = NULL) {
  out <- data.frame(quantity = quantity, value = as.numeric(value), lower = as.numeric(lower), upper = as.numeric(upper),
                    stringsAsFactors = FALSE)
  for (s in c("mean", "median", "q25", "q75")) out[[s]] <- as.numeric(stats[[s]] %||% rep(NA_real_, length(quantity)))
  out
}

summary_object <- function(object, totals, event) {
  ct <- object$contributions
  contributions <- if (!is.null(ct)) {
    out <- data.frame(condition = ct$condition, contribution = ct$contribution, stringsAsFactors = FALSE)
    if (!is.null(ct$lower)) {
      out$lower <- ct$lower
      out$upper <- ct$upper
    }
    out$main <- ct$main
    out$interaction <- ct$interaction
    out$share <- ct$share
    out
  }
  a <- object$adjusted
  alone <- if (event) data.frame(condition = a$condition, risk_alone = a$risk_alone, rr_alone = a$rr_alone,
                                 rd_alone = a$rd_alone, stringsAsFactors = FALSE)
  d <- object$diagnostics
  h <- object$heterogeneity
  diagnostics <- c(
    sprintf("Residual %s; condition number %s; sign changes %d%s.", fmt_num(d$max_reconstruction_residual),
            fmt_num(d$condition_number), d$n_sign_changes,
            if (d$n_sign_changes) sprintf(" (%s)", d$sign_changes) else ""),
    if (!is.na(d$feasibility)) sprintf("Feasibility: %s.", d$feasibility),
    if (!is.null(h) && nrow(h)) sprintf("Pooled or over-determined items: %d (see $heterogeneity and $estimates).", nrow(h)),
    unknown_pairs_line(object$unknown_pairs),
    uncertainty_line(object$draws))
  structure(list(method = object$method, outcome = object$outcome, units = object$units, event = event,
                 impacts = impact_table(object, contributions = FALSE, rows = TRUE), alone = alone,
                 contributions = contributions, groups = object$groups, totals = totals, ranks = object$ranks,
                 group_ranks = object$group_ranks,
                 diagnostics = diagnostics, notes = object$notes),
            class = "summary.dc_result")
}

#' @export
print.summary.dc_result <- function(x, ...) {
  lab <- if (!is.null(x$outcome)) sprintf(" - %s", x$outcome) else ""
  un <- if (!is.null(x$units) && !is.na(x$units)) sprintf(" [%s]", x$units) else ""
  cat_wrapped(sprintf("Adjustment for co-occurring conditions (%s)%s%s", x$method, lab, un))
  cat("\nImpacts\n")
  print_table(x$impacts)
  if (!is.null(x$alone)) {
    cat("\nRisk with only these conditions (rr, rd: against the condition-free group)\n")
    print_table(x$alone)
  }
  if (!is.null(x$contributions)) {
    cat(if (isTRUE(x$event)) "\nContributions to the attributable risk (Shapley allocation)\n" else
      "\nContributions to the adjusted total (Shapley values)\n")
    print_table(x$contributions)
  }
  if (!is.null(x$groups)) {
    cat("\nContributions by group (sums of the conditions' contributions)\n")
    print_table(group_print_table(x$groups), left = c("group", "conditions"))
  }
  cat("\nTotals\n")
  tot <- x$totals
  for (s in c("lower", "upper", "mean", "median", "q25", "q75")) if (all(is.na(tot[[s]]))) tot[[s]] <- NULL
  print_table(tot, left = "quantity", hide = "quantity")
  if (!is.null(x$ranks)) {
    cat("\nRank by contribution over the draws (share of draws in each place)\n")
    print_ranks(x$ranks)
  }
  if (!is.null(x$group_ranks)) {
    cat("\nRank of the groups over the draws\n")
    print_ranks(x$group_ranks)
  }
  cat("\nDiagnostics\n")
  cat_wrapped(x$diagnostics)
  print_notes(x$notes, title = "Notes")
  invisible(x)
}
