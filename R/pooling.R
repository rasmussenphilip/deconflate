# Partial pooling of unknown interactions and associations (v0.7 item 5;
# design note section 24) ----------------------------------------------------
#
# Inputs that no row estimates are fixed by default: an interaction without
# a combination row is zero, a pair without an association row is filled in
# by the joint fit (maximum entropy). With pooling, they get a common
# distribution informed by the inputs that are estimated, and are drawn in
# the uncertainty runs. Pooling adds rows to the model, each with a
# distribution, so that the central estimate, the draws, sensitivity() and
# the threshold tools treat them like any entered row:
#
# * unknown_associations = "pooled": every pair without an association row
#   gets a crude odds-ratio row exp(m), drawn from lognormal(m, sd); m and
#   sd are the mean and SD (n - 1) of the log odds ratios of the pairs with
#   a crude pair row, at the central joint fit (at least 3). A dc_dist on the
#   odds-ratio scale can be given instead (central value: its median).
# * unknown_interactions = "pooled": every pair (unknown_triples = TRUE:
#   also every triple) without a combination term gets a row for the
#   combination adjusted for all, at "no interaction" (0; event impacts: a
#   hazard ratio of 1), drawn from normal(0, (tau * s)^2) with s the smallest
#   |adjusted impact| of its conditions (event impacts: lognormal(0, tau) on
#   the hazard ratio). tau is the root mean square of the estimated pairwise
#   interactions (relative to the smaller |adjusted impact| of their two
#   conditions; event impacts: their log hazard ratios), at least 3, fixed at
#   its estimate. A number gives tau directly. Not available on the logit
#   scale (an interaction row is in points there, not on the model's scale).

pooling_requested <- function(unknown_interactions, unknown_associations, unknown_triples) {
  !identical(unknown_interactions, "zero") || !identical(unknown_associations, "fitted") ||
    !isFALSE(unknown_triples)
}

check_pooling_args <- function(unknown_interactions, unknown_associations, unknown_triples) {
  ok_i <- identical(unknown_interactions, "zero") || identical(unknown_interactions, "pooled") ||
    (is.numeric(unknown_interactions) && length(unknown_interactions) == 1L && is.finite(unknown_interactions) &&
       unknown_interactions > 0)
  if (!ok_i) {
    dc_stop("input", "`unknown_interactions` must be \"zero\" (the default), \"pooled\" or a positive number (the SD tau).")
  }
  ok_a <- identical(unknown_associations, "fitted") || identical(unknown_associations, "pooled") ||
    inherits(unknown_associations, "dc_dist")
  if (!ok_a) {
    dc_stop("input", "`unknown_associations` must be \"fitted\" (the default), \"pooled\" or a distribution of the odds ratio (e.g. dist_lognormal(log(1.5), 0.5)).")
  }
  if (!is.logical(unknown_triples) || length(unknown_triples) != 1L || is.na(unknown_triples)) {
    dc_stop("input", "`unknown_triples` must be TRUE or FALSE.")
  }
  if (unknown_triples && identical(unknown_interactions, "zero")) {
    dc_stop("input", "`unknown_triples = TRUE` needs `unknown_interactions` (\"pooled\" or a number).")
  }
  invisible(TRUE)
}

# Add a row to a table of a model, with its distribution; returns the model
# and the row's key.
add_pooled_row <- function(model, table, new, dist) {
  m <- replace_rows(model, table, rep(FALSE, nrow(model[[table]] %||% data.frame())), new)
  r <- max(m[[table]]$row)
  key <- paste0(table, ":", r)
  if (is.null(m$distributions)) m$distributions <- list()
  m$distributions[[key]] <- dist
  list(model = m, key = key)
}

# Pool the unknown associations of a model (population). `pool`: as in
# deconflate(). Returns list(model, info, note); info NULL when nothing was
# added.
pool_associations <- function(model, unknown_associations, pool = "random") {
  if (identical(unknown_associations, "fitted")) return(list(model = model, info = NULL, note = NULL))
  pt <- pair_tables(as_population(model), pool = pool)
  unk <- pt[pt$status == "unknown", , drop = FALSE]
  if (!nrow(unk)) {
    return(list(model = model, info = NULL,
                note = "unknown_associations: every pair has an association row, so nothing was pooled."))
  }
  if (identical(unknown_associations, "pooled")) {
    known <- pt[pt$status == "specified", , drop = FALSE]
    if (nrow(known) < 3L) {
      dc_stop("input", sprintf("unknown_associations = \"pooled\" needs at least 3 pairs with a crude pair row (the model has %d); give the distribution of the odds ratio instead, e.g. unknown_associations = dist_lognormal(log(1.5), 0.5).",
                               nrow(known)))
    }
    jt <- event_joint(as_population(model), NULL, pool = pool)
    ids <- jt$conditions
    J <- crossprod(jt$cells * jt$prob, jt$cells)
    i1 <- match(known$condition1, ids)
    i2 <- match(known$condition2, ids)
    lor <- log(joint_to_or(J[cbind(i1, i2)], diag(J)[i1], diag(J)[i2]))
    m <- mean(lor)
    s <- stats::sd(lor)
    if (!is.finite(s) || s <= 0) {
      dc_stop("input", "unknown_associations = \"pooled\": the pairs with rows have the same odds ratio, so there is no spread; give the distribution instead.")
    }
    d <- dist_lognormal(m, s)
    value <- exp(m)
    how <- sprintf("lognormal(%.3g, %.3g) on the odds ratio, from the log odds ratios of the %d pairs with a crude pair row (central value OR %.3g)",
                   m, s, nrow(known), value)
  } else {
    d <- unknown_associations
    value <- d$q(0.5)
    m <- log(value)
    s <- NA_real_
    known <- NULL
    how <- sprintf("the distribution given (central value OR %.3g, its median)", value)
  }
  keys <- character(0)
  for (r in seq_len(nrow(unk))) {
    new <- dc_associations(unk$condition1[r], unk$condition2[r], value, measure = "OR", study = "pooled (unknown pair)")
    ad <- add_pooled_row(model, "associations", new, d)
    model <- ad$model
    keys <- c(keys, ad$key)
  }
  pairs <- paste(unk$condition1, unk$condition2, sep = "-")
  note <- sprintf("Unknown associations pooled: %d pair%s without an association row (%s) %s drawn from %s; the central estimate uses that odds ratio instead of the joint fit's fill-in.",
                  nrow(unk), if (nrow(unk) == 1L) "" else "s", join_and(pairs), if (nrow(unk) == 1L) "is" else "are", how)
  list(model = model, note = note,
       info = list(pairs = pairs, keys = keys, meanlog = m, sdlog = s, odds_ratio = value,
                   n_estimated = if (is.null(known)) NA_integer_ else nrow(known)))
}

# Pool the unknown interactions of a model, given its central result
# `central` (for the adjusted impacts). Returns list(model, info, note).
pool_interactions <- function(model, central, unknown_interactions, unknown_triples = FALSE) {
  if (identical(unknown_interactions, "zero")) return(list(model = model, info = NULL, note = NULL))
  if (has_level(model)) {
    dc_stop("unsupported", "unknown_interactions is not available on the logit scale: interaction rows are in points there, not on the model's scale.")
  }
  event <- inherits(central, "dc_event_result")
  ids <- model$conditions$condition
  a <- central$adjusted
  adj <- stats::setNames(a$adjusted, a$condition)
  smallest <- function(g) min(abs(adj[g]))
  pair_terms <- a$condition[a$kind == "interaction" & lengths(strsplit(a$condition, ";", fixed = TRUE)) == 2L]
  if (identical(unknown_interactions, "pooled")) {
    z <- vapply(pair_terms, function(t) {
      g <- strsplit(t, ";", fixed = TRUE)[[1]]
      if (event) return(log(adj[[t]]))
      s <- smallest(g)
      if (s > 0) adj[[t]] / s else NA_real_
    }, numeric(1))
    z <- z[is.finite(z)]
    if (length(z) < 3L) {
      dc_stop("input", sprintf("unknown_interactions = \"pooled\" needs at least 3 estimated pairwise interactions (the model has %d); give the SD tau as a number instead, e.g. unknown_interactions = 0.25 (%s).",
                               length(z), if (event) "on the log hazard ratio" else "relative to the smaller adjusted impact"))
    }
    tau <- sqrt(mean(z^2))
    how <- sprintf("tau = %.3g, the root mean square of the %d estimated pairwise interactions%s", tau, length(z),
                   if (event) " (log hazard ratios)" else " (relative to the smaller adjusted impact of their conditions)")
  } else {
    tau <- unknown_interactions
    z <- NULL
    how <- sprintf("tau = %g (given)", tau)
  }
  combos <- utils::combn(ids, 2, simplify = FALSE)
  if (unknown_triples && length(ids) >= 3L) combos <- c(combos, utils::combn(ids, 3, simplify = FALSE))
  combos <- Filter(function(g) !(term_label(g) %in% a$condition), combos)
  if (!length(combos)) {
    return(list(model = model, info = list(tau = tau, terms = character(0), keys = character(0)),
                note = "unknown_interactions: every combination already has a term, so nothing was pooled."))
  }
  keys <- character(0)
  terms <- character(0)
  skipped <- character(0)
  for (g in combos) {
    lab <- term_label(g)
    if (event) {
      new <- dc_impacts(lab, 1, adjusted_for = "all", measure = "HR", study = "pooled (unknown interaction)")
      d <- dist_lognormal(0, tau)
    } else {
      s <- smallest(g)
      if (!is.finite(s) || s <= 0) {
        skipped <- c(skipped, lab)
        next
      }
      new <- dc_impacts(lab, 0, adjusted_for = "all", study = "pooled (unknown interaction)")
      d <- dist_normal(0, tau * s)
    }
    ad <- add_pooled_row(model, "impacts", new, d)
    model <- ad$model
    keys <- c(keys, ad$key)
    terms <- c(terms, lab)
  }
  note <- sprintf("Unknown interactions pooled: %d combination%s without a term %s drawn from %s, %s, fixed at that value; the central estimate is unchanged.",
                  length(terms), if (length(terms) == 1L) "" else "s", if (length(terms) == 1L) "is" else "are",
                  if (event) "lognormal(0, tau) on the hazard ratio" else "normal(0, (tau x the smallest adjusted impact of its conditions)^2)",
                  how)
  if (length(skipped)) note <- sprintf("%s Not drawn (an adjusted impact of 0): %s.", note, join_and(skipped))
  list(model = model, note = note,
       info = list(tau = tau, estimated = z, terms = terms, keys = keys, triples = unknown_triples))
}
