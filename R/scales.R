# Non-linear scales for additive impact tables (v0.7 item 3; design note
# section 23) ------------------------------------------------------------------
#
# An additive impact table can state its scale (dc_impacts(scale = )):
#
# * "additive" (default): y(c) = sum_d b_d c_d + sum_T delta_T all_T(c).
# * "multiplicative": Y(c) = Y0 * exp(eta(c)), eta(c) = sum_d theta_d c_d +
#   sum_T theta_T all_T(c). Values are % of the outcome lost (4.8 = 4.8% less
#   than without the condition): a row's value is 100 * (1 - ratio), the ratio
#   of mean outcomes of the two groups it compares (within strata of its
#   adjustment set, combined with Mantel-Haenszel-type weights, as adjusted
#   risk ratios of event impacts). Y0 cancels. The aggregate is the % of the
#   condition-free outcome lost on average, 100 * (1 - E[exp(eta)]).
# * "logit": Y(c) = lo + (hi - lo) * plogis(alpha + eta(c)) for an outcome
#   with bounds lo and hi. alpha is set so that the population mean equals
#   `overall_mean` (or the condition-free mean equals `baseline_mean`), as h0
#   is for event impacts. Values are points lost: a row's value is the mean
#   outcome of units without the row's conditions minus that of units with
#   them (adjusted: within strata, as adjusted risk differences). The
#   aggregate is the condition-free mean minus the population mean.
#
# Both are solved with the machinery of event impacts (event_row_setup(),
# event_row_value(), solve_event_rows()), and contributions are Shapley
# values cell by cell, as for the attributable risk. The result is an
# ordinary dc_result (adjusted losses, contributions, totals).

impact_scales <- c("additive", "multiplicative", "logit")

# The scale and bounds of an impact table.
impact_scale <- function(imp) {
  if (is.null(imp)) return("additive")
  attr(imp, "scale") %||% "additive"
}
impact_bounds <- function(imp) attr(imp, "bounds")

# Does the model need a level (an overall or baseline mean)? Its valid range,
# for the level or the risk of event impacts. The input key of the level is
# "mean" (logit tables) or "risk" (event impacts).
level_keys <- c("risk", "mean")
level_key <- function(model) if (has_level(model)) "mean" else "risk"
is_level_key <- function(k) length(k) == 1L && !is.na(k) && k %in% level_keys
has_level <- function(model) !is.null(model$impacts) && identical(impact_scale(model$impacts), "logit")
level_range <- function(model) if (has_level(model)) impact_bounds(model$impacts) else c(0, 1)
level_ok <- function(model, x) {
  r <- level_range(model)
  length(x) == 1L && is.finite(x) && x > r[1] && x < r[2]
}
level_label <- function(kind, model = NULL) {
  if (!is.null(model) && has_level(model)) {
    return(if (identical(kind, "baseline")) "baseline mean" else "overall mean")
  }
  risk_label(kind)
}

# Starting values for reruns of a result (event impacts: log hazard
# multipliers; non-linear scales: the terms; additive: none).
start_of <- function(res) {
  if (inherits(res, "dc_event_result")) return(log(res$adjusted$adjusted))
  res$theta
}

# Check a scale and its bounds against the values of an impact table, and
# return them (list(scale, bounds)).
check_scale <- function(scale, bounds, value, condition, event) {
  if (is.null(scale)) scale <- "additive"
  if (!is.character(scale) || length(scale) != 1L || !(scale %in% impact_scales)) {
    dc_stop("input", "`scale` must be \"additive\", \"multiplicative\" or \"logit\".")
  }
  if (event && scale != "additive") {
    dc_stop("unsupported", "`scale` applies to additive impacts only: event impacts have the scale of their measure.")
  }
  if (scale != "logit") {
    if (!is.null(bounds)) dc_stop("input", "`bounds` are used only with scale = \"logit\".")
  } else {
    if (is.null(bounds)) {
      dc_stop("input", "scale = \"logit\" needs `bounds`: the lowest and highest possible values of the outcome, e.g. bounds = c(0, 100).")
    }
    if (!is.numeric(bounds) || length(bounds) != 2L || !all(is.finite(bounds)) || bounds[1] >= bounds[2]) {
      dc_stop("input", "`bounds` must be two finite numbers, the lower first, e.g. c(0, 100).")
    }
    bounds <- as.numeric(bounds)
    bad <- abs(value) >= bounds[2] - bounds[1]
    if (any(bad)) {
      dc_stop("input", sprintf("Points lost on the logit scale must be smaller than the range of the bounds (check: %s).",
                               paste(condition[bad], collapse = ", ")))
    }
  }
  if (scale == "multiplicative") {
    bad <- value >= 100
    if (any(bad)) {
      dc_stop("input", sprintf("On the multiplicative scale, values are %% of the outcome lost and must be below 100 (check: %s).",
                               paste(condition[bad], collapse = ", ")))
    }
  }
  list(scale = scale, bounds = if (scale == "logit") bounds)
}

# Set the scale of an impact table (dc_read_inputs(scale = , bounds = )).
set_scale <- function(imp, scale = NULL, bounds = NULL) {
  if (is.null(scale) && is.null(bounds)) return(imp)
  new_scale <- scale %||% impact_scale(imp)
  # The table's bounds are kept only while it stays on the logit scale.
  b <- bounds %||% (if (identical(new_scale, "logit")) impact_bounds(imp))
  sc <- check_scale(new_scale, b, imp$value, imp$condition, impact_kind(imp) == "event")
  attr(imp, "scale") <- if (sc$scale != "additive") sc$scale
  attr(imp, "bounds") <- sc$bounds
  imp
}

# The level of a logit table: `overall_mean` or `baseline_mean`, as
# check_overall_risk() does for the risk (list(value, dist, kind)); NULL
# for other tables.
check_level <- function(overall_mean, baseline_mean, model) {
  if (!has_level(model)) {
    if (!is.null(overall_mean) || !is.null(baseline_mean)) {
      dc_stop("unsupported", sprintf("`%s` is used only for impact tables on the logit scale (dc_impacts(scale = \"logit\")).",
                                     if (!is.null(overall_mean)) "overall_mean" else "baseline_mean"))
    }
    return(NULL)
  }
  b <- impact_bounds(model$impacts)
  rng <- sprintf("between %s and %s", format(b[1]), format(b[2]))
  if (is.null(overall_mean) && is.null(baseline_mean)) {
    dc_stop("input", sprintf("Impacts on the logit scale need `overall_mean` (the mean outcome in the whole population) or `baseline_mean` (in the condition-free group), %s: a number or a distribution.", rng))
  }
  if (!is.null(overall_mean) && !is.null(baseline_mean)) {
    dc_stop("input", "Give either `overall_mean` or `baseline_mean`, not both: the model sets one from the other.")
  }
  kind <- if (is.null(baseline_mean)) "overall" else "baseline"
  x <- if (kind == "overall") overall_mean else baseline_mean
  arg <- paste0(kind, "_mean")
  if (inherits(x, "dc_dist")) {
    v <- x$mean
    if (!is.finite(v) || v <= b[1] || v >= b[2]) {
      dc_stop("input", sprintf("The mean of the `%s` distribution must lie strictly %s (the bounds).", arg, rng))
    }
    return(list(value = v, dist = x, kind = kind))
  }
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= b[1] || x >= b[2]) {
    dc_stop("input", sprintf("`%s` must be a single number strictly %s (the bounds), or a distribution.", arg, rng))
  }
  list(value = x, dist = NULL, kind = kind)
}

# alpha of a logit table: the population mean equals `level` (kind
# "overall"), or the condition-free mean does ("baseline").
scale_alpha <- function(eta, prob, level, kind, bounds) {
  q <- (level - bounds[1]) / (bounds[2] - bounds[1])
  if (!is.finite(q) || q <= 0 || q >= 1) {
    dc_stop("infeasible", sprintf("The %s mean (%g) is not within the bounds.", kind, level))
  }
  if (identical(kind, "baseline")) return(stats::qlogis(q))
  keep <- prob > 0
  gap <- function(a) sum(prob[keep] * stats::plogis(a + eta[keep])) - q
  root_or_stop(gap, c(-30, 30), "nonconvergence", "No condition-free level gives this overall mean.", tol = 1e-14,
               extend = "yes")
}

# Adjust impacts on a multiplicative or logit scale on a joint distribution.
# `level`: the overall or (level_kind = "baseline") condition-free mean of a
# logit table. `start`: starting values of the terms (e.g. the central
# fit's). `details`: also the local row equations (`$conflation`).
adjust_scale <- function(model, level = NULL, joint, warn = TRUE, allocate = TRUE, start = NULL,
                         frozen_se = NULL, level_kind = "overall", details = TRUE, pool = "random") {
  imp <- model$impacts
  sc <- impact_scale(imp)
  logit <- sc == "logit"
  bounds <- impact_bounds(imp)
  if (logit && is.null(level)) {
    dc_stop("input", "Impacts on the logit scale need `overall_mean` or `baseline_mean` (give them to deconflate(); sensitivity() and threshold() take its result).")
  }
  ids <- model$conditions$condition
  specs <- impact_specs(model)
  members <- model_terms(specs, ids)
  terms <- names(members)
  k <- length(terms)
  cells <- joint$cells
  prob <- joint$prob
  Fm <- term_matrix(cells, members)
  meas <- if (logit) "RD" else "HR"
  setups <- lapply(specs, function(s) {
    s$measure <- meas
    event_row_setup(s, cells, prob, members)
  })
  y <- vapply(specs, `[[`, numeric(1), "value")
  to_scale <- function(v) if (logit) v else log(1 - v / 100)
  from_scale <- function(x) if (logit) x else 100 * (1 - exp(x))
  target <- to_scale(y)
  se0 <- if (is.null(frozen_se)) vapply(specs, function(s) row_se(row_dist(model, "impacts", s$row), to_scale), numeric(1))
  # Rows about the same quantity are pooled (random effects by default).
  pl <- pool_impact_rows(specs, target, se0, pool = pool, frozen = frozen_se, between = model$between)
  se <- pl$se
  target <- target + pl$shift
  se[is.na(se)] <- 1
  exact <- se == 0
  lo <- if (logit) bounds[1] else 0
  width <- if (logit) bounds[2] - bounds[1] else 1
  row_values <- function(theta) {
    eta <- as.vector(Fm %*% theta)
    if (!all(is.finite(eta))) return(rep(Inf, length(specs)))
    if (logit) {
      a <- tryCatch(scale_alpha(eta, prob, level, level_kind, bounds), deconflate_error = function(e) NA_real_)
      if (!is.finite(a)) return(rep(Inf, length(specs)))
      Y <- lo + width * stats::plogis(a + eta)
      -vapply(seq_along(specs), function(r) event_row_value(setups[[r]], "RD", theta, NULL, Y, prob), numeric(1))
    } else {
      mult <- exp(eta)
      vapply(seq_along(specs), function(r) event_row_value(setups[[r]], "HR", theta, mult, NULL, prob), numeric(1))
    }
  }
  eval_F <- function(theta) row_values(theta) - target
  labels <- sprintf("row %s (%s)", vapply(specs, `[[`, numeric(1), "row"), vapply(specs, `[[`, character(1), "term"))
  st <- if (!is.null(start) && length(start) == k && all(is.finite(start))) start else rep(0, k)
  sol <- solve_event_rows(eval_F, st, se, exact, labels, terms, what = sprintf("the %s model", sc),
                          given = if (logit) "the overall or baseline mean" else "the prevalences and associations")
  theta <- stats::setNames(sol$theta, terms)

  # Losses on the outcome's scale.
  eta <- as.vector(Fm %*% theta)
  a <- if (logit) scale_alpha(eta, prob, level, level_kind, bounds)
  value_at <- function(lp) if (logit) lo + width * stats::plogis(a + lp) else 100 * exp(lp)
  y0 <- value_at(0)
  loss_at <- function(lp) y0 - value_at(lp)
  mean_y <- sum(prob * value_at(eta))
  aggregate <- y0 - mean_y
  lp_of <- function(present, th) {
    lp <- 0
    for (j in seq_along(members)) if (all(members[[j]] %in% present)) lp <- lp + th[j]
    lp
  }
  # Each term: a condition alone against the condition-free group; a combination,
  # its interaction (multiplicative: 100 * (1 - exp(theta)), as a row
  # adjusted for all; logit: the interaction contrast in points at the
  # condition-free level).
  adj <- vapply(seq_len(k), function(j) {
    m <- members[[j]]
    if (!logit || length(m) == 1L) return(if (logit) loss_at(lp_of(m, theta)) else from_scale(theta[[j]]))
    tot <- 0
    for (size in 0:length(m)) {
      for (S in utils::combn(m, size, simplify = FALSE)) {
        tot <- tot + (-1)^(length(m) - size) * loss_at(lp_of(S, theta))
      }
    }
    tot
  }, numeric(1))

  term_of_row <- vapply(specs, `[[`, character(1), "term")
  # Raw value of a term: its row when it has exactly one, or the pooled
  # value of its rows when they describe the same quantity.
  raw <- term_raw(terms, specs, target, se, function(z, i) from_scale(z), y = y)
  combo <- !(terms %in% ids)
  sign_change <- !combo & is.finite(adj) & !is.na(raw) & abs(raw) > 1e-12 & abs(adj) > 1e-12 & sign(adj) != sign(raw)
  if (warn && any(sign_change)) {
    dc_warn("sign_change", sprintf(
      "Adjusted impacts change sign for %s. The raw impacts are smaller than the associated conditions alone would produce on the %s scale; check the estimates, and whether they come from populations in which the conditions co-occur differently. deconflate(diagnose = TRUE) shows which inputs drive this.",
      paste(terms[sign_change], collapse = ", "), sc), terms = terms[sign_change])
  }

  # Contributions: Shapley values cell by cell; own part with the
  # interactions set to zero (same level), and the rest.
  n <- length(ids)
  if (allocate) {
    shapley_for <- function(th) {
      th <- unname(th)
      loss <- function(x) loss_at(lp_of(ids[x[ids] == 1], th))
      withCallingHandlers(shapley_by_cell(joint, loss),
                          deconflate_incomplete_allocation = function(w) invokeRestart("muffleWarning"))
    }
    by_id <- function(s) unname(s$shapley[match(ids, s$condition)])
    contrib <- by_id(shapley_for(theta))
    main <- if (any(combo)) by_id(shapley_for(ifelse(combo, 0, theta))) else contrib
  } else {
    contrib <- main <- rep(NA_real_, n)
  }
  inter <- contrib - main
  share <- if (is.finite(aggregate) && abs(aggregate) > 0) contrib / aggregate else rep(NA_real_, n)

  conflation <- NULL
  if (details) {
    h <- 1e-6
    A <- vapply(seq_len(k), function(j) {
      e <- rep(0, k)
      e[j] <- h
      (row_values(theta + e) - row_values(theta - e)) / (2 * h)
    }, numeric(length(specs)))
    A <- matrix(A, nrow = length(specs), dimnames = list(paste0("impacts:", vapply(specs, `[[`, numeric(1), "row")), terms))
    conflation <- list(A = A, terms = members, local = TRUE)
  }
  estimates <- data.frame(table = "impacts", row = vapply(specs, `[[`, numeric(1), "row"),
                          item = term_of_row, among = imp$among, adjusted_for = imp$adjusted_for, study = imp$study,
                          value = y, sd = ifelse(exact, 0, from_scale_sd(se, target, logit)),
                          fitted = from_scale(sol$f + target),
                          std_residual = ifelse(exact, NA_real_, sol$f / se), stringsAsFactors = FALSE)
  adjusted <- data.frame(condition = terms, kind = ifelse(combo, "interaction", "condition"),
                         raw = raw, adjusted = unname(adj),
                         change = ifelse(!combo & !is.na(raw) & raw != 0, adj / raw - 1, NA_real_),
                         rows = vapply(terms, function(t) sum(term_of_row == t), integer(1), USE.NAMES = FALSE),
                         stringsAsFactors = FALSE)
  adjusted[[if (logit) "odds_ratio" else "ratio"]] <- unname(exp(theta))
  level_info <- if (logit) {
    data.frame(bounds_low = bounds[1], bounds_high = bounds[2], given = level_kind, overall_mean = mean_y,
               condition_free_mean = y0, stringsAsFactors = FALSE)
  }
  structure(list(
    adjusted = adjusted,
    totals = data.frame(raw_total = NA_real_, adjusted_total = aggregate, interaction_total = sum(inter)),
    contributions = data.frame(condition = ids, contribution = contrib, main = main, interaction = inter,
                               share = share, stringsAsFactors = FALSE),
    estimates = estimates,
    fit = list(Q = sol$Q, df = sol$df, p = if (is.finite(sol$Q)) stats::pchisq(sol$Q, sol$df, lower.tail = FALSE) else NA_real_),
    diagnostics = data.frame(method = sprintf("full model, %s scale", sc), max_reconstruction_residual = sol$residual,
                             condition_number = sol$condition, n_sign_changes = sum(sign_change),
                             sign_changes = paste(terms[sign_change], collapse = ", "),
                             feasibility = sprintf("joint distribution fitted (max residual %.1e)", joint$max_residual),
                             stringsAsFactors = FALSE),
    conflation = conflation, joint = joint, model = model, method = sprintf("full model, %s scale", sc),
    outcome = impact_meta(imp)$outcome, units = impact_meta(imp)$units, row_se = se,
    theta = unname(theta), scale = sc, level = level_info, terms = members
  ), class = "dc_result")
}

# The SD of a row on the value's own scale, from its SD on the solving scale
# (only for $estimates; the multiplicative scale is log(1 - L/100)).
from_scale_sd <- function(se, target, logit) {
  if (logit) return(se)
  100 * exp(target) * se
}

# The scale and bounds of the impact tables of a model read by
# dc_read_inputs(): one value for every table, or by outcome (a named vector
# or list).
apply_scales <- function(model, scale = NULL, bounds = NULL) {
  if (is.null(scale) && is.null(bounds)) return(model)
  if (!inherits(model, "dc_outcomes_model")) {
    model$impacts <- set_scale(model$impacts, scale, bounds)
    return(model)
  }
  nm <- names(model$models)
  by_outcome <- function(x, one, arg) {
    out <- stats::setNames(vector("list", length(nm)), nm)
    if (is.null(x)) return(out)
    if (one(x) && is.null(names(x))) {
      for (o in nm) out[o] <- list(x)
      return(out)
    }
    if (is.null(names(x)) || any(!names(x) %in% nm)) {
      dc_stop("input", sprintf("With several impact tables, `%s` is one value for all tables or given by outcome (outcomes: %s).",
                               arg, join_and(nm)))
    }
    for (o in names(x)) out[o] <- list(x[[o]])
    out
  }
  sc <- by_outcome(scale, function(x) is.character(x) && length(x) == 1L, "scale")
  bd <- by_outcome(bounds, function(x) is.numeric(x) && length(x) == 2L, "bounds")
  for (o in nm) {
    model$models[[o]]$impacts <- tryCatch(set_scale(model$models[[o]]$impacts, sc[[o]], bd[[o]]),
                                          deconflate_error = function(e) {
                                            e$message <- sprintf("Outcome '%s': %s", o, conditionMessage(e))
                                            stop(e)
                                          })
  }
  model
}
