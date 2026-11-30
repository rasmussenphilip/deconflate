# Internal helpers -----------------------------------------------------------

`%||%` <- function(x, y) if (is.null(x)) y else x

check_numeric <- function(x, name) {
  if (!is.numeric(x) || anyNA(x) || any(!is.finite(x))) {
    dc_stop("input", sprintf("`%s` must be numeric, finite and without missing values.",
                     name))
  }
  invisible(x)
}

check_choices <- function(x, choices, name) {
  bad <- setdiff(unique(x), choices)
  if (length(bad)) {
    dc_stop("input", sprintf("Invalid `%s`: %s. Allowed: %s.", name,
                     paste(sprintf("'%s'", bad), collapse = ", "),
                     paste(sprintf("'%s'", choices), collapse = ", ")))
  }
  invisible(x)
}

# Condition ids are used in keys such as "assoc:d1:d2" and in "a; b" lists.
check_ids <- function(id) {
  if (anyNA(id) || any(!nzchar(id))) dc_stop("input", "Condition ids must be non-empty.")
  if (anyDuplicated(id)) dc_stop("input", "Condition ids must be unique.")
  bad <- grepl("[|;:]", id) | id != trimws(id)
  if (any(bad)) {
    dc_stop("input", sprintf("Condition ids must not contain '|', ';' or ':' or surrounding spaces (check: %s).",
                     paste(id[bad], collapse = ", ")))
  }
  if (any(tolower(id) %in% c("all", "others"))) dc_stop("input", "'all' and 'others' are reserved and cannot be condition ids.")
  if (any(grepl("^no\\s", id, ignore.case = TRUE))) {
    dc_stop("input", "Condition ids must not start with 'no ' (it marks absent conditions in `among`).")
  }
  invisible(id)
}

# Is an adjustment result usable as an estimate? Non-finite values never
# count as a successful estimate. Used by the draws, sensitivity()
# and the threshold searches.
result_is_finite <- function(r) {
  if (inherits(r, "dc_event_result")) {
    a <- r$adjusted$adjusted
    ok <- length(a) > 0 && all(is.finite(a)) && all(a > 0)
    if (ok && !is.null(r$attributable)) {
      ok <- is.finite(r$attributable$summary$attributable) &&
        (is.null(r$contributions) || all(is.finite(r$contributions$contribution)))
    }
    return(ok)
  }
  inherits(r, "dc_result") && all(is.finite(r$adjusted$adjusted)) &&
    all(is.finite(r$contributions$contribution)) && is.finite(r$totals$adjusted_total)
}

# Names of the conditions with non-finite adjusted values.
nonfinite_conditions <- function(r) {
  a <- r$adjusted
  paste(a$condition[!is.finite(a$adjusted)], collapse = ", ")
}

# Recycle an optional per-row argument to length n.
recycle_arg <- function(x, n, name) {
  if (length(x) == 1L) return(rep(x, n))
  if (length(x) != n) {
    dc_stop("input", sprintf("`%s` must have length 1 or %d.", name, n))
  }
  x
}

# Unordered pair key, e.g. pair_key("b", "a") == "a|b".
pair_key <- function(a, b) {
  ifelse(a < b, paste(a, b, sep = "|"), paste(b, a, sep = "|"))
}

# Split "a; b; c" into c("a", "b", "c"); NA or "" gives character(0).
split_ids <- function(x) {
  if (length(x) != 1L) {
    if (length(x) == 0L) return(character(0))
    dc_stop("input", "split_ids() takes a single string.")
  }
  if (is.na(x) || !nzchar(trimws(x))) return(character(0))
  trimws(strsplit(x, ";", fixed = TRUE)[[1]])
}

# All 2^n combinations of n binary condition indicators (rows = combinations).
condition_cells <- function(n) {
  idx <- seq_len(2^n) - 1
  m <- vapply(seq_len(n), function(j) (idx %/% 2^(j - 1)) %% 2,
              numeric(length(idx)))
  matrix(m, ncol = n)
}

weighted_quantile <- function(x, w, probs) {
  o <- order(x)
  x <- x[o]
  w <- w[o] / sum(w)
  cw <- cumsum(w)
  vapply(probs, function(p) x[which(cw >= p - 1e-12)[1]], numeric(1))
}

# Check the risk that fixes the baseline of an event model: the overall risk
# (in the whole population) or the baseline risk (in the condition-free group);
# exactly one of them. Each is a proportion in (0, 1), or a distribution
# (dc_dist) whose support lies in (0, 1). Returns the central value (the
# distribution's mean), the distribution (or NULL) and `kind` ("overall" or
# "baseline").
check_overall_risk <- function(overall_risk, event_model, baseline_risk = NULL) {
  if (!isTRUE(event_model)) {
    if (!is.null(overall_risk) || !is.null(baseline_risk)) {
      dc_stop("unsupported", sprintf("`%s` is used only for event impacts (an impact table with a measure column: HR, rate_ratio, RR, OR or RD).",
                       if (!is.null(overall_risk)) "overall_risk" else "baseline_risk"))
    }
    return(list(value = NULL, dist = NULL))
  }
  if (is.null(overall_risk) && is.null(baseline_risk)) {
    dc_stop("input", "An event impact table (a measure column) needs `overall_risk` (the risk of the event in the whole population over the period of the estimates) or `baseline_risk` (the risk in the condition-free group): a proportion, e.g. 0.25, or a distribution such as dist_beta(250, 750).")
  }
  if (!is.null(overall_risk) && !is.null(baseline_risk)) {
    dc_stop("input", "Give either `overall_risk` or `baseline_risk`, not both: the model sets one from the other.")
  }
  kind <- if (is.null(baseline_risk)) "overall" else "baseline"
  x <- if (kind == "overall") overall_risk else baseline_risk
  arg <- paste0(kind, "_risk")
  if (inherits(x, "dc_dist")) {
    sp <- dist_support(x)
    if (min(sp[, 1]) < 0 || max(sp[, 2]) > 1) {
      dc_stop("input", sprintf("The distribution of `%s` must lie between 0 and 1 (its support is %s).",
                       arg, format_support(x)))
    }
    v <- x$mean
    if (!is.finite(v) || v <= 0 || v >= 1) {
      dc_stop("input", sprintf("The mean of the `%s` distribution must lie strictly between 0 and 1.", arg))
    }
    return(list(value = v, dist = x, kind = kind))
  }
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0 || x >= 1) {
    dc_stop("input", sprintf("`%s` must be a single proportion strictly between 0 and 1, or a distribution.", arg))
  }
  list(value = x, dist = NULL, kind = kind)
}

# Label of the risk input of an event model.
risk_label <- function(kind) if (identical(kind, "baseline")) "baseline risk" else "overall risk"
