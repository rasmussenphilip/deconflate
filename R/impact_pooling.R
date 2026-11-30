# Pooling of impact rows that describe the same quantity --------------------
#
# Several impact rows can estimate the same quantity: the same condition or
# combination, within the same subgroup, adjusted for the same conditions, with
# the same measure (e.g. several studies of the crude milk loss of
# lameness). The weighted least-squares fit of the impact rows gives such a
# group the inverse-variance weighted mean of its rows (a fixed-effect
# estimate). With random effects (deconflate(pool = "random"), the default,
# as for association rows), the group's between-study variance tau^2
# (DerSimonian-Laird, on the scale of the fit) is added to the variance of
# each of its rows, so that the fit gives the group its random-effects mean,
# and the rows of other groups are weighted against it accordingly.
#
# In the draws, the rows keep the SDs of the central estimate, and a standard
# normal between-study deviate ("between:impacts:<rows>") shifts all rows of
# a group by extra_sd times the deviate, so that the variance of the group's
# pooled value is its random-effects variance (as for association rows).

# Key of a group of impact rows (by row number), for the between-study
# deviate of the draws.
impact_group_key <- function(rows) paste0("impacts:", paste(sort(rows), collapse = ","))

# Groups of two or more impact rows about the same quantity. Returns a list
# of groups: idx (positions in `specs`), rows (row numbers), label, measure,
# key.
impact_groups <- function(specs) {
  if (length(specs) < 2L) return(list())
  set <- function(x) paste(sort(x), collapse = ";")
  key <- vapply(specs, function(s) {
    paste(s$term, set(s$apos), set(s$aneg), if (isTRUE(s$adj_all)) "all" else set(s$adj),
          if (is.na(s$measure)) "" else s$measure, sep = "|")
  }, character(1))
  idx <- split(seq_along(specs), factor(key, levels = unique(key)))
  idx <- idx[lengths(idx) > 1L]
  lapply(unname(idx), function(i) {
    s <- specs[[i[1]]]
    rows <- vapply(specs[i], `[[`, numeric(1), "row")
    label <- s$term
    if (length(c(s$apos, s$aneg))) label <- paste0(label, " among ", paste(c(s$apos, if (length(s$aneg)) paste("no", s$aneg)), collapse = ";"))
    if (isTRUE(s$adj_all)) label <- paste0(label, ", adjusted for all") else
      if (length(s$adj)) label <- paste0(label, ", adjusted for ", paste(s$adj, collapse = ";"))
    list(idx = i, rows = rows, label = label, measure = s$measure, key = impact_group_key(rows))
  })
}

# The SDs of the impact rows for the fit, and the shift of their values.
# `z`: the rows' values on the scale of the fit; `se`: their SDs on that
# scale (0 = exact, NA = unknown). Without `frozen`: each group of rows about
# the same quantity is pooled (pool_values()); with random effects and
# tau^2 > 0 its rows' SDs become sqrt(se^2 + tau^2). The SDs returned carry
# the groups (attribute "pooling"), so that the draws can freeze them.
# With `frozen` (the SDs of the central estimate, with that attribute): the
# SDs are kept, and each group's rows are shifted by extra_sd times the
# draw's between-study deviate (`between`, by group key).
pool_impact_rows <- function(specs, z, se = NULL, pool = "random", frozen = NULL, between = NULL) {
  shift <- numeric(length(z))
  if (!is.null(frozen)) {
    for (g in attr(frozen, "pooling")) {
      eps <- between[[g$key]] %||% 0
      if (isTRUE(g$extra_sd > 0) && eps != 0) shift[g$idx] <- g$extra_sd * eps
    }
    return(list(se = frozen, shift = shift))
  }
  groups <- impact_groups(specs)
  out <- se
  for (j in seq_along(groups)) {
    i <- groups[[j]]$idx
    usable <- !anyNA(se[i])
    info <- pool_values(z[i], if (usable) se[i] else rep(NA_real_, length(i)), pool = pool)
    if (!usable) info$extra_sd <- 0
    groups[[j]]$info <- info
    groups[[j]]$pool <- pool
    groups[[j]]$extra_sd <- info$extra_sd
    if (usable && !info$exact && isTRUE(info$tau2 > 0)) out[i] <- sqrt(se[i]^2 + info$tau2)
  }
  attr(out, "pooling") <- groups
  list(se = out, shift = shift)
}

# Rows of $heterogeneity for the pooled groups of impact rows of a result.
impact_heterogeneity <- function(res) {
  groups <- attr(res$row_se, "pooling")
  if (!length(groups)) return(NULL)
  event <- inherits(res, "dc_event_result")
  sc <- res$scale %||% "additive"
  out <- do.call(rbind, lapply(groups, function(g) {
    info <- g$info
    est <- info$estimate
    if (event) {
      rd <- identical(g$measure, "RD")
      scale <- if (rd) "risk difference" else paste("log", g$measure)
      pooled <- if (rd) est else exp(est)
    } else if (identical(sc, "multiplicative")) {
      scale <- "log ratio"
      pooled <- 100 * (1 - exp(est))
    } else {
      scale <- "units"
      pooled <- est
    }
    data.frame(table = "impacts", item = g$label, rows = paste(g$rows, collapse = ", "), k = info$k,
               scale = scale, pooled = pooled, method = if (info$exact) "exact row" else g$pool,
               Q = info$Q, df = info$df,
               p = if (is.finite(info$Q)) stats::pchisq(info$Q, info$df, lower.tail = FALSE) else NA_real_,
               I2 = info$I2, tau2 = info$tau2, stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  out
}

# The raw value of each term: the value of its row when it has one, or the
# pooled value of its rows when they all describe the same quantity (one
# pooled group: the mean of their values on the scale of the fit, `z`, with
# the weights of the fit, 1/se^2 (random effects: tau^2 included), an exact
# row winning). When its rows describe different quantities (e.g. a crude
# and an adjusted row), the same from its crude rows (no `among`, no
# `adjusted_for`) if they are one row or one pooled group; else NA. The
# diagnosis (raw_reference()) uses the same values.
# `back(z, i)`: from the scale of the fit to the entered scale, for row i;
# `y`: the rows' entered values (used as they are for a term with one row).
term_raw <- function(terms, specs, z, se, back = function(z, i) z, y = z) {
  term_of_row <- vapply(specs, `[[`, character(1), "term")
  groups <- attr(se, "pooling")
  crude <- vapply(specs, function(s) {
    !isTRUE(s$adj_all) && !length(s$adj) && !length(c(s$apos, s$aneg))
  }, logical(1))
  pooled <- function(r) {
    if (length(r) == 1L) return(y[r])
    if (!any(vapply(groups, function(g) setequal(g$idx, r), logical(1)))) return(NA_real_)
    s <- se[r]
    if (anyNA(s)) return(NA_real_)
    if (any(s == 0)) return(back(z[r][which(s == 0)[1]], r[1]))
    w <- 1 / s^2
    back(sum(w * z[r]) / sum(w), r[1])
  }
  vapply(terms, function(t) {
    r <- which(term_of_row == t)
    if (!length(r)) return(NA_real_)
    v <- pooled(r)
    if (is.na(v) && length(r) > 1L) {
      rc <- r[crude[r]]
      if (length(rc) && length(rc) < length(r)) v <- pooled(rc)
    }
    v
  }, numeric(1), USE.NAMES = FALSE)
}
