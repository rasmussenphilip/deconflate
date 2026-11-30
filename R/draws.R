# Uncertainty: draws of the uncertain inputs -----------------------------------
#
# deconflate() propagates the uncertainty of the inputs
# that have a distribution (the model's `distributions`, and the overall or
# baseline risk of an event model) by drawing input sets, adjusting each, and summarising
# the results over the accepted draws.

# The distributions to draw from: the model's, the overall or baseline risk ("risk"),
# and a standard normal between-study deviate ("between:associations:<rows>",
# e.g. "between:associations:1,2") for each pooled group of association rows
# with a random-effects term, and ("between:impacts:<rows>") for each pooled
# group of impact rows with one (`impact_se`: the impact-row SDs of the
# central estimate, with their groups; see pool_impact_rows()).
draw_specs <- function(model, risk_dist = NULL, frozen = NULL, impact_se = NULL) {
  specs <- model$distributions %||% list()
  if (!is.null(risk_dist)) specs[[level_key(model)]] <- risk_dist
  for (g in names(frozen)) {
    if (isTRUE(frozen[[g]]$extra_sd > 0)) specs[[paste0("between:", between_key(frozen[[g]]$rows))]] <- dist_normal(0, 1)
  }
  for (g in attr(impact_se, "pooling")) {
    if (isTRUE(g$extra_sd > 0)) specs[[paste0("between:", g$key)]] <- dist_normal(0, 1)
  }
  specs
}

# Set inputs of a model to the given values (named by canonical key, see
# canonical_key()). Impossible values (a probability outside (0, 1), a
# non-positive ratio, ...) stop with class deconflate_infeasible.
set_inputs <- function(model, values) {
  for (k in names(values)) {
    x <- values[[k]]
    if (!is.finite(x)) dc_stop("infeasible", sprintf("Draw %s is not finite.", k))
    if (startsWith(k, "between:")) {
      model$between[[substring(k, 9L)]] <- x
      next
    }
    if (!grepl("^(prob|associations|impacts):", k)) k <- canonical_key(k, model)
    parts <- strsplit(k, ":", fixed = TRUE)[[1]]
    invalid <- function(what) {
      dc_stop("infeasible", sprintf("%s = %g is not a valid %s.", k, x, what))
    }
    switch(parts[1],
      prob = {
        r <- match(parts[2], model$conditions$condition)
        if (is.na(r)) dc_stop("input", sprintf("Unknown condition in '%s'.", k))
        prob <- if (model$conditions$measure[r] == "incidence_rate") 1 - exp(-x) else x
        if (x < 0 || prob <= 0 || prob >= 1) invalid("condition value (it gives a probability outside (0, 1))")
        model$conditions$value[r] <- x
        model$conditions$prob[r] <- prob
      },
      associations = {
        a <- model$associations
        r <- if (is.null(a)) NA_integer_ else match(as.integer(parts[2]), a$row)
        if (is.na(r)) dc_stop("input", sprintf("No association row for '%s'.", k))
        meas <- a$measure[r]
        ok <- switch(meas, OR = , RR = , OR_ratio = x > 0, prevalence = x > 0 && x < 1,
                     RD = , phi = x >= -1 && x <= 1, TRUE)
        if (!ok) invalid(meas)
        model$associations$value[r] <- x
      },
      impacts = {
        im <- model$impacts
        r <- if (is.null(im)) NA_integer_ else match(as.integer(parts[2]), im$row)
        if (is.na(r)) dc_stop("input", sprintf("No impact row for '%s'.", k))
        meas <- im$measure[r]
        if (!is.na(meas)) {
          if (meas == "RD" && (x <= -1 || x >= 1)) invalid("risk difference")
          if (meas != "RD" && x <= 0) invalid(meas)
        }
        model$impacts$value[r] <- x
      },
      dc_stop("input", sprintf("Unknown input key '%s'.", k))
    )
  }
  model
}

# Check the arguments that control the draws.
check_draw_args <- function(n_draws, seed = NULL, sampling = "random", lhs_replicates = 10L) {
  whole <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x == round(x)
  if (!whole(n_draws) || n_draws < 0) dc_stop("input", "`n_draws` must be a single whole number, 0 or more.")
  if (n_draws == 1) dc_stop("input", "`n_draws` must be 0 (point estimates only) or at least 2.")
  if (!is.null(seed) && (!whole(seed) || abs(seed) > .Machine$integer.max)) {
    dc_stop("input", "`seed` must be a single whole number (as for set.seed()).")
  }
  if (!whole(lhs_replicates) || lhs_replicates < 2) dc_stop("input", "`lhs_replicates` must be a whole number, at least 2.")
  if (identical(sampling, "lhs") && n_draws > 0 && n_draws < 4) {
    dc_stop("input", "Latin hypercube sampling needs at least 4 draws (2 blocks of 2).")
  }
  invisible(TRUE)
}

# Uniforms for the draws: simple random, or Latin hypercube in replicate
# blocks (the Monte Carlo error is then estimated from the block means).
draw_uniforms <- function(n_draws, keys, sampling, lhs_replicates) {
  k <- length(keys)
  if (sampling == "random") {
    U <- matrix(stats::runif(n_draws * k), n_draws, k, dimnames = list(NULL, keys))
    return(list(U = U, block = NULL))
  }
  R <- min(as.integer(lhs_replicates), n_draws %/% 2L)
  if (R < 2L) dc_stop("input", "Latin hypercube sampling needs at least 4 draws (2 blocks of 2).")
  block <- sort(rep(seq_len(R), length.out = n_draws))
  U <- matrix(NA_real_, n_draws, k, dimnames = list(NULL, keys))
  for (b in seq_len(R)) {
    idx <- which(block == b)
    nb <- length(idx)
    for (kk in keys) U[idx, kk] <- (sample.int(nb) - stats::runif(nb)) / nb
  }
  list(U = U, block = block)
}

# Run the draws. `evaluate(model, risk)` adjusts one drawn model and returns a
# named numeric vector of quantities (the same names for every draw). Draws
# that fail are rejected and counted by type. `evaluate_inputs(x)`, when
# given, is used instead: it takes the drawn inputs (named by key) and does
# everything itself (several impact tables); the rejections then also name
# the outcome that failed (the condition's `outcome`; NA for the
# population).
# With `accept` (a function of a draw's quantities returning a logical per
# constrained quantity, named; see constraint_holds()), only draws in which
# all hold are kept; draws continue in batches of `n_draws` until `n_draws`
# are kept or `max_draws` have been tried. Every draw of a batch is used
# (so more than `n_draws` can be kept), except with targeted draws
# (`make_uniforms`, no blocks), which stop at the draw that brings the
# number kept to `n_draws`; the draws are used in order, so the result is
# the same whatever the number of cores. `$constraint` then gives the numbers
# tried and kept, the acceptance rate and, for each constrained quantity,
# the share of the evaluated draws in which it did not hold. Without
# `accept`, the draws are exactly those of one batch. `make_uniforms(n)`,
# when given, replaces draw_uniforms() (targeted draws under a constraint,
# see targeted_uniforms()).
run_draws <- function(model, specs, n_draws, seed, sampling, lhs_replicates, evaluate, evaluate_inputs = NULL,
                      accept = NULL, max_draws = NULL, make_uniforms = NULL, cl = NULL) {
  keys <- names(specs)
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)
  set.seed(seed)
  max_draws <- if (is.null(accept)) n_draws else max(n_draws, as.integer(max_draws %||% (20L * n_draws)))
  vals <- list()
  params <- list()
  unis <- list()
  blocks <- list()
  ids <- list()
  rej_draw <- integer(0)
  rej_type <- character(0)
  rej_reason <- character(0)
  rej_outcome <- character(0)
  tried <- 0L
  kept <- 0L
  evaluated <- 0L
  viol <- NULL
  block_offset <- 0L
  n_blocks <- NULL
  # Progress (interactive sessions; see progress()): a line every few
  # minutes, so short runs stay quiet.
  t_start <- Sys.time()
  t_last <- t_start
  report <- function(d, kept_now) {
    if (as.numeric(difftime(Sys.time(), t_last, units = "secs")) < progress_every) return(invisible(NULL))
    t_last <<- Sys.time()
    run <- tried + d
    progress(if (is.null(accept)) {
      sprintf("Draws: %d of %d run (%s).", run, n_draws, elapsed(t_start))
    } else {
      ev <- evaluated
      sprintf("Draws: %d run, %d of the %d asked for kept (%s pass the constraint); %s.", run, kept_now, n_draws,
              if (ev > 0L) sprintf("%.1f%%", 100 * kept_now / ev) else "none yet", elapsed(t_start))
    })
  }
  # One draw: its quantities, or the condition it failed with. With a
  # cluster (`cl`, see start_cluster()), the draws of a batch run on its
  # workers; the inputs are drawn here first, so the results are the same.
  one <- draw_runner(model, keys, evaluate, evaluate_inputs)
  cluster_set(cl, one)
  chunk <- if (is.null(cl)) 1L else parallel_chunk * length(cl)
  repeat {
    uu <- if (is.null(make_uniforms)) draw_uniforms(n_draws, keys, sampling, lhs_replicates) else make_uniforms(n_draws)
    U <- uu$U
    keep_b <- logical(n_draws)
    vals_b <- vector("list", n_draws)
    P <- matrix(NA_real_, n_draws, length(keys), dimnames = list(NULL, keys))
    for (d in seq_len(n_draws)) P[d, ] <- vapply(keys, function(k) specs[[k]]$q(U[d, k]), numeric(1))
    outs <- vector("list", n_draws)
    done <- 0L
    # Targeted draws (no blocks) stop as soon as enough are kept.
    stop_early <- !is.null(accept) && !is.null(make_uniforms) && is.null(uu$block)
    used <- n_draws
    for (d in seq_len(n_draws)) {
      if (d > done) {
        ds <- d:min(n_draws, d + chunk - 1L)
        outs[ds] <- cluster_map(cl, lapply(ds, function(i) P[i, ]), one)
        done <- max(ds)
      }
      res <- outs[[d]]
      outs[d] <- list(NULL)
      if (inherits(res, "condition")) {
        rej_draw <- c(rej_draw, tried + d)
        rej_type <- c(rej_type, failure_kind(res))
        rej_reason <- c(rej_reason, conditionMessage(res))
        rej_outcome <- c(rej_outcome, res$outcome %||% NA_character_)
        report(d, kept + sum(keep_b))
        next
      }
      if (!is.null(accept)) {
        ok <- accept(res)
        evaluated <- evaluated + 1L
        if (is.null(viol)) viol <- stats::setNames(numeric(length(ok)), names(ok))
        viol <- viol + !ok
        if (!all(ok)) {
          report(d, kept + sum(keep_b))
          next
        }
      }
      keep_b[d] <- TRUE
      vals_b[[d]] <- res
      report(d, kept + sum(keep_b))
      if (stop_early && kept + sum(keep_b) >= n_draws) {
        used <- d
        break
      }
    }
    if (used < n_draws) {
      # The proposals after the last one used do not count.
      trim <- attr(make_uniforms, "trim")
      if (!is.null(trim)) trim(n_draws - used)
      keep_b[(used + 1L):n_draws] <- FALSE
    }
    if (any(keep_b)) {
      vals <- c(vals, list(do.call(rbind, vals_b[keep_b])))
      params <- c(params, list(P[keep_b, , drop = FALSE]))
      unis <- c(unis, list(U[keep_b, , drop = FALSE]))
      ids <- c(ids, list(tried + which(keep_b)))
      if (!is.null(uu$block)) blocks <- c(blocks, list(uu$block[keep_b] + block_offset))
    }
    if (!is.null(uu$block)) {
      n_blocks <- (n_blocks %||% 0L) + length(unique(uu$block))
      block_offset <- block_offset + max(uu$block)
    }
    tried <- tried + used
    kept <- kept + sum(keep_b)
    if (is.null(accept) || kept >= n_draws || tried + n_draws > max_draws) break
  }
  values <- if (length(vals)) do.call(rbind, vals) else NULL
  rej <- data.frame(draw = rej_draw, type = rej_type, reason = rej_reason, stringsAsFactors = FALSE)
  if (!is.null(evaluate_inputs)) rej$outcome <- rej_outcome
  empty <- matrix(NA_real_, 0L, length(keys), dimnames = list(NULL, keys))
  out <- list(values = values, params = if (length(params)) do.call(rbind, params) else empty,
              uniforms = if (length(unis)) do.call(rbind, unis) else empty,
              draw = if (length(ids)) unlist(ids) else integer(0),
              block = if (length(blocks)) unlist(blocks) else NULL,
              n_blocks = n_blocks,
              n_draws = tried, n_rejected = length(rej_draw), rejections = rej, seed = seed,
              sampling = sampling, specs = specs)
  if (!is.null(accept)) {
    out$constraint <- list(n_tried = tried, n_evaluated = evaluated, n_kept = kept,
                           acceptance = if (evaluated > 0L) kept / evaluated else NA_real_,
                           violations = if (evaluated > 0L && !is.null(viol)) viol / evaluated else viol,
                           max_draws = max_draws)
  }
  # Targeted draws from a mixture of regions: importance weights of the kept
  # draws (see targeted_uniforms()); NULL (equal weights) otherwise.
  wfun <- if (!is.null(make_uniforms)) attr(make_uniforms, "weights")
  if (!is.null(wfun) && !is.null(values) && nrow(values)) {
    out$weights <- wfun(out$uniforms)
    info <- attr(make_uniforms, "info")(out$uniforms, out$weights)
    if (!is.null(out$constraint)) out$constraint$targeted <- info
  }
  out
}

# The function that runs one draw from its inputs `x` (named by key):
# its quantities, or the condition it failed with. A function of its own, so
# that only what it needs travels to parallel workers.
draw_runner <- function(model, keys, evaluate, evaluate_inputs) {
  force(model)
  force(keys)
  force(evaluate)
  force(evaluate_inputs)
  function(x) {
    tryCatch(
      withCallingHandlers({
        q <- if (!is.null(evaluate_inputs)) evaluate_inputs(x) else {
          m <- set_inputs(model, x[!(keys %in% level_keys)])
          lk <- keys[keys %in% level_keys]
          risk <- if (length(lk)) x[[lk[1]]] else NULL
          if (!is.null(risk) && !level_ok(model, risk)) {
            dc_stop("infeasible", sprintf("%s = %g is not a valid %s.", level_key(model), risk,
                                          if (has_level(model)) "mean (within the bounds)" else "risk (between 0 and 1)"))
          }
          evaluate(m, risk)
        }
        if (!all(is.finite(q))) dc_stop("nonfinite", "Non-finite results.")
        q
      }, deconflate_nonconvergence = function(w) {
        if (inherits(w, "warning")) invokeRestart("muffleWarning")
      }),
      deconflate_error = function(e) e)
  }
}

# The weights of a set of draws (normalised; equal unless the draws carry
# importance weights, see targeted_uniforms()).
draw_weights <- function(dr, n = NULL) {
  n <- n %||% (if (is.null(dr$values)) 0L else nrow(dr$values))
  w <- dr$weights
  if (is.null(w) || length(w) != n) return(rep(1 / max(n, 1L), n))
  w / sum(w)
}

# Summary of each quantity over the accepted draws: mean, SD, Monte Carlo
# standard error, interval and stability (see draw_stats()).
summarise_draws <- function(dr, level = 0.95) {
  probs <- c((1 - level) / 2, 0.25, 0.5, 0.75, 1 - (1 - level) / 2)
  if (is.null(dr$values) || nrow(dr$values) < 2L) return(NULL)
  qn <- colnames(dr$values)
  wt <- draw_weights(dr)
  rows <- lapply(qn, function(q) {
    g <- data.frame(x = dr$values[, q], block = if (is.null(dr$block)) NA_integer_ else dr$block, w = wt)
    # The raw total can be missing in some draws (a failed fit with the
    # conditions unrelated); it is summarised over the others.
    g <- g[is.finite(g$x), , drop = FALSE]
    if (nrow(g) < 2L) {
      return(data.frame(quantity = q, mean = NA_real_, sd = NA_real_, mcse = NA_real_, lower = NA_real_,
                        q25 = NA_real_, median = NA_real_, q75 = NA_real_, upper = NA_real_,
                        stability = NA_character_, stringsAsFactors = FALSE))
    }
    st <- draw_stats(g$x, g$block, probs, n_blocks = dr$n_blocks, w = g$w)
    data.frame(quantity = q, mean = st$mean, sd = st$sd, mcse = st$mcse,
               lower = st$q[1], q25 = st$q[2], median = st$q[3], q75 = st$q[4], upper = st$q[5],
               stability = st$stability, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# Summary and stability of one quantity over the accepted draws (equal
# weights; `block`: the Latin hypercube replicate of each draw, or NA).
draw_stats <- function(x, block, probs, n_blocks = NULL, w = NULL) {
  n <- length(x)
  # Equal weights, or importance weights (targeted draws; normalised here).
  w <- if (is.null(w) || length(w) != n) rep(1 / n, n) else w / sum(w)
  mu <- sum(w * x)
  s <- sqrt(sum(w * (x - mu)^2))
  q <- weighted_quantile(x, w, probs)
  if (all(!is.na(block))) {
    # The pooled mean is a ratio estimator, mu = sum_b S_b / sum_b W_b, over
    # the R replicate blocks (S_b: weighted sum, W_b: weight of block b).
    # Its standard error is sqrt(sum_b (S_b - mu W_b)^2 / (R (R - 1))) / mean(W_b).
    # Blocks whose draws were all rejected are replicates with S_b = W_b = 0:
    # they count in R. With equal block weights this is
    # sd(block means) / sqrt(R). Fewer than two blocks with positive weight
    # give no precision information.
    ix_b <- split(seq_along(x), block)
    Wb <- vapply(ix_b, function(ix) sum(w[ix]), numeric(1))
    Sb <- vapply(ix_b, function(ix) sum(w[ix] * x[ix]), numeric(1))
    R <- max(n_blocks %||% 0L, length(ix_b))
    mcse <- if (sum(Wb > 0) >= 2L && R >= 2L) {
      sqrt(sum((Sb - mu * Wb)^2) / (R * (R - 1))) / (sum(Wb) / R)
    } else NA_real_
  } else {
    mcse <- sqrt(sum(w^2 * (x - mu)^2))
  }
  rel <- if (isTRUE(abs(mu) > 1e-12)) mcse / abs(mu) else NA_real_
  cdev <- w * (x - mu)^2
  k <- max(1L, ceiling(0.01 * n))
  tail_share <- if (isTRUE(sum(cdev) > 0)) sum(sort(cdev, decreasing = TRUE)[seq_len(k)]) / sum(cdev) else 0
  stability <- if (n >= 50 && tail_share > 0.6) {
    "heavy_tail"
  } else if (is.na(mcse) || (is.na(rel) && mcse > 0)) {
    "insufficient_info"
  } else if (!is.na(rel) && rel > 0.05) {
    "imprecise"
  } else {
    "ok"
  }
  list(mean = mu, sd = s, mcse = mcse, q = q, stability = stability)
}

# Rows of a result's draw summary for one kind of quantity ("adjusted",
# "contribution", "total", ...), in the order of the result's tables.
draw_rows <- function(x, kind) {
  s <- x$draws$summary
  if (kind == "adjusted") {
    s[match(paste0(kind, ":", x$adjusted$condition), s$quantity), , drop = FALSE]
  } else if (kind == "contribution") {
    s[match(paste0(kind, ":", x$contributions$condition), s$quantity), , drop = FALSE]
  } else {
    s[match(kind, s$quantity), , drop = FALSE]
  }
}

# Quantities of one adjusted result, for the draws.
result_quantities <- function(r) {
  terms <- r$adjusted$condition
  if (inherits(r, "dc_event_result")) {
    ar <- r$attributable
    q <- c(stats::setNames(r$adjusted$adjusted, paste0("adjusted:", terms)),
           stats::setNames(ar$summary$attributable, "total"),
           stats::setNames(ar$summary$attributable_fraction, "fraction"))
    ct <- r$contributions
    if (!is.null(ct)) q <- c(q, stats::setNames(ct$contribution, paste0("contribution:", ct$condition)))
    # Always present when computed (NA in a draw where it fails), so that
    # every draw has the same quantities.
    if (!is.null(ar$summary$raw_attributable)) {
      q <- c(q, stats::setNames(ar$summary$raw_attributable, "raw_total"))
    }
    return(q)
  }
  q <- c(stats::setNames(r$adjusted$adjusted, paste0("adjusted:", terms)),
         stats::setNames(r$contributions$contribution, paste0("contribution:", r$contributions$condition)),
         stats::setNames(r$totals$adjusted_total, "total"))
  if (!is.null(r$totals$raw_total)) q <- c(q, stats::setNames(r$totals$raw_total, "raw_total"))
  q
}

# Draws for a deconflate() result: every draw is adjusted the same way as the
# central result, starting from its joint distribution and solution, with
# the pooling weights and impact-row SDs of the central estimate.
deconflate_draws <- function(model, specs, plan, central, risk, n_draws, seed, sampling,
                             lhs_replicates, dots, accept = NULL, max_draws = NULL, make_uniforms = NULL,
                             cl = NULL) {
  joint_start <- if (!is.null(central$joint) && identical(central$joint$backend, "exact")) central$joint
  beta_start <- start_of(central)
  frozen <- list(associations = central$pooling$frozen, impacts = central$row_se)
  evaluate <- function(m, r) {
    res <- run_point(m, plan, risk = r %||% risk, joint = NULL, warn = FALSE, dots = dots,
                     joint_start = joint_start, start = beta_start, frozen = frozen)
    result_quantities(res)
  }
  dr <- run_draws(model, specs, n_draws, seed, sampling, lhs_replicates, evaluate, accept = accept,
                  max_draws = max_draws, make_uniforms = make_uniforms, cl = cl)
  dr$summary <- summarise_draws(dr)
  dr
}

# Summaries of the draws added to a result's tables, next to the central
# value: the 95% interval (lower, upper), then the mean, the median and the
# quartiles (q25, q75; the interquartile range).
draw_columns <- c("lower", "upper", "mean", "median", "q25", "q75")

# Add the draw summaries to a result's tables: columns `lower`, `upper`,
# `mean`, `median`, `q25`, `q75` of `adjusted` and `contributions`;
# `adjusted_total_<stat>` of `totals` (additive) or `attributable_<stat>` of
# `attributable$summary` (event impacts).
attach_intervals <- function(res) {
  if (is.null(res$draws$summary)) return(res)
  a <- draw_rows(res, "adjusted")
  for (s in draw_columns) res$adjusted[[s]] <- a[[s]]
  t <- draw_rows(res, "total")
  if (!is.null(res$contributions)) {
    cc <- draw_rows(res, "contribution")
    for (s in draw_columns) res$contributions[[s]] <- cc[[s]]
  }
  if (inherits(res, "dc_event_result")) {
    if (!is.null(res$attributable)) {
      for (s in draw_columns) res$attributable$summary[[paste0("attributable_", s)]] <- t[[s]]
    }
  } else {
    for (s in draw_columns) res$totals[[paste0("adjusted_total_", s)]] <- t[[s]]
  }
  res
}

# Notes about the draws (rejections, stability) and the result's own notes.
draw_notes <- function(dr, event = FALSE) {
  if (is.null(dr)) return(character(0))
  out <- character(0)
  if (dr$n_rejected == dr$n_draws) {
    return(sprintf("All %d draws were rejected (see $draws$rejections), so there are no intervals.", dr$n_draws))
  }
  n_ok <- if (is.null(dr$values)) 0L else nrow(dr$values)
  if (n_ok < 2L) {
    if (!is.null(dr$constraint)) {
      return(sprintf("%s of %d draws satisfied the constraint, too few for intervals (see dc_nearest_inputs()).",
                     if (n_ok == 0L) "None" else "Only 1", dr$n_draws))
    }
    return(sprintf("Only 1 of %d draws was accepted (see $draws$rejections), too few for intervals.", dr$n_draws))
  }
  share <- dr$n_rejected / dr$n_draws
  if (share > 0.1) {
    tab <- table(dr$rejections$type)
    out <- c(out, sprintf("%.0f%% of the draws were rejected (%s): the input distributions often combine values that cannot hold together. The intervals describe the accepted draws only; see $draws$rejections.",
                          100 * share, paste(sprintf("%s %d", names(tab), as.integer(tab)), collapse = ", ")))
  }
  s <- dr$summary
  bad <- s$quantity[!is.na(s$stability) & s$stability != "ok"]
  if (length(bad)) {
    out <- c(out, sprintf("Too few draws for precise intervals of %s: increase n_draws, or use sampling = \"lhs\" (see $draws$summary).",
                          imprecise_text(bad, event)))
  }
  out
}

# The quantities of the draw summary ("adjusted:LAM", "contribution:MET",
# "total", ...) in plain words: "the adjusted impacts of LAM and LAM;MAS
# and the contributions of MET and SCK".
imprecise_text <- function(q, event = FALSE) {
  and_list <- function(x) if (length(x) < 2L) x else paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])
  kind <- sub(":.*$", "", q)
  what <- sub("^[^:]*:", "", q)
  parts <- character(0)
  adj <- what[kind == "adjusted"]
  if (length(adj)) {
    parts <- c(parts, sprintf("the adjusted %s of %s",
                              if (event) if (length(adj) == 1L) "hazard ratio" else "hazard ratios"
                              else if (length(adj) == 1L) "impact" else "impacts", and_list(adj)))
  }
  con <- what[kind == "contribution"]
  if (length(con)) {
    parts <- c(parts, sprintf("the contribution%s of %s", if (length(con) == 1L) "" else "s", and_list(con)))
  }
  single <- c(total = if (event) "the attributable risk" else "the adjusted total",
              raw_total = if (event) "the raw attributable risk" else "the raw total",
              fraction = "the attributable fraction")
  parts <- c(parts, unname(single[intersect(names(single), kind)]))
  other <- setdiff(kind, c("adjusted", "contribution", names(single)))
  if (length(other)) parts <- c(parts, q[kind %in% other])
  and_list(parts)
}

# The draws line of print() and summary().
uncertainty_line <- function(dr) {
  if (is.null(dr)) return(character(0))
  smp <- if (identical(dr$sampling, "lhs")) "Latin hypercube" else "random"
  if (!is.null(dr$constraint)) {
    return(sprintf("95%% intervals from the %d draws that satisfied the constraint (of %d tried; %d failed; %s sampling; seed %d).",
                   if (is.null(dr$values)) 0L else nrow(dr$values), dr$n_draws, dr$n_rejected, smp, dr$seed))
  }
  sprintf("95%% intervals from %d draws (%d rejected; %s sampling; seed %d).",
          dr$n_draws, dr$n_rejected, smp, dr$seed)
}

# Notes as a bulleted list, wrapped to the console width.
print_notes <- function(notes, title = "Notes:") {
  if (!length(notes)) return(invisible(NULL))
  cat("\n", title, "\n", sep = "")
  for (nt in notes) {
    lines <- strwrap(nt, width = max(40L, getOption("width", 80L) - 4L))
    cat("* ", paste(lines, collapse = "\n  "), "\n", sep = "")
  }
  invisible(NULL)
}

# How often each condition ranks 1st, 2nd, ... by its contribution (for event
# impacts, its share of the attributable risk) over the accepted draws, and
# its mean rank. NULL without draws.
draw_ranks <- function(res) {
  v <- res$draws$values
  if (is.null(v) || nrow(v) < 2L) return(NULL)
  ids <- res$contributions$condition
  cols <- paste0("contribution:", ids)
  if (is.null(ids) || !all(cols %in% colnames(v))) return(NULL)
  rank_table(v[, cols, drop = FALSE], ids, w = draw_weights(res$draws))
}

# How often each column of C (one row per draw) ranks 1st, 2nd, ... (largest
# first) over the draws where all are finite, and its mean rank (`w`: the
# draws' weights, equal by default).
rank_table <- function(C, ids, w = NULL) {
  w <- if (is.null(w) || length(w) != nrow(C)) rep(1, nrow(C)) else w
  ok <- apply(C, 1, function(x) all(is.finite(x)))
  C <- C[ok, , drop = FALSE]
  w <- w[ok]
  if (nrow(C) < 2L) return(NULL)
  w <- w / sum(w)
  R <- t(apply(C, 1, function(x) rank(-x, ties.method = "first")))
  if (length(ids) == 1L) R <- matrix(R, ncol = 1L)
  k <- length(ids)
  P <- vapply(seq_len(k), function(r) colSums(w * (R == r)), numeric(k))
  P <- matrix(P, nrow = k, dimnames = list(NULL, paste0("rank_", seq_len(k))))
  out <- data.frame(condition = ids, mean_rank = unname(colSums(w * R)), P, stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}
