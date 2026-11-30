# Several impact tables on one population (v0.7 item 1; design note
# section 22). A model with several impact tables keeps one ordinary model
# per outcome, all on the same population; deconflate() fits the joint
# distribution once (centrally and in every draw) and adjusts every outcome
# on it, so that the outcomes' results come from the same draws.

# Models ----------------------------------------------------------------------

# A model with several impact tables: one dc_model per outcome, all with the
# same population.
new_outcomes_model <- function(models) {
  structure(list(models = models, conditions = models[[1]]$conditions, associations = models[[1]]$associations),
            class = "dc_outcomes_model")
}

# Is `impacts` a list of impact tables (rather than one table)?
is_impact_list <- function(impacts) {
  is.list(impacts) && !is.data.frame(impacts) && !inherits(impacts, "dc_impacts")
}

# Names of the outcomes: given, unique, without ":" and not condition ids.
check_outcome_names <- function(nm, n, ids = NULL) {
  example <- "e.g. impacts = list(milk = \"yield.csv\", culling = \"culling.csv\")"
  if (!n) dc_stop("input", sprintf("`impacts` is an empty list: give one impact table, or a named list of tables (%s).", example))
  if (is.null(nm) || anyNA(nm) || any(!nzchar(trimws(nm)))) {
    dc_stop("input", sprintf("A list of impact tables must be named, one name per outcome (%s).", example))
  }
  if (anyDuplicated(nm)) {
    dc_stop("input", sprintf("The outcomes of the impact tables must have different names (repeated: %s).",
                             join_and(unique(nm[duplicated(nm)]))))
  }
  if (any(grepl(":", nm, fixed = TRUE))) {
    dc_stop("input", sprintf("Outcome names cannot contain ':' (check: %s).", join_and(nm[grepl(":", nm, fixed = TRUE)])))
  }
  if (!is.null(ids) && any(nm %in% ids)) {
    dc_stop("input", sprintf("An outcome cannot have the name of a condition (check: %s).", join_and(nm[nm %in% ids])))
  }
  nm
}

# Distributions given for a model with several impact tables: those of the
# population apply to every outcome; impact rows are keyed by outcome
# ("impacts:<outcome>:<row>", or "impact:<outcome>:<condition>").
split_outcome_distributions <- function(distributions, outcomes) {
  if (is.null(distributions)) return(NULL)
  if (!is.list(distributions) || (length(distributions) && is.null(names(distributions)))) {
    dc_stop("input", "`distributions` must be a named list of dist_*() objects.")
  }
  k <- names(distributions)
  imp <- grepl("^impacts?:", k)
  out <- stats::setNames(rep(list(distributions[!imp]), length(outcomes)), outcomes)
  for (i in which(imp)) {
    prefix <- sub(":.*$", "", k[i])
    rest <- substring(k[i], nchar(prefix) + 2L)
    o <- sub(":.*$", "", rest)
    if (!grepl(":", rest, fixed = TRUE) || !o %in% outcomes) {
      dc_stop("input", sprintf("With several impact tables, impact inputs are keyed by outcome, e.g. \"impacts:%s:1\" (row 1 of that table); '%s' names no outcome of the model (%s).",
                               outcomes[1], k[i], join_and(outcomes)))
    }
    out[[o]][[paste0(prefix, ":", substring(rest, nchar(o) + 2L))]] <- distributions[[i]]
  }
  lapply(out, function(d) if (length(d)) d else NULL)
}

# dc_model() with a list of impact tables.
outcomes_model <- function(population, impacts, distributions = NULL) {
  nm <- check_outcome_names(names(impacts), length(impacts), population$conditions$condition)
  dists <- split_outcome_distributions(distributions, nm)
  models <- lapply(nm, function(o) {
    imp <- impacts[[o]]
    if (!inherits(imp, "dc_impacts")) {
      dc_stop("input", sprintf("Impact table '%s' must be created with dc_impacts().", o))
    }
    if (is.null(attr(imp, "outcome"))) attr(imp, "outcome") <- o
    dc_model(population, imp, distributions = dists[[o]])
  })
  names(models) <- nm
  new_outcomes_model(models)
}

# The outcome or units of each impact table: NULL, one value for all, or a
# named vector or list (by outcome).
outcome_meta <- function(x, nm, arg) {
  out <- stats::setNames(vector("list", length(nm)), nm)
  if (is.null(x)) return(out)
  if (length(x) == 1L && is.null(names(x))) {
    v <- meta_text(x, arg)
    for (o in nm) out[o] <- list(v)
    return(out)
  }
  if (is.null(names(x)) || any(!names(x) %in% nm)) {
    dc_stop("input", sprintf("With several impact tables, `%s` is one value for all tables or a named vector by outcome (outcomes: %s).",
                             arg, join_and(nm)))
  }
  for (o in names(x)) out[o] <- list(meta_text(x[[o]], arg))
  out
}

# Checks and models of every impact table (dc_read_inputs() and
# dc_check_inputs() with a list of impact tables).
outcome_input_checks <- function(conditions, associations, impacts, outcome = NULL, units = NULL) {
  nm <- check_outcome_names(names(impacts), length(impacts))
  labels <- outcome_meta(outcome, nm, "outcome")
  un <- outcome_meta(units, nm, "units")
  chks <- lapply(nm, function(o) {
    run_input_checks(conditions, associations, impacts[[o]], labels[[o]] %||% o, un[[o]])
  })
  names(chks) <- nm
  pr <- lapply(nm, function(o) {
    p <- chks[[o]]$problems
    if (nrow(p)) {
      own <- p$table %in% c("impacts", "model")
      p$table[own] <- sprintf("%s (%s)", p$table[own], o)
    }
    p
  })
  pr <- unique(do.call(rbind, pr))
  rownames(pr) <- NULL
  class(pr) <- class(chks[[1]]$problems)
  models <- lapply(chks, `[[`, "model")
  ok <- !any(vapply(models, is.null, logical(1)))
  if (ok) check_outcome_names(nm, length(nm), models[[1]]$conditions$condition)
  list(model = if (ok) new_outcomes_model(models), problems = pr)
}

#' @export
print.dc_outcomes_model <- function(x, ...) {
  cat(sprintf("<dc_outcomes_model> %d impact table%s on one population\n", length(x$models),
              if (length(x$models) == 1L) "" else "s"))
  cat(sprintf("  Conditions: %s\n", paste(x$conditions$condition, collapse = ", ")))
  a <- x$associations
  cat(sprintf("  Association rows: %d\n", if (is.null(a)) 0L else nrow(a)))
  for (o in names(x$models)) {
    im <- x$models[[o]]$impacts
    meta <- impact_meta(im)
    nd <- sum(startsWith(names(x$models[[o]]$distributions) %||% character(0), "impacts:"))
    what <- if (impact_kind(im) == "event") "event impacts" else if (impact_scale(im) == "additive") "additive impacts" else
      sprintf("impacts on the %s", scale_text(im))
    cat(sprintf("  %s: %s, %d row%s%s%s\n", o, what, nrow(im), if (nrow(im) == 1L) "" else "s",
                if (!is.null(meta$units)) sprintf(" [%s]", meta$units) else "",
                if (nd) sprintf("; %d with a distribution", nd) else ""))
  }
  invisible(x)
}

# Adjustment ------------------------------------------------------------------

#' @rdname deconflate
#' @export
deconflate.dc_outcomes_model <- function(model, overall_risk = NULL, n_draws = 1000, seed = NULL,
                                         sampling = c("random", "lhs"), lhs_replicates = 10L,
                                         pool = c("random", "fixed"), joint = NULL, warn = TRUE,
                                         diagnose = FALSE, baseline_risk = NULL, groups = NULL,
                                         overall_mean = NULL, baseline_mean = NULL, unknown_interactions = "zero",
                                         unknown_associations = "fitted", unknown_triples = FALSE,
                                         constraint = NULL, max_draws = NULL, cores = NULL, ...) {
  dots <- drop_event_model(list(...))
  retired_args(dots)
  cores <- check_cores(cores)
  cluster <- NULL
  use_cluster <- function() {
    if (cores <= 1L) return(NULL)
    if (is.null(cluster)) {
      cluster <<- start_cluster(cores)
      if (is.null(cluster)) cores <<- 1L
    }
    cluster
  }
  on.exit(stop_cluster(cluster), add = TRUE)
  constraint <- check_constraint(constraint)
  check_max_draws(max_draws, n_draws)
  sampling <- arg_choice(sampling)
  pool <- arg_choice(pool)
  check_draw_args(n_draws, seed, sampling, lhs_replicates)
  n_draws <- as.integer(n_draws)
  models <- model$models
  nm <- names(models)
  groups <- check_groups(groups, model$conditions$condition)
  events <- vapply(models, function(m) impact_kind(m$impacts) == "event", logical(1))
  risks <- outcome_risks(overall_risk, baseline_risk, events)
  # Outcomes on the logit scale: their overall or baseline mean takes the
  # place of the risk.
  logits <- vapply(models, has_level, logical(1))
  levels <- outcome_risks(overall_mean, baseline_mean, logits, what = "mean", models = models)
  for (o in nm[logits]) risks[[o]] <- levels[[o]]
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)
  # Unknown associations are pooled once, for the shared population; unknown
  # interactions by outcome (in each outcome's deconflate()).
  check_pooling_args(unknown_interactions, unknown_associations, unknown_triples)
  pool_notes <- character(0)
  pool_assoc <- NULL
  if (!identical(unknown_associations, "fitted")) {
    if (!is.null(joint)) {
      dc_stop("unsupported", "A fixed `joint` cannot be used with `unknown_associations`: pooling adds association rows.")
    }
    pa <- pool_associations(models[[1]], unknown_associations, pool)
    for (o in nm) {
      models[[o]]$associations <- pa$model$associations
      for (k in pa$info$keys) {
        if (is.null(models[[o]]$distributions)) models[[o]]$distributions <- list()
        models[[o]]$distributions[[k]] <- pa$model$distributions[[k]]
      }
    }
    pool_notes <- pa$note
    pool_assoc <- pa$info
  }

  # Central: one joint distribution for every outcome.
  results <- list()
  jt <- joint
  for (o in nm) {
    r <- risks[[o]]
    lg <- logits[[o]]
    args <- c(list(models[[o]],
                   overall_risk = if (!lg && identical(r$kind, "overall")) r$given,
                   baseline_risk = if (!lg && identical(r$kind, "baseline")) r$given,
                   overall_mean = if (lg && identical(r$kind, "overall")) r$given,
                   baseline_mean = if (lg && identical(r$kind, "baseline")) r$given,
                   n_draws = 0L, seed = seed, pool = pool, joint = jt, warn = warn, diagnose = diagnose,
                   unknown_interactions = unknown_interactions, unknown_triples = unknown_triples),
              dots)
    # Errors and warnings name the outcome they are about.
    res <- tryCatch(withCallingHandlers(do.call(deconflate.dc_model, args), deconflate_warning = function(w) {
      w$message <- sprintf("Outcome '%s': %s", o, conditionMessage(w))
      w$outcome <- o
      warning(w)
      invokeRestart("muffleWarning")
    }), deconflate_error = function(e) {
      e$message <- sprintf("Outcome '%s': %s", o, conditionMessage(e))
      e$outcome <- o
      stop(e)
    })
    res$settings$groups <- groups
    res$notes <- res$notes[!grepl("but n_draws = 0", res$notes, fixed = TRUE)]
    if (is.null(jt) && !is.null(res$joint)) jt <- res$joint
    # The model with any pooled interaction rows (for the draws).
    models[[o]] <- res$model
    if (!is.null(pool_assoc)) {
      res$settings$pooling$associations <- pool_assoc
      res$notes <- c(res$notes, pool_notes)
    }
    results[[o]] <- res
  }

  dr <- NULL
  notes <- character(0)
  ks <- outcome_specs(models, results, risks)
  # The constraint: every outcome together (they share the population's
  # inputs); the central results at the nearest inputs that satisfy it, and
  # only the draws in which it holds for every outcome.
  accept <- NULL
  con <- NULL
  if (!is.null(constraint)) {
    tg <- constraint_targets(constraint, models, prefix = TRUE, raws = lapply(results, raw_directions))
    con <- constrain_outcomes(models, results, risks, ks, dots, tg, start = constraint$start, cl = use_cluster())
    results <- con$results
    accept <- function(q) stats::setNames(constraint_holds(q, tg), sprintf("%s (%s)", tg$condition, tg$outcome))
  }
  if (n_draws > 0L) {
    if (!length(ks$specs)) {
      notes <- "No input has a distribution, so no draws were run: the results are point estimates."
    } else {
      evaluate <- outcomes_evaluator(models, results, risks, ks, dots)
      dp <- if (!is.null(con)) constraint_draw_plan(constraint, ks$specs, con$search)
      dr <- run_draws(models[[1]], ks$specs, n_draws, seed, sampling, lhs_replicates, NULL,
                      evaluate_inputs = evaluate, accept = accept, max_draws = max_draws,
                      make_uniforms = dp$uniforms, cl = if (n_draws >= parallel_min_runs) use_cluster())
      if (!is.null(dp)) dr$constraint <- c(dr$constraint, list(method = dp$method, expected = dp$expected))
      for (o in nm) {
        res <- results[[o]]
        res$draws <- outcome_draw_subset(dr, o, ks)
        res <- attach_intervals(res)
        res$ranks <- draw_ranks(res)
        res$notes <- c(res$notes, draw_notes(res$draws, event = inherits(res, "dc_event_result")))
        results[[o]] <- res
      }
    }
  } else if (sum(!startsWith(names(ks$specs) %||% character(0), "between:"))) {
    n_unc <- sum(!startsWith(names(ks$specs), "between:"))
    notes <- sprintf("%d input%s a distribution, but n_draws = 0: the results are point estimates without intervals.",
                     n_unc, if (n_unc == 1L) " has" else "s have")
  }
  if (!is.null(groups)) {
    for (o in nm) {
      gr <- group_results(results[[o]], groups)
      results[[o]]$groups <- gr$table
      results[[o]]$group_ranks <- gr$ranks
    }
  }
  if (!is.null(con)) {
    notes <- c(notes, constraint_notes(con$nearest, dr$constraint, constraint))
    constraint_draw_warning(dr$constraint, n_draws)
    for (o in nm) results[[o]]$constraint$draws <- dr$constraint
  }
  out <- structure(list(results = results, outcomes = nm, events = events, draws = dr,
                        notes = c(merge_outcome_notes(results), notes),
                        settings = list(seed = seed, n_draws = n_draws, sampling = sampling, groups = groups)),
                   class = "dc_outcomes")
  if (!is.null(con)) {
    out$constraint <- list(constraint = constraint, targets = con$targets, nearest = con$nearest,
                           inputs = con$inputs, draws = dr$constraint, search = con$search)
  }
  out$table <- contribution_table(out)
  out$totals <- outcome_totals(results)
  out
}

# The overall or baseline risk of each event outcome, given by outcome
# (what = "mean": the overall or baseline mean of each outcome on the logit
# scale; `flags` marks those outcomes).
outcome_risks <- function(overall_risk, baseline_risk, events, what = "risk", models = NULL) {
  ev <- names(events)[events]
  mean_ <- what == "mean"
  example <- if (length(ev)) ev[1] else if (mean_) "welfare" else "culling"
  ex_value <- if (mean_) 70 else 0.25
  kind_text <- if (mean_) "outcomes on the logit scale" else "event outcomes"
  by_outcome <- function(x, arg) {
    if (is.null(x)) return(list())
    if (inherits(x, "dc_dist") || is.null(names(x)) || any(!nzchar(names(x)))) {
      dc_stop("input", sprintf("With several impact tables, `%s` is given by outcome, e.g. %s = list(%s = %s).",
                               arg, arg, example, ex_value))
    }
    x <- as.list(x)
    bad <- setdiff(names(x), names(events))
    if (length(bad)) {
      dc_stop("input", sprintf("`%s` names outcomes that are not impact tables of the model: %s.", arg, join_and(bad)))
    }
    add <- names(x)[!events[names(x)]]
    if (length(add)) {
      dc_stop("unsupported", sprintf("`%s` is used only for %s; %s %s not.", arg, kind_text,
                                     join_and(add), if (length(add) == 1L) "is" else "are"))
    }
    x
  }
  ov <- by_outcome(overall_risk, paste0("overall_", what))
  bl <- by_outcome(baseline_risk, paste0("baseline_", what))
  out <- list()
  for (o in names(events)) {
    if (!events[[o]]) {
      out[[o]] <- list(value = NULL, dist = NULL, kind = NULL, given = NULL)
      next
    }
    if (is.null(ov[[o]]) && is.null(bl[[o]])) {
      if (mean_) {
        dc_stop("input", sprintf("The outcome '%s' is on the logit scale and needs its mean: overall_mean = list(%s = ...) (the mean outcome in the whole population) or baseline_mean = list(%s = ...) (in the condition-free group).",
                                 o, o, o))
      }
      dc_stop("input", sprintf("The event outcome '%s' needs a risk: overall_risk = list(%s = ...) (the risk of the event in the whole population over the period) or baseline_risk = list(%s = ...) (in the condition-free group).",
                               o, o, o))
    }
    r <- if (mean_) check_level(ov[[o]], bl[[o]], models[[o]]) else check_overall_risk(ov[[o]], TRUE, bl[[o]])
    r$given <- if (is.null(ov[[o]])) bl[[o]] else ov[[o]]
    out[[o]] <- r
  }
  out
}

# The inputs to draw: the population's (shared), then each outcome's impact
# rows ("impacts:<outcome>:<row>") and risk ("risk:<outcome>"; the mean of a
# logit table, "mean:<outcome>"). `keymap`:
# for each outcome, its keys in the draws, named, mapped to its model's keys.
outcome_specs <- function(models, results, risks) {
  first <- draw_specs(models[[1]], NULL, results[[1]]$pooling$frozen)
  pop <- first[!startsWith(names(first) %||% character(0), "impacts:")]
  specs <- pop
  keymap <- list()
  for (o in names(models)) {
    so <- draw_specs(models[[o]], risks[[o]]$dist, NULL, results[[o]]$row_se)
    so <- so[startsWith(names(so) %||% character(0), "impacts:") | startsWith(names(so) %||% character(0), "between:impacts:") |
               names(so) %in% level_keys]
    if (!length(so)) {
      keymap[[o]] <- stats::setNames(character(0), character(0))
      next
    }
    new <- ifelse(names(so) %in% level_keys, paste0(names(so), ":", o),
                  ifelse(startsWith(names(so), "between:impacts:"), paste0("between:impacts:", o, ":", substring(names(so), 17L)),
                         paste0("impacts:", o, ":", substring(names(so), 9L))))
    keymap[[o]] <- stats::setNames(names(so), new)
    specs <- c(specs, stats::setNames(so, new))
  }
  list(specs = specs, population = names(pop), keymap = keymap)
}

# The function that adjusts every outcome for one drawn set of inputs: the
# population is set and its joint distribution fitted once, then each
# outcome is adjusted on it (as in the draws of a single impact table:
# pooling and impact-row SDs of the central estimate). A failure in any
# outcome rejects the draw for all; the condition names the outcome.
outcomes_evaluator <- function(models, results, risks, ks, dots) {
  run <- outcomes_runner(models, results, risks, ks, dots)
  function(x) run(x)$q
}

# The runs of every outcome for one set of inputs `x` (named by the keys of
# the draws): list(res = the run of each outcome, q = their quantities,
# prefixed "<outcome>:"). `central = TRUE`: runs with the details of a
# central result (no quantities). `cache = TRUE` (the nearest inputs):
# the joint distribution is reused while the population's inputs do not
# change, and an outcome's run while its own inputs do not change either.
# `x` can also set inputs without a distribution (single_input_fixes()):
# the population's by their canonical keys ("prob:<d>", "associations:<row>"),
# an outcome's as "impacts:<outcome>:<row>" and "risk:<outcome>".
outcomes_runner <- function(models, results, risks, ks, dots, cache = FALSE) {
  nm <- names(models)
  plans <- lapply(results, function(r) r$settings$plan)
  need_joint <- any(!vapply(plans, function(p) isTRUE(p$shortcut), logical(1)))
  js <- NULL
  for (r in results) {
    if (!is.null(r$joint) && identical(r$joint$backend, "exact")) {
      js <- r$joint
      break
    }
  }
  pool <- plans[[1]]$pool %||% "random"
  frozen_assoc <- results[[1]]$pooling$frozen
  fj <- utils::modifyList(dots[intersect(names(dots), joint_arg_names)], plans[[1]]$fit_args)
  first <- models[[1]]
  memo <- new.env(parent = emptyenv())
  memo$out <- list()
  function(x, central = FALSE) {
    xp <- x[names(x) %in% ks$population | grepl("^(prob|associations):", names(x))]
    use <- cache && !central && !is.null(memo$xp) && identical(memo$xp, xp)
    m1 <- set_inputs(first, xp)
    # With the cache, a new joint distribution starts from the last one
    # fitted (the nearest inputs: successive inputs differ little).
    js_now <- if (cache && !is.null(memo$joint) && identical(memo$joint$backend, "exact")) memo$joint else js
    jt <- if (need_joint) {
      if (use) memo$joint else
        do.call(event_joint, c(list(as_population(m1), NULL, joint_start = js_now, pool = pool,
                                    frozen = frozen_assoc, between = m1$between), fj))
    }
    if (cache && !central && !use) {
      memo$xp <- xp
      memo$joint <- jt
      memo$out <- list()
    }
    rs <- vector("list", length(nm))
    names(rs) <- nm
    qs <- vector("list", length(nm))
    for (j in seq_along(nm)) {
      o <- nm[j]
      km <- ks$keymap[[o]]
      # Inputs of this outcome without a distribution, mapped to its model.
      lvk <- paste0(level_key(models[[o]]), ":", o)
      ek <- names(x)[(startsWith(names(x), paste0("impacts:", o, ":")) | names(x) == lvk) & !(names(x) %in% names(km))]
      if (length(ek)) {
        km <- c(km, stats::setNames(ifelse(ek == lvk, level_key(models[[o]]),
                                           paste0("impacts:", substring(ek, nchar(o) + 10L))), ek))
      }
      xi <- x[names(km)]
      if (use && !is.null(memo$out[[o]]) && identical(memo$out[[o]]$xi, xi)) {
        rs[[o]] <- memo$out[[o]]$res
        qs[[j]] <- memo$out[[o]]$q
        next
      }
      q <- tryCatch({
        names(xi) <- unname(km)
        mo <- set_inputs(models[[o]], c(xp, xi[!(names(xi) %in% level_keys)]))
        lk <- names(xi)[names(xi) %in% level_keys]
        r <- if (length(lk)) xi[[lk[1]]] else NULL
        if (!is.null(r) && !level_ok(models[[o]], r)) {
          dc_stop("infeasible", sprintf("%s:%s = %g is not a valid %s.", level_key(models[[o]]), o, r,
                                        if (has_level(models[[o]])) "mean (within the bounds)" else "risk (between 0 and 1)"))
        }
        ce <- results[[o]]
        res <- run_point(mo, plans[[o]], risk = r %||% risks[[o]]$value,
                         joint = if (isTRUE(plans[[o]]$shortcut)) NULL else jt, warn = FALSE, dots = dots,
                         joint_start = js, start = start_of(ce),
                         frozen = list(associations = ce$pooling$frozen, impacts = ce$row_se),
                         central = central, raw = !central)
        rs[[o]] <- res
        if (central) NULL else {
          v <- result_quantities(res)
          if (!all(is.finite(v))) dc_stop("nonfinite", "Non-finite results.")
          v
        }
      }, deconflate_error = function(e) {
        e$outcome <- o
        stop(e)
      })
      if (!central) qs[[j]] <- stats::setNames(q, paste0(o, ":", names(q)))
      if (cache && !central) memo$out[[o]] <- list(xi = x[names(km)], res = rs[[o]], q = qs[[j]])
    }
    list(res = rs, q = if (central) NULL else unlist(qs))
  }
}

# The draws of one outcome, in the layout of a single impact table (its
# quantities without the outcome prefix; the inputs named as in its model).
outcome_draw_subset <- function(dr, o, ks) {
  out <- dr
  pre <- paste0(o, ":")
  v <- dr$values
  if (!is.null(v)) {
    vo <- v[, startsWith(colnames(v), pre), drop = FALSE]
    colnames(vo) <- substring(colnames(vo), nchar(pre) + 1L)
    out$values <- vo
  }
  km <- ks$keymap[[o]]
  keep <- c(ks$population, names(km))
  new <- c(ks$population, unname(km))
  ren <- function(M) {
    if (is.null(M)) return(NULL)
    M <- M[, keep, drop = FALSE]
    colnames(M) <- new
    M
  }
  out$params <- ren(dr$params)
  out$uniforms <- ren(dr$uniforms)
  out$specs <- stats::setNames(dr$specs[keep], new)
  out$summary <- summarise_draws(out)
  out
}

# Notes of the outcomes: once each; notes that only some outcomes have are
# marked with their names.
merge_outcome_notes <- function(results) {
  all <- lapply(results, function(r) unique(r$notes %||% character(0)))
  u <- unique(unlist(all, use.names = FALSE))
  if (!length(u)) return(character(0))
  vapply(u, function(n) {
    has <- names(all)[vapply(all, function(a) n %in% a, logical(1))]
    if (length(has) == length(all)) n else sprintf("[%s] %s", paste(has, collapse = ", "), n)
  }, character(1), USE.NAMES = FALSE)
}

# Totals of each outcome: the aggregate (additive) or attributable risk
# (event), raw and adjusted (the central value), with the 95% interval and,
# with draws, the mean, median and quartiles of the draws.
outcome_totals <- function(results) {
  rows <- lapply(names(results), function(o) {
    r <- results[[o]]
    if (inherits(r, "dc_event_result")) {
      s <- r$attributable$summary
      st <- function(k) s[[paste0("attributable_", k)]] %||% NA_real_
      out <- data.frame(outcome = o, quantity = "attributable risk", units = "proportion",
                        raw = s$raw_attributable %||% NA_real_, adjusted = s$attributable,
                        stringsAsFactors = FALSE)
    } else {
      tt <- r$totals
      st <- function(k) tt[[paste0("adjusted_total_", k)]] %||% NA_real_
      out <- data.frame(outcome = o, quantity = "aggregate", units = r$units %||% NA_character_,
                        raw = tt$raw_total %||% NA_real_, adjusted = tt$adjusted_total,
                        stringsAsFactors = FALSE)
    }
    for (k in draw_columns) out[[k]] <- st(k)
    out
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# Row-bind data frames with different columns (missing columns are NA).
rbind_fill <- function(tabs) {
  tabs <- tabs[!vapply(tabs, is.null, logical(1))]
  if (!length(tabs)) return(NULL)
  cols <- unique(unlist(lapply(tabs, names)))
  tabs <- lapply(tabs, function(t) {
    for (cc in setdiff(cols, names(t))) t[[cc]] <- rep(NA, nrow(t))
    t[, cols, drop = FALSE]
  })
  out <- do.call(rbind, tabs)
  rownames(out) <- NULL
  out
}

# One outcome of a result or model with several impact tables (the
# sensitivity tools work on one outcome at a time).
pick_outcome <- function(x, outcome) {
  multi <- inherits(x, c("dc_outcomes", "dc_outcomes_model"))
  if (!multi) {
    if (!is.null(outcome)) {
      dc_stop("input", "`outcome` is used only with several impact tables (a model or deconflate() result with a list of impact tables).")
    }
    return(x)
  }
  items <- if (inherits(x, "dc_outcomes")) x$results else x$models
  quoted <- join_and(sprintf("\"%s\"", names(items)))
  if (is.null(outcome)) {
    if (length(items) == 1L) return(items[[1]])
    dc_stop("input", sprintf("There are several outcomes: choose one with `outcome = ` (%s).", quoted))
  }
  if (!is.character(outcome) || length(outcome) != 1L || !outcome %in% names(items)) {
    dc_stop("input", sprintf("`outcome` must be one of %s.", quoted))
  }
  items[[outcome]]
}

# Results ---------------------------------------------------------------------

#' Draws of a result with several impact tables
#'
#' The accepted draws of a [deconflate()] result with several impact tables
#' (all outcomes on the same population, so draw `k` of every outcome comes
#' from the same drawn prevalences and associations). Use them to combine
#' outcomes draw by draw, e.g. a weighted sum of their totals, and take
#' intervals over the draws; the package itself does not weight or value
#' outcomes.
#'
#' @param result A [deconflate()] result with several impact tables (class
#'   `dc_outcomes`).
#' @return A data frame with one row per draw and quantity: `draw` (the
#'   draw's number), `outcome`, `quantity` (`adjusted`, `contribution`,
#'   `total`, `raw_total` and, for event outcomes, `fraction`), `condition`
#'   (the condition or interaction; `NA` for totals), `value` and `weight`
#'   (the draw's weight, adding up to 1 over the draws: equal, except for
#'   targeted draws under a constraint, which carry importance weights; use
#'   them for means and quantiles, e.g. `weighted.mean(value, weight)`). For
#'   event outcomes, `adjusted` is the hazard ratio and `total` the
#'   attributable risk.
#' @export
#' @examples
#' dir <- file.path(tempdir(), "outcome-draws")
#' dc_template(dir, overwrite = TRUE)
#' m <- dc_read_inputs(conditions = file.path(dir, "conditions.csv"),
#'                     associations = file.path(dir, "associations.csv"),
#'                     impacts = list(yield = file.path(dir, "yield.csv"),
#'                                    culling = file.path(dir, "culling.csv")),
#'                     units = c(yield = "% of yield"))
#' res <- deconflate(m, overall_risk = list(culling = 0.25), n_draws = 20, seed = 1)
#' d <- outcome_draws(res)
#' head(d)
#' # Draw by draw: the yield total and the culling attributable risk
#' tot <- d[d$quantity == "total", ]
#' wide <- reshape(tot[, c("draw", "outcome", "value")], idvar = "draw",
#'                 timevar = "outcome", direction = "wide")
#' cor(wide$value.yield, wide$value.culling)
outcome_draws <- function(result) {
  if (!inherits(result, "dc_outcomes")) {
    dc_stop("input", "`result` must come from deconflate() with several impact tables (a list of impact tables).")
  }
  v <- result$draws$values
  if (is.null(v) || !nrow(v)) {
    dc_stop("unsupported", "The result has no draws: run deconflate() with n_draws > 0 and inputs with distributions.")
  }
  nm <- colnames(v)
  o <- sub(":.*$", "", nm)
  rest <- substring(nm, nchar(o) + 2L)
  quantity <- sub(":.*$", "", rest)
  condition <- ifelse(grepl(":", rest, fixed = TRUE), substring(rest, nchar(quantity) + 2L), NA_character_)
  n <- nrow(v)
  data.frame(draw = rep(result$draws$draw, times = ncol(v)), outcome = rep(o, each = n),
             quantity = rep(quantity, each = n), condition = rep(condition, each = n), value = as.vector(v),
             weight = rep(draw_weights(result$draws), times = ncol(v)),
             stringsAsFactors = FALSE)
}

#' @export
print.dc_outcomes <- function(x, ...) {
  nm <- names(x$results)
  cat(sprintf("<dc_outcomes> %d outcome%s on one population: %s\n\n", length(nm), if (length(nm) == 1L) "" else "s",
              paste(nm, collapse = ", ")))
  ids <- x$results[[1]]$contributions$condition %||% x$results[[1]]$adjusted$condition
  wide <- data.frame(condition = ids, stringsAsFactors = FALSE)
  for (o in nm) {
    ct <- x$results[[o]]$contributions
    wide[[o]] <- if (is.null(ct)) NA_real_ else ct$contribution[match(ids, ct$condition)]
  }
  cat("Contributions by condition (each outcome in its own units; event outcomes: attributable risk)\n")
  print_table(wide, left = "condition")
  cat("\nTotals\n")
  print_table(x$totals, left = c("outcome", "quantity", "units"))
  cat("\n")
  cat_wrapped(c(uncertainty_line(x$draws),
                "Each outcome in full: x$results$<outcome> (print, summary, plot); all outcomes: summary(x), contribution_table(x); the draws: outcome_draws(x)."))
  print_notes(x$notes)
  invisible(x)
}

#' @rdname summary.dc_result
#' @export
summary.dc_outcomes <- function(object, ...) {
  structure(list(outcomes = lapply(object$results, summary), totals = object$totals, notes = object$notes),
            class = "summary.dc_outcomes")
}

#' @export
print.summary.dc_outcomes <- function(x, ...) {
  for (o in names(x$outcomes)) {
    cat(sprintf("== Outcome: %s ==\n", o))
    print(x$outcomes[[o]])
    cat("\n")
  }
  cat("Totals of all outcomes\n")
  print_table(x$totals, left = c("outcome", "quantity", "units"))
  invisible(x)
}

#' @rdname plots
#' @param outcome For a result with several impact tables: the outcome to
#'   plot (default: each outcome in turn).
#' @export
plot.dc_outcomes <- function(x, type = c("impacts", "contributions", "groups", "ranks", "group_ranks", "rows"),
                             main = NULL, outcome = NULL, ...) {
  type <- arg_choice(type)
  os <- if (is.null(outcome)) names(x$results) else {
    pick_outcome(x, outcome)
    outcome
  }
  if (length(os) > 1L && grDevices::dev.interactive()) {
    old <- grDevices::devAskNewPage(TRUE)
    on.exit(grDevices::devAskNewPage(old))
  }
  out <- lapply(os, function(o) plot(x$results[[o]], type = type, main = main))
  names(out) <- os
  invisible(out)
}

#' @rdname plot_data
#' @param outcome For a result with several impact tables: one outcome
#'   (default: all, with an `outcome` column).
#' @export
plot_data.dc_outcomes <- function(x, type = c("impacts", "contributions", "groups", "ranks", "group_ranks", "rows"),
                                  outcome = NULL, ...) {
  type <- arg_choice(type)
  if (!is.null(outcome)) return(plot_data(pick_outcome(x, outcome), type))
  d <- lapply(names(x$results), function(o) {
    t <- plot_data(x$results[[o]], type)
    if (is.data.frame(t)) cbind(outcome = rep(o, nrow(t)), t, stringsAsFactors = FALSE) else t
  })
  names(d) <- names(x$results)
  if (all(vapply(d, is.data.frame, logical(1)))) rbind_fill(d) else d
}
