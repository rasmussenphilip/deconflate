#' Describe the conditions in a system
#'
#' One row per condition: how common it is in the whole population. Rows about
#' two or more conditions (associations, combinations, prevalences within
#' subgroups) belong in [dc_associations()].
#'
#' Probabilities, associations, impacts and the overall risk must all refer
#' to the same period (for example a lactation or a year) and the same
#' population.
#'
#' @param condition Character vector of unique condition ids (no `|`, `;` or
#'   `:`; `"all"` and `"others"` are reserved).
#' @param value Numeric vector of condition occurrence values, interpreted
#'   according to `measure`.
#' @param measure Character, one per condition (or recycled):
#'   * `"prevalence"`: proportion of units affected at a representative
#'     point in time (used as the probability directly).
#'   * `"probability"`: probability of at least one case within the period
#'     (used directly).
#'   * `"incidence_rate"`: expected number of cases per unit within the
#'     period (e.g. `0.48` for 48 cases per 100 lactations). Converted
#'     to a probability assuming Poisson-distributed events,
#'     `1 - exp(-value)`, as in Rasmussen et al. (2024), eq. 1.
#' @param note Optional free text (e.g. the source of the value); never used
#'   by the package.
#' @param ... Not used. Arguments of earlier versions give a message:
#'   `label`, `time_horizon`, `reference_population` and `source` are
#'   ignored (put free text in `note`).
#'
#' @return A `dc_conditions` data frame with the converted probability in
#'   column `prob` and the inputs retained.
#' @export
#' @examples
#' dc_conditions(c("SCK", "PTB"), c(0.4789, 0.1001),
#'             measure = c("incidence_rate", "prevalence"),
#'             note = c("per lactation", "herd prevalence"))
dc_conditions <- function(condition, value, measure = "prevalence", note = NA_character_, ...) {
  old_args(unused_args(list(...)), c(type = "`type` is now called `measure` (prevalence, probability or incidence_rate).",
                        id = "`id` is now called `condition`."))
  condition <- as.character(condition)
  n <- length(condition)
  if (n < 1L) dc_stop("input", "At least one condition is required.")
  check_ids(condition)
  if (length(value) != n) dc_stop("input", "`value` must have one entry per condition.")
  check_numeric(value, "value")
  if (any(value < 0)) dc_stop("input", "`value` must be non-negative.")
  measure <- as.character(recycle_arg(measure, n, "measure"))
  check_choices(measure, condition_measures, "measure")

  prob <- ifelse(measure == "incidence_rate", 1 - exp(-value), value)
  if (any(prob <= 0 | prob >= 1)) {
    dc_stop("infeasible", sprintf("Condition probabilities must lie strictly between 0 and 1 (check: %s).",
                     paste(condition[prob <= 0 | prob >= 1], collapse = ", ")))
  }
  out <- data.frame(
    condition = condition, prob = prob, value = value, measure = measure,
    note = as.character(recycle_arg(note, n, "note")),
    stringsAsFactors = FALSE
  )
  class(out) <- c("dc_conditions", "data.frame")
  out
}

condition_measures <- c("prevalence", "probability", "incidence_rate")

#' Describe associations between conditions
#'
#' Each row is one estimate from a study: an association between two
#' conditions, or between combinations of conditions, possibly within a subgroup
#' or adjusted for other conditions. Several rows can describe the same
#' association (they are pooled). Pairs that no row mentions are unknown: the
#' model fills in their association from the others (see [deconflate()]). To
#' state that two conditions are unrelated, give the pair an odds ratio of 1.
#'
#' @section What a row means:
#' `condition` (G) is the outcome and `associated_with` (H) the comparison:
#' the group with all of H against the group with none of H (for one condition,
#' with against without). Each can be one condition or a combination, with ids
#' separated by `";"` (e.g. `"MAS;SCK"`). `among` narrows the population to a
#' subgroup: ids that are present (`"SCK"`), absent (`"no SCK"`), both
#' (`"SCK;no MET"`), or `"no others"` (none of the conditions not named in the
#' row).
#'
#' * `"OR"` (default), `"RR"`, `"RD"`, `"phi"`: odds ratio, risk ratio
#'   `P(G | H) / P(G | no H)`, risk difference and phi correlation of the
#'   2x2 table of G by H, within `among`.
#' * `"prevalence"`: `P(G | H)` within `among`; without `associated_with`,
#'   the prevalence of G (a combination, or a condition within a subgroup).
#'   The prevalence of one condition in the whole population belongs in
#'   [dc_conditions()].
#' * `"OR_ratio"`: the odds ratio of G and H among `among` divided by their
#'   odds ratio among the complement of `among` (one condition, present or
#'   absent): how much a third condition changes an association, as a study
#'   that reports stratum-specific odds ratios would give it.
#'
#' `adjusted_for`: an odds ratio adjusted for other conditions of the model
#' (ids separated by `";"`, or `"all"` for every other condition), from a
#' logistic regression of G on H and those conditions, is an exact conditional
#' association and is used as such (G and H must be single conditions). Names
#' that are not conditions of the model (e.g. `"parity"`) are factors outside
#' the model: they are ignored, with a note, and a row adjusted only for them
#' is used as a crude association.
#'
#' Measures are applied to the modelled population's own probabilities
#' ("transported"): this assumes the measure is the same in the source study
#' and in the modelled population.
#'
#' @param condition,associated_with Condition ids or combinations (`"a;b"`).
#' @param value Numeric association values (required).
#' @param measure Character, one per row or recycled (see What a row means).
#' @param among Optional subgroups (see What a row means).
#' @param adjusted_for Optional adjustment sets (see What a row means).
#' @param study Optional study label: identifies the row in `$estimates` and
#'   the diagnosis.
#' @param note Optional free text (e.g. the citation); never used by the
#'   package.
#' @param ... Not used (arguments of earlier versions give a message;
#'   `source` is ignored: put free text in `note`). The arguments after it
#'   must be named.
#'
#' @return A `dc_associations` data frame (with the row number of each row
#'   in column `row`).
#' @export
#' @examples
#' dc_associations(c("d1", "d2"), c("d2", "d3"), c(2, 3))
#' # An odds ratio within a subgroup, and how much d3 changes it
#' dc_associations(c("d1", "d1"), c("d2", "d2"), c(2.5, 1.8),
#'                 measure = c("OR", "OR_ratio"), among = c("d3", "d3"))
dc_associations <- function(condition, associated_with = NA_character_, value, measure = "OR", ...,
                            among = NA_character_, adjusted_for = NA_character_,
                            study = NA_character_, note = NA_character_) {
  old_args(unused_args(list(...)), c(
    adjusted = "`adjusted` is no longer used: an association is adjusted when `adjusted_for` names conditions of the model.",
    disease1 = "`disease1` and `disease2` are now called `condition` and `associated_with`.",
    disease2 = "`disease1` and `disease2` are now called `condition` and `associated_with`."))
  condition <- as.character(condition)
  n <- length(condition)
  if (!n) dc_stop("input", "At least one association row is required (or leave the associations out).")
  if (missing(value)) dc_stop("input", "Give each association a `value`.")
  value <- as.numeric(recycle_arg(value, n, "value"))
  if (anyNA(value)) {
    dc_stop("input", "Association `value` is missing for some rows. Leave a pair out (no row) if its association is unknown.")
  }
  if (any(!is.finite(value))) dc_stop("input", "Association values must be finite.")
  measure <- as.character(recycle_arg(measure, n, "measure"))
  old <- intersect(measure, names(retired_measures))
  if (length(old)) dc_stop("unsupported", retired_measures[[old[1]]])
  check_choices(measure, association_measures, "measure")
  bad <- measure %in% c("OR", "RR", "OR_ratio") & value <= 0
  if (any(bad)) {
    dc_stop("infeasible", "Odds ratios, risk ratios and odds ratio ratios must be positive.")
  }
  bad <- measure %in% c("RD", "phi") & (value < -1 | value > 1)
  if (any(bad)) dc_stop("infeasible", "Risk differences and phi must lie between -1 and 1.")
  bad <- measure == "prevalence" & (value <= 0 | value >= 1)
  if (any(bad)) dc_stop("infeasible", "A prevalence must lie strictly between 0 and 1.")
  out <- data.frame(
    row = seq_len(n), condition = condition,
    associated_with = clean_na(recycle_arg(associated_with, n, "associated_with")),
    among = clean_na(recycle_arg(among, n, "among")),
    adjusted_for = clean_na(recycle_arg(adjusted_for, n, "adjusted_for")),
    measure = measure, value = value,
    study = as.character(recycle_arg(study, n, "study")),
    note = as.character(recycle_arg(note, n, "note")),
    stringsAsFactors = FALSE
  )
  class(out) <- c("dc_associations", "data.frame")
  out
}

# Association measures, and the measures of earlier versions with what to do
# instead.
association_measures <- c("OR", "RR", "RD", "phi", "prevalence", "OR_ratio")
retired_measures <- c(
  independent = "measure = 'independent' is no longer used: give the pair an odds ratio of 1 (value 1, measure OR).",
  unknown = "measure = 'unknown' is no longer used: leave the pair out. Pairs without a row are unknown, and the model fills in their association.",
  table = "measure = 'table' is no longer used: compute the odds ratio from the counts, n11 * n00 / (n10 * n01), and enter it with measure OR.",
  cond_prob = "measure = 'cond_prob' is now 'prevalence': P(condition | associated_with) is the prevalence of `condition` in the group with `associated_with`."
)

#' Describe the population: conditions and their associations
#'
#' A population holds the condition probabilities and the association rows.
#' Combine it with an impact table, or a named list of them, in [dc_model()]. Every row is checked
#' against the conditions (see [dc_associations()] for what a row means).
#'
#' @param conditions A [dc_conditions()] object.
#' @param associations Optional [dc_associations()] object. [deconflate()]
#'   needs at least one association; [sensitivity()] and
#'   [threshold()] also run without any. Rows without a number, or with
#'   the number of an earlier row (e.g. after `rbind()`), get the next free
#'   numbers.
#' @param ... Not used (arguments of earlier versions give a message).
#' @return A `dc_population` object.
#' @export
#' @examples
#' pop <- dc_population(
#'   dc_conditions(c("d1", "d2", "d3"), c(0.10, 0.15, 0.20)),
#'   dc_associations(c("d1", "d2"), c("d2", "d3"), c(2, 3))
#' )
#' pop
dc_population <- function(conditions, associations = NULL, ...) {
  old_args(list(...), c(three_way = three_way_message,
                        adjusted_associations = "`adjusted_associations` is no longer used: an association adjusted for conditions of the model is used exactly, and one adjusted only for other factors is used as crude (with a note)."))
  if (!inherits(conditions, "dc_conditions")) dc_stop("input", "`conditions` must be created with dc_conditions().")
  ids <- conditions$condition
  if (!is.null(associations)) {
    if (!inherits(associations, "dc_associations")) {
      dc_stop("input", "`associations` must be created with dc_associations().")
    }
    if (!nrow(associations)) associations <- NULL
  }
  if (!is.null(associations)) {
    associations <- number_rows(associations)
    for (r in seq_len(nrow(associations))) association_spec(associations[r, ], ids)
  }
  structure(list(conditions = conditions, associations = associations), class = "dc_population")
}

three_way_message <- "Three-way terms are now association rows: condition d1, associated_with d2, among d3, measure OR_ratio (the odds ratio of d1 and d2 among d3 divided by that in the group without d3)."
interactions_message <- "Interactions are now rows of the impact table: condition 'd1;d2' (the combination) with adjusted_for 'all' gives the interaction itself; a crude row compares the group with both conditions to units with neither."

#' Describe raw impact estimates
#'
#' An impact table holds the estimates of one outcome, one row per estimate
#' (for several outcomes, one table each; see [dc_model()]). A condition can have several rows (e.g. from several studies, or
#' crude and adjusted), and a row can be about a combination of conditions or
#' a subgroup. There are two kinds of impact table:
#'
#' * **Additive impacts** (no `measure`): amounts in the outcome's own units,
#'   the same for every row (e.g. kg of milk, percent of yield, days, a
#'   welfare score). The package does not convert units; results come back
#'   in the units supplied. Adjust them with [deconflate()].
#' * **Event impacts** (`measure` given): comparisons of the risk of an event
#'   (e.g. death or culling), as hazard ratios (`"HR"`), rate ratios
#'   (`"rate_ratio"`), risk ratios (`"RR"`), odds ratios (`"OR"`) or risk
#'   differences (`"RD"`), which can be mixed. Adjust them with
#'   [deconflate()] (snapshot hazard model).
#'
#' @section What a row means:
#' The model has an impact for each condition and an interaction for each
#' combination that appears in `condition`. A row compares the group with all
#' the conditions in `condition` against the group with none of them (for one
#' condition: with against without), within the subgroup `among` (as in
#' [dc_associations()], including `"no others"`, e.g. "only this condition
#' against the condition-free group").
#'
#' * Crude (empty `adjusted_for`): the difference in the outcome between the
#'   two groups (event impacts: the ratio or difference of their hazards or
#'   risks).
#' * Adjusted (`adjusted_for` names conditions, separated by `";"`): additive
#'   impacts are coefficients of a linear regression of the outcome on the
#'   condition (for a combination: its members, their smaller combinations and
#'   the combination itself) and the conditions in `adjusted_for`; event
#'   impacts are comparisons within strata of those conditions (for a
#'   combination, the interaction contrast), combined with
#'   Mantel-Haenszel-type weights. `"all"` means every other condition and
#'   combination term of the model: the row is then the term's own value (a
#'   combination adjusted for `all` is its interaction; for event impacts
#'   this holds for hazard and rate ratios). Within a subgroup `among`
#'   naming present conditions, it is the sum of the term and the terms that
#'   combine it with those conditions (e.g. `a` among `c`, adjusted for all,
#'   is the impact of `a` plus the `a;c` interaction, when the model has
#'   one). Names that are not conditions of the model are factors outside the
#'   model, ignored with a note.
#'
#' Every condition needs at least one row of its own (for no effect: 0 for
#' additive impacts and risk differences, 1 for ratios). The rows must
#' determine every impact and interaction; [deconflate()] says which are not
#' determined otherwise. Several rows about the same impacts are fitted
#' together by weighted least squares (see [deconflate()]).
#'
#' A Cox hazard ratio estimated over follow-up is not exactly a snapshot
#' comparison (see [deconflate()], "Event impacts"); entering one is an
#' approximation and the user's assumption. Risk ratios, odds ratios and
#' risk differences refer to the period of the overall risk given to
#' [deconflate()].
#'
#' @param condition Character vector of condition ids or combinations (`"a;b"`).
#' @param value Numeric raw impacts.
#' @param among,adjusted_for Optional subgroups and adjustment sets (see What
#'   a row means).
#' @param measure `NULL` (default) for additive impacts; for event impacts,
#'   one measure per row or recycled.
#' @param study Optional study label: identifies the row in `$estimates` and
#'   the diagnosis.
#' @param note Optional free text (e.g. the citation); never used by the
#'   package.
#' @param outcome,units Optional: what the impacts are about and their
#'   units, one text each (e.g. `outcome = "milk yield loss"`,
#'   `units = "% of yield"`). They are carried into the results and used in
#'   the printouts and plot titles; without them, these use general wording
#'   and the axes show no unit. (`label` is the old name of `outcome`: it
#'   still works, with a message.)
#' @param scale For additive impacts: how the conditions combine (see
#'   [deconflate()], section "Non-linear scales"). `"additive"` (default):
#'   impacts add. `"multiplicative"`: losses multiply (two 10% losses give
#'   19%); values are % of the outcome lost (4.8 = 4.8% less than without the
#'   condition; negative = a gain), below 100. `"logit"`: an outcome with
#'   bounds (e.g. a 0-100 score), whose effects shrink near the bounds;
#'   values are points lost (positive = a lower outcome), and [deconflate()]
#'   needs `overall_mean` or `baseline_mean`.
#' @param bounds For `scale = "logit"` (required): the lowest and highest
#'   possible values of the outcome, e.g. `c(0, 100)`.
#' @param ... Not used (arguments of earlier versions give a message;
#'   `source` is ignored: put free text in `note`). The arguments after it
#'   must be named.
#'
#' @return A `dc_impacts` data frame (attributes `outcome`, `units`,
#'   `kind`, `"additive"` or `"event"`, and for a non-linear scale `scale`
#'   and `bounds`). Tables joined with `rbind()` keep the attributes of the
#'   first.
#' @export
#' @examples
#' dc_impacts(c("d1", "d2", "d3"), c(2.5, 5, 7.5), outcome = "yield", units = "%")
#' # Two estimates for d1, and the interaction of d1 and d2
#' dc_impacts(c("d1", "d1", "d2", "d3", "d1;d2"), c(2.5, 2.1, 5, 7.5, 1),
#'            adjusted_for = c(NA, "d2", NA, NA, "all"), units = "%")
#' # Event impacts: culling, with mixed measures
#' dc_impacts(c("d1", "d2", "d3"), c(1.5, 1.3, 0.04), measure = c("HR", "RR", "RD"),
#'            outcome = "culling")
#' # Losses that multiply, and a 0-100 score
#' dc_impacts(c("d1", "d2", "d3"), c(4.8, 3.3, 5.6), units = "% of yield", scale = "multiplicative")
#' dc_impacts(c("d1", "d2", "d3"), c(10, 6, 5), units = "points", scale = "logit", bounds = c(0, 100))
dc_impacts <- function(condition, value, ..., among = NA_character_, adjusted_for = NA_character_,
                       measure = NULL, study = NA_character_, note = NA_character_,
                       outcome = NULL, units = NULL, scale = "additive", bounds = NULL) {
  dots <- list(...)
  if ("label" %in% names(dots)) {
    dc_note("Argument `label` is now called `outcome`: write `outcome = ` instead.")
    if (is.null(outcome)) outcome <- dots$label
    dots$label <- NULL
  }
  old_args(unused_args(dots, c("time_horizon", "reference_population", "source")), c(estimand = estimand_message))
  outcome <- meta_text(outcome, "outcome")
  units <- meta_text(units, "units")
  condition <- as.character(condition)
  n <- length(condition)
  if (!n) dc_stop("input", "At least one impact is required.")
  if (length(value) != n) dc_stop("input", "`value` must have one entry per row.")
  check_numeric(value, "value")
  event <- !is.null(measure)
  if (event) {
    measure <- as.character(recycle_arg(measure, n, "measure"))
    check_choices(measure, event_measures, "measure")
    bad <- measure != "RD" & value <= 0
    if (any(bad)) {
      dc_stop("input", sprintf("Ratios must be positive (check: %s).", paste(condition[bad], collapse = ", ")))
    }
    bad <- measure == "RD" & (value <= -1 | value >= 1)
    if (any(bad)) {
      dc_stop("input", sprintf("Risk differences must lie between -1 and 1 (check: %s).", paste(condition[bad], collapse = ", ")))
    }
  } else {
    measure <- rep(NA_character_, n)
  }
  out <- data.frame(row = seq_len(n), condition = condition,
                    among = clean_na(recycle_arg(among, n, "among")),
                    adjusted_for = clean_na(recycle_arg(adjusted_for, n, "adjusted_for")),
                    measure = measure, value = value,
                    study = as.character(recycle_arg(study, n, "study")),
                    note = as.character(recycle_arg(note, n, "note")),
                    stringsAsFactors = FALSE)
  attr(out, "outcome") <- outcome
  attr(out, "units") <- units
  attr(out, "kind") <- if (event) "event" else "additive"
  sc <- check_scale(scale, bounds, value, condition, event)
  if (sc$scale != "additive") {
    attr(out, "scale") <- sc$scale
    attr(out, "bounds") <- sc$bounds
  }
  class(out) <- c("dc_impacts", "data.frame")
  out
}

estimand_message <- "`estimand` is no longer used: an estimate is crude when `adjusted_for` is empty and adjusted for the conditions it names otherwise."

# Measures of event impacts.
event_measures <- c("HR", "rate_ratio", "RR", "OR", "RD")

# Kind of an impact table: "event" when it has measures, else "additive".
impact_kind <- function(impacts) {
  if (is.null(impacts)) return("additive")
  k <- attr(impacts, "kind")
  if (!is.null(k)) return(k)
  if (!is.null(impacts$measure) && any(!is.na(impacts$measure))) "event" else "additive"
}

#' Combine a population with an impact table
#'
#' @param population A [dc_population()]. For convenience, a [dc_conditions()]
#'   object can be given instead, together with `associations`.
#' @param impacts A [dc_impacts()] object, or a named list of them, one per
#'   outcome (e.g. `list(milk = dc_impacts(...), culling = dc_impacts(...))`):
#'   several impact tables on one population (see [deconflate()], section
#'   "Several impact tables"). The names are the outcomes; a table without
#'   `outcome` takes its name.
#' @param associations Used only when `population` is a [dc_conditions()]
#'   object; see [dc_population()].
#' @param distributions Optional named list of distributions ([distributions])
#'   for uncertain inputs, used when [deconflate()] runs draws. Names are
#'   keys: `"prob:<condition>"` (the condition's `value`, on the scale it was
#'   entered), `"associations:<row>"` and `"impacts:<row>"` (a row of those
#'   tables, by its number in `row`). For convenience, `"assoc:<d1>:<d2>"`
#'   names the crude row of a pair and `"impact:<id>"` the row of a condition
#'   or combination, when there is exactly one. [dc_read_inputs()] fills
#'   this in from the `dist` columns of the tables. When `population` is a
#'   model and `distributions` is not given, its distributions are kept,
#'   except those of impact rows that are replaced or changed. With several
#'   impact tables, impact rows are keyed by outcome:
#'   `"impacts:<outcome>:<row>"` (or `"impact:<outcome>:<id>"`); population
#'   keys apply to every outcome.
#' @param scale,bounds Optional: the scale of the impacts and, for
#'   `"logit"`, the bounds of the outcome, as in [dc_impacts()]. Given with a
#'   model and no `impacts`, they switch the scale of the model's own impact
#'   table (e.g. `dc_model(m, scale = "additive")` to compare with a
#'   multiplicative table); the values are checked again for the new scale.
#'   With several impact tables: one value for all, or by outcome (e.g.
#'   `scale = c(yield = "multiplicative")`, `bounds = list(welfare = c(0, 100))`).
#' @param ... Not used (arguments of earlier versions give a message).
#' @details Rows without a number in `row`, or with the number of an
#' earlier row, get the next free numbers (also in [dc_population()]), so
#' that tables joined with `rbind()` need no renumbering, e.g.
#' `dc_model(m, rbind(m$impacts, dc_impacts("d1;d2", 1, adjusted_for = "all")))`
#' adds an interaction row to the model `m` (and keeps the distributions of
#' its other rows). Distribution keys refer to the numbers after this (see
#' `$impacts` and `$associations` of the model). Additive and event impact
#' rows cannot be joined.
#' @return A `dc_model` object (which is also a `dc_population`). With a
#'   list of impact tables, a `dc_outcomes_model`: `models` (one `dc_model`
#'   per outcome, all with the same population), `conditions` and
#'   `associations`.
#' @export
#' @examples
#' m <- dc_model(
#'   dc_conditions(c("d1", "d2", "d3"), c(0.10, 0.15, 0.20)),
#'   dc_impacts(c("d1", "d2", "d3"), c(2.5, 5, 7.5), units = "%"),
#'   associations = dc_associations(c("d1", "d2"), c("d2", "d3"), c(2, 3)),
#'   distributions = list("impact:d1" = dist_normal(2.5, 0.5))
#' )
#' m
#' # The same impacts, losses multiplying instead of adding
#' m_mult <- dc_model(m, scale = "multiplicative")
#' deconflate(m_mult, n_draws = 0)$totals
#' deconflate(m, n_draws = 0)$totals
dc_model <- function(population, impacts = NULL, associations = NULL, distributions = NULL, ...,
                     scale = NULL, bounds = NULL) {
  old_args(list(...), c(interactions = interactions_message, three_way = three_way_message,
                        adjusted_associations = "`adjusted_associations` is no longer used."))
  # Switching the scale of a model's own impact tables.
  switch_scale <- is.null(impacts) && (!is.null(scale) || !is.null(bounds))
  if (inherits(population, "dc_outcomes_model")) {
    if (!switch_scale || !is.null(associations) || !is.null(distributions)) {
      dc_stop("input", "With a model of several impact tables, dc_model() only switches their scale (`scale`, `bounds`); build a new model from its population otherwise.")
    }
    return(apply_scales(population, scale, bounds))
  }
  if (switch_scale) {
    if (!inherits(population, "dc_model") || is.null(population$impacts)) {
      dc_stop("input", "`scale` without `impacts` switches the scale of a model's impact table: give a model with impacts, or give `impacts`.")
    }
    impacts <- population$impacts
  }
  if (inherits(population, "dc_conditions")) population <- dc_population(population, associations)
  if (!inherits(population, "dc_population")) {
    dc_stop("input", "`population` must be created with dc_population() (or be a dc_conditions object).")
  }
  ids <- population$conditions$condition
  if (!is.null(impacts) && is_impact_list(impacts)) {
    return(apply_scales(outcomes_model(population, impacts, distributions), scale, bounds))
  }
  if (!is.null(impacts)) {
    if (!inherits(impacts, "dc_impacts")) dc_stop("input", "`impacts` must be created with dc_impacts().")
    impacts <- number_rows(impacts)
    impacts <- check_impact_rows(impacts, ids)
    impacts <- set_scale(impacts, scale, bounds)
  }
  out <- population
  out$impacts <- impacts
  class(out) <- c("dc_model", "dc_population")
  if (is.null(distributions)) {
    # Distributions carried over from a model belong to its tables: those of
    # impact rows that were replaced or changed are dropped, those of rows
    # that are still there (e.g. after rbind() of a new row) are kept.
    distributions <- population$distributions
    if (length(distributions) && inherits(population, "dc_model") &&
        !identical(impacts, population$impacts)) {
      keep <- vapply(names(distributions), function(k) {
        !startsWith(k, "impacts:") || same_impact_row(population$impacts, impacts, as.integer(substring(k, 9L)))
      }, logical(1))
      distributions <- distributions[keep]
    }
  }
  out$distributions <- check_distributions(distributions, out)
  out
}

# Is impact row `r` the same in both tables (same number, condition,
# subgroup, adjustment, measure and value)?
same_impact_row <- function(old, new, r) {
  if (is.null(old) || is.null(new) || is.na(r)) return(FALSE)
  i <- match(r, old$row)
  j <- match(r, new$row)
  if (is.na(i) || is.na(j)) return(FALSE)
  cols <- c("condition", "among", "adjusted_for", "measure", "value")
  all(vapply(cols, function(cl) identical(old[[cl]][i], new[[cl]][j]), logical(1)))
}

# Check the rows of an impact table against the conditions: every row parses,
# every condition has a row of its own. Returns the table.
check_impact_rows <- function(impacts, ids) {
  kind <- impact_kind(impacts)
  has <- !is.na(impacts$measure %||% rep(NA_character_, nrow(impacts)))
  if (any(has) && !all(has)) {
    dc_stop("input", sprintf("The impact rows mix additive impacts (no measure) and event impacts (with a measure; rows %s): an impact table holds one kind.",
                     paste(impacts$row[has], collapse = ", ")))
  }
  if (all(has)) kind <- "event"
  for (r in seq_len(nrow(impacts))) impact_spec(impacts[r, ], ids)
  own <- unique(impacts$condition[!grepl(";", impacts$condition, fixed = TRUE)])
  miss <- setdiff(ids, trimws(own))
  if (length(miss)) {
    dc_stop("input", sprintf("No impact for: %s. Every condition needs a row of its own (for no effect: %s).",
                     paste(miss, collapse = ", "),
                     if (kind == "event") "1 for ratios, 0 for risk differences" else "0"))
  }
  rownames(impacts) <- NULL
  attr(impacts, "kind") <- kind
  impacts
}

# The optional outcome or units of an impact table: one text, or NULL when
# missing, NA or empty.
meta_text <- function(x, arg) {
  if (is.null(x)) return(NULL)
  if (!is.atomic(x) || length(x) > 1L) {
    dc_stop("input", sprintf("`%s` must be one piece of text (one %s per impact table).", arg,
                     if (arg == "units") "unit" else arg))
  }
  if (!length(x) || is.na(x)) return(NULL)
  x <- trimws(as.character(x))
  if (nzchar(x)) x else NULL
}

# The outcome and units of an impact table (`label` is the attribute of
# objects made by earlier versions).
impact_meta <- function(imp) {
  list(outcome = attr(imp, "outcome") %||% attr(imp, "label"), units = attr(imp, "units"))
}

# Columns and arguments of earlier versions that are no longer used.
unused_inputs <- c("label", "time_horizon", "reference_population", "source")

# Drop arguments of earlier versions that are no longer used, with a message
# (the value is ignored), and return the other arguments.
unused_args <- function(dots, unused = unused_inputs) {
  nm <- names(dots) %||% rep("", length(dots))
  hit <- nm %in% unused
  for (h in nm[hit]) dc_note(sprintf("Argument `%s` is not used; put free text in `note`.", h))
  dots[!hit]
}

# Row numbers of an association or impact table: rows without a valid
# number (a whole number of 1 or more), or with the number of an earlier row
# (e.g. tables joined with rbind()), get the next free numbers.
number_rows <- function(tab) {
  v <- suppressWarnings(as.numeric(tab[["row"]] %||% rep(NA_real_, nrow(tab))))
  r <- as.integer(ifelse(is.finite(v) & v >= 1 & v == round(v), v, NA_real_))
  bad <- is.na(r) | duplicated(r)
  if (any(bad)) r[bad] <- max(c(0L, r[!bad])) + seq_len(sum(bad))
  tab$row <- r
  rownames(tab) <- NULL
  tab
}

# Arguments of earlier versions, passed through `...`: stop with what to do
# instead.
old_args <- function(dots, messages) {
  if (!length(dots)) return(invisible(TRUE))
  nm <- names(dots) %||% rep("", length(dots))
  hit <- intersect(nm, names(messages))
  if (length(hit)) dc_stop("unsupported", messages[[hit[1]]])
  bad <- nm[nzchar(nm)]
  if (length(bad)) dc_stop("input", sprintf("Unknown argument%s: %s.", if (length(bad) > 1L) "s" else "", paste(bad, collapse = ", ")))
  dc_stop("input", "Unexpected unnamed argument.")
}

clean_na <- function(x) {
  x <- trimws(as.character(x))
  x[!is.na(x) & !nzchar(x)] <- NA_character_
  x
}

# Check the distributions of a model: a named list of dc_dist objects whose
# keys match the model's inputs. Returns the list with canonical keys.
check_distributions <- function(d, model) {
  if (is.null(d) || !length(d)) return(NULL)
  if (!is.list(d) || is.null(names(d)) || any(!nzchar(names(d))) ||
      !all(vapply(d, inherits, logical(1), "dc_dist"))) {
    dc_stop("input", "`distributions` must be a named list of distributions (see ?distributions).")
  }
  if (anyDuplicated(names(d))) {
    dc_stop("input", sprintf("`distributions` names an input more than once: %s.",
                     paste(unique(names(d)[duplicated(names(d))]), collapse = ", ")))
  }
  out <- list()
  for (k in names(d)) {
    ck <- canonical_key(k, model)
    if (!is.null(out[[ck]])) dc_stop("input", sprintf("The input '%s' is given more than once in `distributions`.", k))
    out[[ck]] <- d[[k]]
  }
  out
}

# Canonical form of an input key, checked against the model:
# "prob:<condition>", "associations:<row>", "impacts:<row>". Accepted aliases:
# "assoc:<d1>:<d2>" (the crude pair row of d1 and d2), "impact:<id>" (the row
# whose condition is <id>), "inter:<d1>:<d2>" (the row of the combination
# adjusted for all) and "three:<d1>:<d2>:<d3>" (the OR_ratio row of the
# triple), each when exactly one row matches.
canonical_key <- function(key, model) {
  parts <- strsplit(key, ":", fixed = TRUE)[[1]]
  type <- parts[1]
  ids <- model$conditions$condition
  bad <- function(why) dc_stop("input", sprintf("Input '%s': %s.", key, why))
  by_row <- function(tab, what) {
    if (length(parts) != 2L) bad(sprintf("use '%s:<row>'", type))
    if (is.null(tab) || !nrow(tab)) bad(sprintf("the model has no %s", what))
    r <- suppressWarnings(as.integer(parts[2]))
    if (is.na(r) || !(r %in% tab$row)) bad(sprintf("no %s row %s", what, parts[2]))
    paste0(type, ":", r)
  }
  one <- function(hit, tab, what) {
    if (!sum(hit)) bad(sprintf("no %s row matches", what))
    if (sum(hit) > 1L) {
      bad(sprintf("%d %s rows match (rows %s); name one by its row, e.g. '%s:%d'", sum(hit), what,
                  paste(tab$row[hit], collapse = ", "), if (what == "impact") "impacts" else "associations",
                  tab$row[hit][1]))
    }
    tab$row[hit]
  }
  switch(type,
    prob = {
      if (length(parts) != 2L || !(parts[2] %in% ids)) bad("unknown condition")
      key
    },
    associations = by_row(model$associations, "association"),
    impacts = by_row(model$impacts, "impact"),
    assoc = {
      if (length(parts) != 3L) bad("use 'assoc:<d1>:<d2>'")
      paste0("associations:", one(pair_row_hits(model$associations, parts[2], parts[3], model$conditions$condition),
                                  model$associations, "association"))
    },
    impact = {
      if (length(parts) != 2L) bad("use 'impact:<condition>'")
      im <- model$impacts
      if (is.null(im)) bad("the model has no impacts")
      paste0("impacts:", one(same_set(im$condition, parts[2]), im, "impact"))
    },
    inter = {
      if (length(parts) < 3L) bad("use 'inter:<d1>:<d2>'")
      im <- model$impacts
      if (is.null(im)) bad("the model has no impacts")
      hit <- same_set(im$condition, paste(parts[-1], collapse = ";")) & is_all(im$adjusted_for) & is.na(im$among)
      paste0("impacts:", one(hit, im, "impact"))
    },
    three = {
      if (length(parts) != 4L) bad("use 'three:<d1>:<d2>:<d3>'")
      a <- model$associations
      if (is.null(a)) bad("the model has no associations")
      hit <- a$measure == "OR_ratio" & vapply(seq_len(nrow(a)), function(r) {
        setequal(c(a$condition[r], a$associated_with[r], sub("^no\\s+", "", a$among[r])), parts[2:4])
      }, logical(1))
      paste0("associations:", one(hit, a, "association"))
    },
    bad("unknown input type (use prob:, associations:, impacts:, assoc:, impact:, inter: or three:)")
  )
}

# Rows of an association table that are the crude pair row of d1 and d2.
# With the model's condition ids, a row adjusted only for factors outside the
# model (or for its own conditions) counts as crude, as in the model.
pair_row_hits <- function(a, d1, d2, ids = NULL) {
  if (is.null(a) || !nrow(a)) return(logical(0))
  adjusted <- vapply(a$adjusted_for, function(x) {
    x <- split_ids(x)
    if (!length(x)) return(FALSE)
    if (any(is_all(x)) || is.null(ids)) return(TRUE)
    any(x %in% setdiff(ids, c(d1, d2)))
  }, logical(1), USE.NAMES = FALSE)
  simple <- is.na(a$among) & !adjusted &
    a$measure %in% c("OR", "RR", "RD", "phi", "prevalence") & !is.na(a$associated_with) &
    !grepl(";", a$condition, fixed = TRUE) & !grepl(";", a$associated_with, fixed = TRUE)
  simple & ((trimws(a$condition) == d1 & trimws(a$associated_with) == d2) |
              (trimws(a$condition) == d2 & trimws(a$associated_with) == d1))
}

# Do the entries of x name the same set of ids as `target` ("a;b" = "b;a")?
same_set <- function(x, target) {
  t <- sort(split_ids(target))
  vapply(x, function(v) identical(sort(split_ids(v)), t), logical(1), USE.NAMES = FALSE)
}

is_all <- function(x) !is.na(x) & tolower(trimws(x)) == "all"

check_population <- function(x) {
  if (!inherits(x, "dc_population")) {
    dc_stop("input", "Expected a dc_population() or dc_model() object.")
  }
  invisible(x)
}

check_model <- function(model) {
  if (!inherits(model, "dc_model")) dc_stop("input", "`model` must be created with dc_model().")
  invisible(model)
}
