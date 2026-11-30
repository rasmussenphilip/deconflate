#' deconflate: adjusting impact estimates for co-occurring conditions
#'
#' Single-condition impact estimates (e.g. the milk-yield reduction in cows with
#' lameness compared with cows without) are conflated with the impacts of
#' associated conditions, which are more (or less) common among affected
#' units. Summing such estimates double counts. `deconflate` adjusts the
#' estimates so that they can be aggregated.
#'
#' Nothing in the model is specific to disease or health: a condition is
#' anything a unit (an animal, person, herd or farm) has or has not, and that can
#' co-occur with the others, such as a disease, a management practice, a
#' housing system or a trait. Impacts can be losses or gains.
#'
#' @section Workflow:
#' 1. Read the inputs with [dc_read_inputs()]: the conditions, the association
#'    rows and an impact table, or a named list of impact tables for several
#'    outcomes (CSV files with any names, or data frames; see
#'    [dc_template()]). An association row can be about a pair, a
#'    combination or a subgroup, crude or adjusted; an impact row can be
#'    about a condition or a combination (an interaction), within a subgroup,
#'    crude or adjusted; several rows can describe the same thing. Values can
#'    have distributions in their own rows. The same inputs can be built in R
#'    with [dc_conditions()], [dc_associations()], [dc_impacts()] and
#'    [dc_model()]. Several outcomes (e.g. milk yield and culling) are
#'    adjusted together on one population.
#' 2. Adjust the impacts with [deconflate()]. The package has one model: the
#'    maximum-entropy distribution of condition combinations that matches every
#'    association row (pairs that no row mentions are unknown and filled in),
#'    and the impacts and interactions that reproduce every impact row
#'    (exactly, or by weighted least squares when there are more rows than
#'    unknowns). When the pairwise tables give the same answer, they are used
#'    directly. Event impacts (hazard ratios, rate ratios, risk ratios, odds
#'    ratios or risk differences of e.g. culling) use the snapshot hazard
#'    model (recognised from the `measure` column; with the overall risk or the risk of
#'    the condition-free group), which also gives
#'    the risk attributable to condition. When inputs have distributions,
#'    `deconflate()` also reports intervals (`n_draws`).
#' 3. Inspect each condition's contribution ([contribution_table()],
#'    [summary()][summary.dc_result]), in the units of the impacts, and how
#'    well the rows fit together (`$estimates`, `$heterogeneity`). Converting
#'    the results into other quantities (e.g. a productivity gap or a
#'    monetary value) is left to the user.
#' 4. Check joint feasibility with [check_feasibility()].
#' 5. See which inputs matter, entered or not (unknown associations,
#'    interactions), with [sensitivity()] (also without any association
#'    estimates); how often each condition ranks first over the draws in
#'    `$ranks`; where a conclusion (a ranking, a sign, or the loss of a set
#'    of conditions) changes as an input varies with [threshold()]; and how
#'    likely it is over the draws of the other inputs with
#'    [threshold_prob()].
#'
#' See [deconflate()] to get started, and [dc_template()] for a set of
#' input files to copy.
#'
#' @section Conventions:
#' * Additive impacts are in any units, the same within an impact table;
#'   results come back in those units. Event impacts are adjusted to hazard
#'   ratios, and risks are proportions of units over the period.
#' * `E[k, i]` is the excess probability of condition `k` in the group with
#'   condition `i`: `P(k | i) - P(k | not i)`.
#' * Under additive impacts, the crude impact of condition `i` satisfies
#'   `m_raw[i] = m[i] + sum_k E[k, i] * m[k]` exactly.
#'
#' @section Errors, warnings and messages:
#' The errors, warnings and messages that come from the package itself have
#' classes, so code can respond to the kind of problem without parsing the
#' text. Use the class with `tryCatch()` or `withCallingHandlers()`.
#'
#' All errors have class `deconflate_error`, and one more class that tells
#' what went wrong:
#' * `deconflate_invalid_input`: an argument, table, row or value is not
#'   valid (for example a condition that is not in the model, or a negative
#'   standard deviation).
#' * `deconflate_input_problems`: [dc_read_inputs()] found errors in the
#'   input tables. This error is also `deconflate_invalid_input`.
#' * `deconflate_infeasible`: no population can have all the inputs at once.
#' * `deconflate_singular`: the rows do not determine a quantity (an
#'   impact, an interaction or an association).
#' * `deconflate_nonconvergence`: a numerical fit or search did not converge.
#' * `deconflate_unsupported`: the model does not handle this combination of
#'   inputs and options (for example too many conditions for a method).
#' * `deconflate_nonfinite`: a result is not finite.
#'
#' All warnings have class `deconflate_warning`, and one of:
#' `deconflate_sign_change` (an adjusted impact, or hazard ratio, lies on the
#' other side of 0, or 1, from its raw value), `deconflate_nonfinite_warning`
#' (some adjusted impacts are not finite), `deconflate_nonconvergence` (the
#' joint distribution did not converge), `deconflate_incomplete_allocation`
#' (a Shapley allocation left some combinations out) or
#' `deconflate_constraint` (few draws satisfied the constraint of
#' [deconflate()], or the nearest inputs that satisfy it were not found).
#'
#' Messages have class `deconflate_message`. The notes from
#' [dc_read_inputs()] are also `deconflate_input_notes`.
#'
#' Many errors and warnings also carry the inputs they concern; see
#' [deconflate()], section "Fields of errors and warnings".
#'
#' @references
#' Rasmussen P, Shaw APM, Munoz V, Bruce M, Torgerson PR (2022). Estimating the
#' burden of multiple endemic diseases and health conditions using Bayes'
#' Theorem: a conditional probability model applied to UK dairy cattle.
#' Preventive Veterinary Medicine 203:105617. \doi{10.1016/j.prevetmed.2022.105617}.
#' Corrigendum: Preventive Veterinary Medicine 210:105795 (2023),
#' \doi{10.1016/j.prevetmed.2022.105795}.
#'
#' Rasmussen P, Barkema HW, Osei PP, Taylor J, Shaw AP, Conrady B, Chaters G,
#' Munoz V, Hall DC, Apenteng OO, Rushton J, Torgerson PR (2024). Global
#' losses due to dairy cattle diseases: a comorbidity-adjusted economic
#' analysis. Journal of Dairy Science 107:6945-6970.
#' \doi{10.3168/jds.2023-24626}.
#'
#' @keywords internal
"_PACKAGE"
