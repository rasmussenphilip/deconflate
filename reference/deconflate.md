# Adjust raw impact estimates for co-occurring conditions

Raw impact estimates (comparisons of groups with and without a
condition) are conflations of the condition's own impact and the impacts
of associated conditions. `deconflate()` removes the part of each
estimate that belongs to other conditions: additive impacts (the
default; on an additive, multiplicative or logit scale), or event
impacts (a table with a `measure` column), for one impact table or
several on one population. When inputs have distributions, it also runs
draws (`n_draws`) and reports intervals.

## Usage

``` r
deconflate(model, ...)

# S3 method for class 'dc_model'
deconflate(
  model,
  overall_risk = NULL,
  n_draws = 1000,
  seed = NULL,
  sampling = c("random", "lhs"),
  lhs_replicates = 10L,
  pool = c("random", "fixed"),
  joint = NULL,
  warn = TRUE,
  diagnose = FALSE,
  baseline_risk = NULL,
  groups = NULL,
  overall_mean = NULL,
  baseline_mean = NULL,
  unknown_interactions = "zero",
  unknown_associations = "fitted",
  unknown_triples = FALSE,
  constraint = NULL,
  max_draws = NULL,
  cores = NULL,
  ...
)

# S3 method for class 'dc_outcomes_model'
deconflate(
  model,
  overall_risk = NULL,
  n_draws = 1000,
  seed = NULL,
  sampling = c("random", "lhs"),
  lhs_replicates = 10L,
  pool = c("random", "fixed"),
  joint = NULL,
  warn = TRUE,
  diagnose = FALSE,
  baseline_risk = NULL,
  groups = NULL,
  overall_mean = NULL,
  baseline_mean = NULL,
  unknown_interactions = "zero",
  unknown_associations = "fitted",
  unknown_triples = FALSE,
  constraint = NULL,
  max_draws = NULL,
  cores = NULL,
  ...
)
```

## Arguments

- model:

  A
  [`dc_model()`](https://rasmussenphilip.github.io/deconflate/reference/dc_model.md)
  (e.g. from
  [`dc_read_inputs()`](https://rasmussenphilip.github.io/deconflate/reference/dc_read_inputs.md))
  with at least one association, or a model with several impact tables
  (see the section "Several impact tables").

- ...:

  Passed to
  [`fit_joint()`](https://rasmussenphilip.github.io/deconflate/reference/fit_joint.md)
  (e.g. `backend = "sampled"`). With more than 20 conditions the sampled
  backend is used.

- overall_risk:

  For event impacts (an impact table with a `measure` column; this or
  `baseline_risk` is required): the overall risk of the event in the
  population over the period, as a proportion (e.g. `0.25`), or a
  distribution (e.g. `dist_beta(250, 750)`). With several impact tables:
  a named list, one entry per event outcome (e.g.
  `list(culling = 0.25)`).

- n_draws:

  Number of draws for the uncertainty (default 1000; 0 for point
  estimates only; otherwise at least 2). Used only when some input has a
  distribution.

- seed:

  Optional random seed for the draws and for a sampled joint
  distribution (one is chosen and stored in the result otherwise).

- sampling:

  `"random"` (default) or `"lhs"` (Latin hypercube, in `lhs_replicates`
  independent blocks; the Monte Carlo error is then estimated from the
  block means).

- lhs_replicates:

  Number of Latin hypercube blocks (at least 2; at most `n_draws / 2`
  are used).

- pool:

  `"random"` (default) or `"fixed"`: how several association rows, or
  several impact rows, about the same quantity are pooled.

- joint:

  Optional
  [`fit_joint()`](https://rasmussenphilip.github.io/deconflate/reference/fit_joint.md)
  result. It is checked against the model (conditions, probabilities and
  association rows).

- warn:

  Logical: warn when adjusted impacts change sign or are not finite?

- diagnose:

  Logical (default `FALSE`): show which inputs drive problematic
  adjusted impacts, and which rows disagree with other rows
  (`$problems`, printed with the result; see the section "Checking the
  inputs"). It reruns the central estimate many times (twice per input
  with a distribution, a few times per input without one).

- baseline_risk:

  For event impacts, instead of `overall_risk`: the risk of the event in
  the condition-free group over the period, as a proportion or a
  distribution. The overall risk then follows from the model. With
  several impact tables: a named list by outcome, as for `overall_risk`.

- groups:

  Optional groups of conditions to report together, as a named list of
  condition ids, e.g.
  `list(ketosis = c("SCK", "CK"), mastitis = c("SCM", "CM"))` for
  subclinical and clinical forms. The conditions stay separate in the
  model; a group's contribution is the sum of its conditions'
  contributions (an interaction between two conditions of a group is
  counted wholly in the group), with an interval from the sum within
  each draw. A condition can be in one group only, and a group cannot
  have the name of a condition. See the section "Groups of conditions".

- overall_mean, baseline_mean:

  For an impact table on the logit scale (one of the two is required):
  the mean outcome in the whole population, or in the condition-free
  group, within the table's bounds; a number or a distribution (see
  "Non-linear scales"). With several impact tables: a named list by
  outcome (e.g. `overall_mean = list(welfare = 70)`).

- unknown_interactions:

  How interactions without a combination row are treated (see "Unknown
  interactions and associations"): `"zero"` (default: no interaction),
  `"pooled"` (drawn around zero with a spread from the estimated
  interactions) or a number (that spread, `tau`).

- unknown_associations:

  How pairs without an association row are treated: `"fitted"` (default:
  filled in by the joint fit), `"pooled"` (drawn from the odds ratios of
  the pairs with rows) or a distribution of the odds ratio (e.g.
  `dist_lognormal(log(1.5), 0.5)`).

- unknown_triples:

  With `unknown_interactions`: also draw the interactions of three
  conditions without a combination row (default `FALSE`: pairs only).

- constraint:

  `NULL` (default: none), `"nonnegative"`, `"nonpositive"`, `"raw_sign"`
  or a
  [`dc_constraint()`](https://rasmussenphilip.github.io/deconflate/reference/dc_constraint.md):
  the side of no effect on which each adjusted impact must lie (see the
  section "Constraint on the sign of the adjusted impacts").

- max_draws:

  With `constraint`: the most draws tried to keep `n_draws` that satisfy
  it (default `20 * n_draws`).

- cores:

  How many processor cores to use for the draws and the search for the
  nearest inputs: a whole number, or `"auto"` (all cores but one).
  Default `getOption("deconflate.cores", 1)`, i.e. one core unless set,
  e.g. `options(deconflate.cores = 8)`. See "Parallel runs".

## Value

For additive impacts, a `dc_result` with elements:

- `adjusted`: one row per condition and per interaction: the raw value
  (of its row, when it has exactly one), the adjusted value, the
  relative change and the number of rows (with draws, also `lower`,
  `upper`, `mean`, `median`, `q25` and `q75`; see "Uncertainty");

- `totals`: the raw aggregate (`raw_total`: the conditions unrelated;
  see "Raw and adjusted totals"), the adjusted aggregate and its
  interaction part (with draws, also `adjusted_total_lower`, `_upper`,
  `_mean`, `_median`, `_q25` and `_q75`);

- `contributions`: per condition, its `contribution` to the aggregate
  (Shapley value), split into `main` and `interaction` parts, its
  `share` (with draws, also `lower`, `upper`, `mean`, `median`, `q25`
  and `q75`), and its `raw_contribution` (the same with the conditions
  unrelated: they add up to the raw total);

- `estimates`: every input row (impacts and associations) with its
  value, fitted value and standardised residual (and, for impact rows,
  the SD used as weight; 0 for an exact row);

- `heterogeneity`: pooled association rows and the fit of the impact
  rows (Q, df, p, I^2, tau^2), or `NULL`;

- `diagnostics`: the computation used (`"full model"` or
  `"pairwise shortcut"`), reconstruction residual, rank and condition
  number of the row equations, sign changes and the feasibility check;

- `unknown_pairs`: pairs that no row mentions and the odds ratios the
  fit gave them;

- `draws`: the uncertainty (summary, accepted draws, rejections, seed),
  or `NULL`;

- `ranks`: with draws, how often each condition ranks 1st, 2nd, ... by
  its contribution (`rank_1`, `rank_2`, ...), and its mean rank;

- `groups`: with `groups`, one row per group and per condition not in a
  group (the rows add up to the sum of all contributions): `group`,
  `conditions`, `raw_contribution`, `contribution`, `lower`, `upper`,
  `mean`, `median`, `q25`, `q75` (from the draws, else `NA`), `main`,
  `interaction` and `share`; `group_ranks`: with draws, as `ranks`, for
  these rows;

- `constraint` and `unconstrained`: with `constraint`, the targets, the
  nearest inputs (`nearest`, see
  [`dc_nearest_inputs()`](https://rasmussenphilip.github.io/deconflate/reference/dc_nearest_inputs.md)),
  their values (`inputs`) and the draws kept (`draws`); and `adjusted`,
  `contributions`, `totals` (or `attributable`) at the entered inputs;

- `problems`: with `diagnose = TRUE`, a `dc_diagnosis` object: `flagged`
  (every condition with impact rows: raw, adjusted, the criterion and
  whether it is flagged), `inputs` (inputs with a distribution: effect
  per SD and SD needed, for each flagged condition; `listed` marks those
  printed), `thresholds` (inputs without a distribution),
  `no_single_fix`, `disagreeing` and `settings`;

- `notes`, `conflation` (the row equations), `joint_pairs` (matrix of
  `P(j and k)`), `model`, `joint`, `method`, `outcome`, `units` and
  `settings` (what
  [`sensitivity()`](https://rasmussenphilip.github.io/deconflate/reference/sensitivity.md)
  and
  [`threshold()`](https://rasmussenphilip.github.io/deconflate/reference/threshold.md)
  need to rerun the model).

On a non-linear scale (see "Non-linear scales"), also a `dc_result`:
`adjusted` gives each condition's loss alone (% lost or points lost)
with its `ratio` (multiplicative) or `odds_ratio` (logit); `scale`,
`theta` (the terms on the model's scale), `level` (logit: bounds,
overall and condition-free mean) and `conflation` (the local row
equations).

For event impacts, a `dc_event_result` with `adjusted` (adjusted hazard
ratios of conditions and interactions, the change from the raw estimate,
and the risk-scale results `risk_alone`, `rr_alone`, `rd_alone` and
`or_alone`), `contributions` (as for additive impacts: each condition's
share of the attributable risk, Shapley allocation, with its `main` and
`interaction` parts and its `raw_contribution`, the conditions
unrelated), `attributable` (`summary`: overall, condition-free, raw and
adjusted attributable risk and the attributable fraction, with draws
also `attributable_lower`, `_upper`, `_mean`, `_median`, `_q25` and
`_q75`; `baseline_hazard`), `conflation` (the local row equations),
`estimates`, `heterogeneity`, `diagnostics`, `unknown_pairs`, `draws`,
`ranks` (by share of the attributable risk), `groups` and `group_ranks`
(with `groups`), `problems` (with `diagnose = TRUE`), `notes`, `joint`,
`model`, `method`, `outcome`, `units`, `overall_risk`, `risk_given`
(`"overall"` or `"baseline"`) and `settings`. Risks are proportions of
units with the event during the period.

## The model

The package has one model. The joint distribution of condition
combinations is the maximum-entropy distribution that matches the
condition probabilities and every association row
([`fit_joint()`](https://rasmussenphilip.github.io/deconflate/reference/fit_joint.md));
pairs that no row mentions are unknown and are filled in by the fit
(listed in `$unknown_pairs`). Every impact row is then an equation in
the unknown impacts: an impact for each condition and an interaction for
each combination that appears in the impact table (see
[`dc_impacts()`](https://rasmussenphilip.github.io/deconflate/reference/dc_impacts.md)
for what each row means).

When the impacts are additive and the inputs are only crude pair
associations (one for every pair) and impact rows about single
conditions, the pairwise 2x2 tables give exactly the same answer (the
simultaneous solution of Rasmussen et al. 2022, eq. 14, generalised to
adjusted estimates), so the package uses them ("pairwise shortcut",
recorded in the result), and fits the joint distribution once to confirm
that the associations can hold together (up to 20 conditions). The draws
then use the shortcut too.

## Additive impacts

With impacts `b` and interactions `delta`, the outcome of a unit with
condition combination `c` is
`y(c) = sum_d b_d c_d + sum_T delta_T all_T(c)`. Each impact row is a
linear function of `b` and `delta`: for a crude row, the difference in
mean outcome between the group with all the row's conditions and the
group with none of them (within `among`); for an adjusted row, a
regression coefficient. Results are in the units of the impacts.

The expected aggregate impact per unit is
`sum_d p_d b_d + sum_T P(T) delta_T`. Each condition's contribution is
its own term plus an equal share of each interaction it is part of (the
closed-form Shapley value); contributions add up to the aggregate.
Shares are `NA` when the aggregate is zero.

## Several rows per item

Impact rows are fitted together: with one row per unknown the equations
are solved exactly; with more rows, by weighted least squares with
weights 1/SD^2 (SDs from each row's distribution; a row without a
distribution is exact and is reproduced exactly). The result reports
each row's fitted value and standardised residual (`$estimates`) and the
heterogeneity statistic Q (`$heterogeneity`). Two exact rows that
contradict each other are an error. Impact rows that describe the same
quantity (the same condition or combination, subgroup, adjustment set
and measure, e.g. several studies of one crude impact) are pooled like
association rows: with random effects (DerSimonian-Laird) by default,
their between-study variance tau^2 is added to each row's variance, so
that the fit gives them their random-effects mean; `pool = "fixed"`
leaves the weights at 1/SD^2. Each group's pooled value, Q, I^2 and
tau^2 are in `$heterogeneity`.

Association rows that describe the same quantity are pooled on the log
odds ratio scale of their 2x2 table (the logit of a prevalence, the log
of an `OR_ratio`, or, for rows of different kinds about the same
quantity, the logit of its probability), inverse-variance weighted, with
random effects (DerSimonian-Laird) by default and `pool = "fixed"` as an
option; Q, I^2 and tau^2 are in `$heterogeneity`. A row without a
distribution is exact and wins. In the draws, each row is drawn from its
own distribution and pooled with the central weights, and a
between-study term keeps the pooled variance at its random-effects
value.

## Event impacts

When the impact table has a `measure` column, it holds event impacts
(hazard ratios, rate ratios, risk ratios, odds ratios or risk
differences; see
[`dc_impacts()`](https://rasmussenphilip.github.io/deconflate/reference/dc_impacts.md)),
which are adjusted with the snapshot hazard model. Within the period of
the overall risk, a unit with condition combination `c` has a constant
hazard `h0 * exp(sum_d beta_d c_d + sum_T gamma_T all_T(c))`, so its
risk over the period is `R(c) = 1 - exp(-h0 * exp(...))`; `h0` is set so
that the population risk equals `overall_risk`, or so that the risk of
the condition-free group equals `baseline_risk` (give one of the two).
The `beta`s and `gamma`s (interactions on the log-hazard scale) are
solved so that each raw estimate is reproduced: a hazard or rate ratio
by the ratio of the average hazard multipliers of the two groups the row
compares; a risk ratio, odds ratio or risk difference by those of their
average risks; crude, or within strata of the row's adjustment set
(combined with Mantel-Haenszel-type weights). The adjusted hazard ratios
`exp(beta)` are each condition's own hazard multiplier. For each
condition (and combination), `$adjusted` also gives the risk of the
group with only that condition (`risk_alone`) and its risk ratio, risk
difference and odds ratio against the condition-free group (`rr_alone`,
`rd_alone`, `or_alone`): the adjusted result on the scale of risk-based
estimates. `change` compares the adjusted result with the raw estimate
on the raw estimate's own measure. The risk attributable to condition is
the overall risk minus the condition-free risk `1 - exp(-h0)`, allocated
to conditions by Shapley values over condition combinations (cell by
cell) and split, as for additive impacts, into each condition's own part
and its share of the interactions. `$conflation$A` holds the row
equations at the adjusted values: how each row's value (on its measure's
scale) changes with each log hazard multiplier (a local version of the
additive row equations; for crude hazard-ratio rows at hazard ratios of
1, they equal the additive ones).

What the snapshot model is not: a Cox hazard ratio estimated over
follow-up is not, in general, the snapshot ratio, because units with
high hazards leave first and the mixture of condition combinations among
survivors changes. The model is exact for its own comparisons and a
reasonable approximation when follow-up is short relative to the hazards
or the conditions are rare. Risk-based estimates (risk ratios, odds
ratios, risk differences) must refer to the same period as the overall
or baseline risk.

## Impacts that are already de-conflated

A study that reports an impact adjusted for every other condition of the
model (e.g. a regression that includes them all) gives a de-conflated
impact: enter it with `adjusted_for = "all"` (or a list of every other
condition), mixed freely with crude rows. When every row is like that
(additive, about one condition, without a subgroup) and there are no
interaction rows, the results do not depend on the associations, so
`deconflate()` runs without association estimates (with a note): the
adjusted impacts are the entered values, and the aggregate is
`sum(p * impact)`. Otherwise (crude or partly adjusted rows, interaction
or subgroup rows, event impacts) association estimates are needed.

## Non-linear scales

An additive impact table can state how the conditions combine
([`dc_impacts()`](https://rasmussenphilip.github.io/deconflate/reference/dc_impacts.md),
`scale`;
[`dc_read_inputs()`](https://rasmussenphilip.github.io/deconflate/reference/dc_read_inputs.md)
by table):

- `"multiplicative"`: losses multiply. A unit with condition combination
  `c` has outcome `Y0 * exp(eta(c))`,
  `eta(c) = sum_d theta_d c_d + sum_T theta_T all_T(c)`, so two 10%
  losses give 19% ("the same milk cannot be lost twice"). Values are %
  of the outcome lost: a crude row is `100 * (1 - ratio)` of the mean
  outcomes of the groups it compares; an adjusted row compares them
  within strata of its adjustment set, combined with
  Mantel-Haenszel-type weights (as adjusted risk ratios of event
  impacts); adjusted for `"all"`, it is the condition's own loss. `Y0`
  cancels. `$adjusted` gives each condition's loss alone
  (`100 * (1 - exp(theta))`) and its `ratio`; the aggregate is the % of
  the condition-free outcome lost on average, `100 * (1 - E[exp(eta)])`.

- `"logit"`: an outcome with `bounds` `lo` and `hi` (e.g. a 0-100
  score), `Y(c) = lo + (hi - lo) * plogis(alpha + eta(c))`; `alpha` is
  set so that the population mean equals `overall_mean`, or the
  condition-free mean equals `baseline_mean` (give one of the two, as
  the risk of event impacts). Values are points lost (a row: the mean
  outcome of the group without its conditions minus that of the group
  with them; adjusted within strata, as adjusted risk differences).
  `$adjusted` gives each condition's points lost alone (from the
  condition-free mean) and its `odds_ratio` on the bounded scale; the
  aggregate is the condition-free mean minus the population mean
  (`$level`).

The rows are solved by Newton's method (as for event impacts), with
weighted least squares when rows outnumber the unknowns; contributions
are Shapley values over condition combinations (cell by cell), split
into each condition's own part and its share of the interactions. An
interaction measures departure from the scale: on the multiplicative
scale a combination row adjusted for all is in % lost (0: losses
multiply); on the logit scale interaction rows are entered in points, as
studies report them, while the model's interaction terms are on the
logit scale, so an entered interaction of 0 points is not "no
interaction" near a bound. Interactions that are not entered are zero on
the model's scale. The raw total uses the same scale with the conditions
unrelated. With small losses the multiplicative scale gives nearly the
additive results. In draws, sensitivity and thresholds, the overall or
baseline mean has the input key `"mean"` (`"mean:<outcome>"` with
several impact tables).

## Unknown interactions and associations

Inputs that no row estimates are fixed by default: an interaction
without a combination row is zero, and a pair without an association row
is filled in by the joint fit. Partial pooling gives them instead a
common distribution informed by the inputs that are estimated, so that
their uncertainty enters the intervals. It adds rows to the model, each
with a distribution (study `"pooled (unknown ...)"` in `$estimates`),
which the draws,
[`sensitivity()`](https://rasmussenphilip.github.io/deconflate/reference/sensitivity.md)
(with variance shares) and the threshold tools treat like entered rows;
`$settings$pooling` records what was added.

- `unknown_associations = "pooled"`: each pair without an association
  row gets a crude odds-ratio row, drawn from a lognormal distribution
  with the mean and SD of the log odds ratios of the pairs with a crude
  pair row (at least 3), at the central joint fit. The central estimate
  uses its median, the typical odds ratio of the pairs with rows,
  instead of the joint fit's fill-in, so central results change.

- `unknown_interactions = "pooled"`: each pair (with
  `unknown_triples = TRUE`, also each triple) without a combination term
  gets a row for the combination adjusted for all, at no interaction,
  drawn from `normal(0, (tau * s)^2)`, `s` the smallest absolute
  adjusted impact of its conditions (event impacts: a hazard ratio from
  `lognormal(0, tau)`). `tau` is the root mean square of the estimated
  pairwise interactions, relative to the smaller absolute adjusted
  impact of their conditions (event impacts: their log hazard ratios),
  from at least 3, fixed at its estimate; a number gives `tau` directly.
  The central estimate is unchanged; the intervals widen. Not available
  on the logit scale.

## Raw and adjusted totals

The raw total is the result of the same model with the conditions
unrelated (the same condition values and impact rows, no association
rows): for additive impacts with one crude row per condition, it is
`sum(p * raw)`; for event impacts, the risk attributable to condition
computed from the raw estimates. The difference from the adjusted total
is the double counting removed. Above 20 conditions it is computed only
for additive impacts with single-condition rows without a subgroup
(otherwise `NA`).

## Uncertainty

Inputs with a distribution (the `dist` columns of the input tables, or
`distributions` in
[`dc_model()`](https://rasmussenphilip.github.io/deconflate/reference/dc_model.md);
and `overall_risk` or `baseline_risk` given as a distribution) are drawn
`n_draws` times; each draw is adjusted in the same way as the central
estimate. The central estimate uses the point values (`value`, and the
mean of a risk given as a distribution); the draws give 95% intervals
(2.5% and 97.5% quantiles), means, medians, quartiles, Monte Carlo
standard errors and stability checks (`$draws$summary`). Long runs
report their progress every five minutes in interactive sessions (draws
run and, under a constraint, kept;
`options(deconflate.progress = FALSE)` to silence it). The result's
tables carry them next to the central value: `lower` and `upper` (the
95% interval), `mean`, `median`, `q25` and `q75` (the interquartile
range). The central value is the result at the central inputs (under a
constraint, at the nearest inputs at which it holds): one consistent set
of inputs, so its parts add up. Because the model is not linear, it
generally differs from the mean and the median of the draws; for totals
that are added up further (e.g. losses across conditions or countries),
the mean of the draws is the additive summary. Draws whose values cannot
hold together are rejected and counted (`$draws$rejections`), not
replaced; notes in `$notes` report a high rejection share and limited
Monte Carlo precision. Without distributions, no draws are run.

## Parallel runs

The draws, and the runs of the search for the nearest inputs under a
constraint, do not depend on each other, so with `cores` \> 1 they are
shared out among that many R processes (started with the parallel
package, on any platform, and stopped at the end). The inputs of every
run are drawn in the main process, so the draws are identical, for the
same seed, whatever the number of cores; the nearest inputs agree to the
search's tolerance. The gain is less than the number of cores (starting
the processes, waiting for the slowest run of each batch, cores of
different speeds, lower clock speeds when many cores are busy): on a
14-core laptop, 100 draws ran about 3 times faster on 4 cores and 3.5
times faster on 8. Each process holds its own copy of the model, so
memory use grows with `cores`. Runs with fewer than 50 draws stay on one
core. The processes load the installed deconflate, so after changing the
package, install it before running in parallel; if they cannot load it,
the run continues on one core with a message.

## Diagnosing the inputs

An adjusted impact on the other side of zero from its raw impact (for
event impacts, of 1), or one that has shrunk by more than 90%, usually
means that the inputs contradict each other under the model: a raw
impact smaller than what the associated conditions alone account for, an
association or prevalence that is too strong, or estimates that measure
different things (e.g. "condition alone vs free of every condition"
entered as a crude comparison). With `diagnose = TRUE`, `$problems`
shows which inputs drive such flagged impacts:

- for each input with a distribution, the change in each flagged impact
  when the input moves up by one SD (a shift of 1 in its normal score,
  `qnorm(F(x))`), and the shift that alone would remove the flag, when
  it is within 3 SD (from the local slope);

- for each input without a distribution, the value at which the flag
  disappears, searched from a quarter to three times its value (for RD
  and phi, within 0.5 of it); for additive impact rows it is solved
  exactly, and always shown for the flagged condition's own rows.

The flag disappears when the adjusted impact reaches 10% of the raw
impact as entered (on the log scale for ratios; for risk difference
rows, when it crosses to the raw impact's side). The raw impact is the
one in `$adjusted` (also used by the sign-change warnings): a
condition's row, or with several rows about the same quantity their
pooled value (random effects by default); when its rows describe
different quantities (e.g. a crude and an adjusted row), the pooled
value of its crude rows; conditions without one are not checked.
Thresholds outside a quarter to three times the value (shown only for a
condition's own rows) are marked, and do not count as a fix. The listed
inputs are those that alone remove a flag within 3 SD, and the four with
the largest effect on each flagged impact. Association pooling is fixed
at the central estimate, as in the draws.

A separate table lists rows that disagree with other rows for the same
quantity (standardised residual of 2 or more), with the adjusted impact
that changes most and the total (`total_before`, `total_after`) without
each row.

The check describes the central estimate; it does not change the
results. A flagged input is worth checking, not necessarily wrong.

## Constraint on the sign of the adjusted impacts

When the direction of each condition's effect is known, the `constraint`
requires every single-condition adjusted impact to be on that side of no
effect, or at it:

- `"nonnegative"`: 0 or more (event impacts: an adjusted hazard ratio of
  1 or more), e.g. losses entered as positive values (yield lost, days
  added, culling): no condition improves the outcome;

- `"nonpositive"`: 0 or less (a hazard ratio of 1 or less), e.g.
  protective factors on the same scale;

- `"raw_sign"`: the side of each condition's own raw estimate, when the
  direction is not stated (the data set it, condition by condition).

[`dc_constraint()`](https://rasmussenphilip.github.io/deconflate/reference/dc_constraint.md)
sets the sign by outcome and by condition (e.g. losses for the
conditions and a protective vaccine in one model), and exempts
conditions. Interactions are not constrained.

- **Central result:** the result at the nearest inputs that satisfy the
  constraint: the inputs closest to the entered values, each measured in
  SDs of its own uncertainty (its normal score, as in the draws and the
  diagnosis), with every outcome together. A condition whose evidence is
  consistent with no effect is then exactly at no effect. Inputs without
  a distribution do not move. The raw values, `$estimates` and
  `$heterogeneity` describe the entered inputs; the result at the
  entered inputs is kept in `$unconstrained`.
  [`dc_nearest_inputs()`](https://rasmussenphilip.github.io/deconflate/reference/dc_nearest_inputs.md)
  shows which inputs move, and how far: shifts within about 1 SD mean
  that the adjusted impacts on the wrong side are within the uncertainty
  of the inputs; shifts of 2 SD or more, that the inputs conflict with
  the constraint. When no inputs within reach satisfy it (typically
  because an input that must move has no distribution), the central
  result stays at the entered inputs, with a warning, and
  [`dc_nearest_inputs()`](https://rasmussenphilip.github.io/deconflate/reference/dc_nearest_inputs.md)
  lists the single inputs (with or without a distribution) that would
  satisfy it on their own, e.g. the odds ratio or hazard ratio needed.

- **Draws:** draws of the inputs' distributions conditional on the
  constraint (for every outcome), made in one of two ways
  (`dc_constraint(draws = )`):

  - `"rejection"`: ordinary draws, of which only those that satisfy the
    constraint are kept, in batches of `n_draws` until `n_draws` are
    kept or `max_draws` (default `20 * n_draws`) have been tried;

  - `"targeted"`: when several constrained impacts each often fall on
    the wrong side, few ordinary draws satisfy them all at once, and
    rejection would need too many runs. Near the nearest inputs the
    constrained impacts are close to linear in the inputs' normal
    scores; under that approximation the inputs under the constraint
    follow a truncated normal distribution, which is sampled directly (a
    Gibbs sampler in as many dimensions as there are constrained
    impacts, with no runs of the model). Every draw is then run on the
    full model and kept only if the constraint holds there. The true
    region where the constraint holds can reach beyond the linearised
    limits, so the draws are proposed from several regions, the limits
    widened by `margin` SDs of each constrained impact (default 0.1,
    0.25 and 0.5; 70% of the draws from the narrowest), and the kept
    draws carry importance weights (`$draws$weights`; the balance
    heuristic of multiple importance sampling). The results are then the
    input distributions given the constraint, whatever the margins, for
    every part of that region within the widest margin; the margins only
    change how many runs are needed. Means, quantiles, ranks and
    variance shares are weighted. Targeted draws stop as soon as
    `n_draws` are kept.

  `"auto"` (the default) uses rejection when at least 20% of ordinary
  draws are expected to satisfy the constraint (under the
  linearisation), else targeted draws. `$constraint$draws` gives the
  method, the expected share, the share kept and how often each
  condition broke the constraint, and for targeted draws
  (`$constraint$draws$targeted`) the margins, the draws proposed and
  kept from each region, the share of the weight in each (the part of
  the region where the constraint holds that lies beyond each margin)
  and the effective number of draws (`ess`). A warning (class
  `deconflate_constraint`) follows when few draws are kept, when the
  widest region carries more than 5% of the weight (the region where the
  constraint holds may reach beyond it), or when the effective number of
  draws is below half of those kept.

The constraint is an assumption added to the evidence; report it, with
the nearest inputs and the share of draws kept.
[`sensitivity()`](https://rasmussenphilip.github.io/deconflate/reference/sensitivity.md),
[`threshold()`](https://rasmussenphilip.github.io/deconflate/reference/threshold.md)
and
[`threshold_prob()`](https://rasmussenphilip.github.io/deconflate/reference/threshold_prob.md)
rerun the model without it.

## Fields of errors and warnings

The classes of the package's errors and warnings are listed in
[deconflate-package](https://rasmussenphilip.github.io/deconflate/reference/deconflate-package.md).
When a problem concerns particular inputs, the error or warning object
names them, so a program can find them without reading the message:

- `table` with `row` or `rows`: which input rows the problem is in.
  Exact impact rows that cannot all hold also give `residuals`, largest
  first.

- `terms`: the conditions or interactions concerned, for example terms
  the impact rows leave undetermined (`deconflate_singular`) or terms
  whose adjusted impact changes sign (warning `deconflate_sign_change`).

- `triples`: when the crude pair rows cannot all hold
  (`deconflate_infeasible`), the sets of three conditions that conflict;
  [`check_feasibility()`](https://rasmussenphilip.github.io/deconflate/reference/check_feasibility.md)
  gives the same.

- `residual`: for `deconflate_nonconvergence`, the distance from
  convergence when the fit stopped.

## Several impact tables

One call can adjust several outcomes of the same conditions (e.g. milk
yield, fertility and culling): give `impacts` as a named list of tables
to
[`dc_read_inputs()`](https://rasmussenphilip.github.io/deconflate/reference/dc_read_inputs.md)
or
[`dc_model()`](https://rasmussenphilip.github.io/deconflate/reference/dc_model.md).
The joint distribution of the conditions is fitted once, centrally and
in every draw, and every outcome is adjusted on it, so draw `k` of every
outcome comes from the same drawn prevalences and associations. Each
outcome's central result is the same as a separate call with its table;
the draws are what is shared: anything combining outcomes (a weighted
sum, or a condition ranking first for two outcomes) can be computed draw
by draw from
[`outcome_draws()`](https://rasmussenphilip.github.io/deconflate/reference/outcome_draws.md).

- Event outcomes are recognised from the `measure` column of their
  table; each needs `overall_risk` or `baseline_risk`, given by outcome.

- The draws cover the population's inputs once and each outcome's impact
  rows (keys `"impacts:<outcome>:<row>"`) and risk (`"risk:<outcome>"`);
  impact uncertainty is independent between outcomes. A draw that fails
  for any outcome is rejected for all (`$draws$rejections` has an
  `outcome` column).

- The result (class `dc_outcomes`) has `results` (one ordinary result
  per outcome, with its intervals from the shared draws: print, summary,
  plots, groups and the diagnosis work on each), `table` (the
  [`contribution_table()`](https://rasmussenphilip.github.io/deconflate/reference/contribution_table.md)
  of every outcome, with `outcome` and `units` columns), `totals` (one
  row per outcome: the aggregate or attributable risk, raw and adjusted,
  with its interval and the mean, median and quartiles of the draws),
  `draws` (the accepted draws, with quantities named
  `<outcome>:<quantity>`), `notes` and `settings`.
  [`sensitivity()`](https://rasmussenphilip.github.io/deconflate/reference/sensitivity.md),
  [`threshold()`](https://rasmussenphilip.github.io/deconflate/reference/threshold.md)
  and
  [`threshold_prob()`](https://rasmussenphilip.github.io/deconflate/reference/threshold_prob.md)
  take `outcome = ` and work on one outcome at a time.

For outcomes that will never be combined, separate calls (one impact
table each) give the same central results.

## Groups of conditions

Forms of one condition (e.g. subclinical and clinical ketosis) have
their own prevalences, associations and impacts in the literature, so
they are best entered as separate conditions and added up afterwards
with `groups`. Contributions are additive, so the group totals and the
conditions not in a group add up to the aggregate (for event impacts, to
the allocated attributable risk). How the forms overlap (e.g. clinical
cases that also count as subclinical, or each unit counted in its worst
form only) is set by the association row between them.

## Examples

``` r
res <- deconflate(example_supplement())
res$adjusted
#>   condition      kind raw adjusted      change rows
#> 1        d1 condition 2.5 2.143250 -0.14269981    1
#> 2        d2 condition 5.0 3.387080 -0.32258408    1
#> 3        d3 condition 7.5 6.934209 -0.07543874    1
res$totals
#>   raw_total adjusted_total interaction_total
#> 1       2.5       2.109229                 0

# An estimate adjusted for one other condition, and a second estimate for d1
m <- example_supplement()
m$impacts <- dc_impacts(c("d1", "d1", "d2", "d3"), c(2.2, 2.6, 5, 7.5),
                        adjusted_for = c("d2", NA, NA, NA), units = "%")
m$distributions <- list("impacts:1" = dist_normal(2.2, 0.4),
                        "impacts:2" = dist_normal(2.6, 0.5))
deconflate(m, n_draws = 0)$estimates
#>          table row    item measure among adjusted_for study value  sd   fitted
#> 1      impacts   1      d1    <NA>  <NA>           d2  <NA>   2.2 0.4 2.157380
#> 2      impacts   2      d1    <NA>  <NA>         <NA>  <NA>   2.6 0.5 2.667119
#> 3      impacts   3      d2    <NA>  <NA>         <NA>  <NA>   5.0 0.0 5.000000
#> 4      impacts   4      d3    <NA>  <NA>         <NA>  <NA>   7.5 0.0 7.500000
#> 5 associations   1 d1 ~ d2      OR  <NA>         <NA>  <NA>   2.0  NA 2.000000
#> 6 associations   2 d1 ~ d3      OR  <NA>         <NA>  <NA>   1.0  NA 1.000000
#> 7 associations   3 d2 ~ d3      OR  <NA>         <NA>  <NA>   3.0  NA 3.000000
#>   weight std_residual
#> 1     NA    0.1065495
#> 2     NA   -0.1342381
#> 3     NA           NA
#> 4     NA           NA
#> 5      1           NA
#> 6      1           NA
#> 7      1           NA

# Uncertain inputs
m2 <- dc_model(example_supplement(), example_supplement()$impacts,
               distributions = list("impact:d1" = dist_normal(2.5, 0.5),
                                    "assoc:d2:d3" = dist_lognormal_ci(3, 2, 4.5)))
deconflate(m2, n_draws = 200, seed = 1)
#> <dc_result> pairwise shortcut; yield [%]
#> 
#>  condition  raw adjusted lower upper  change contribution share
#>         d1 2.50     2.14  1.32  3.05  -0.143        0.214 0.102
#>         d2 5.00     3.39  2.75  3.84  -0.323        0.508 0.241
#>         d3 7.50     6.93  6.83  7.06 -0.0754         1.39 0.658
#> 
#> Total: raw (conditions unrelated) 2.50; adjusted 2.11 (95% interval 2.00 to
#>   2.24); reduction 0.156.
#> 95% intervals from 200 draws (0 rejected; random sampling; seed 1).

# Event impacts (culling): hazard ratios and a risk ratio
cull <- dc_model(example_supplement(),
                 dc_impacts(c("d1", "d2", "d3"), c(1.5, 2.0, 1.2), measure = c("HR", "HR", "RR"),
                            outcome = "culling"))
deconflate(cull, overall_risk = 0.25)
#> <dc_event_result> culling; snapshot
#> 
#>  condition measure  raw adjusted  change contribution share
#>         d1      HR 1.50     1.38 -0.0789      0.00737 0.209
#>         d2      HR 2.00     1.91 -0.0459       0.0239 0.678
#>         d3      RR 1.20     1.10 -0.0955      0.00398 0.113
#> 
#> Overall risk 0.250; condition-free risk 0.215; attributable to condition
#>   0.0352, 0.141 of the overall risk; raw attributable risk (conditions
#>   unrelated) 0.0435.
#> 
#> Notes:
#> * No input has a distribution, so no draws were run: the results are point
#>   estimates.

# Several impact tables on one population: milk yield and culling
both <- dc_model(example_supplement(),
                 list(milk = example_supplement()$impacts,
                      culling = dc_impacts(c("d1", "d2", "d3"), c(1.5, 2.0, 1.2),
                                           measure = c("HR", "HR", "RR"))))
deconflate(both, overall_risk = list(culling = 0.25), n_draws = 0)
#> <dc_outcomes> 2 outcomes on one population: milk, culling
#> 
#> Contributions by condition (each outcome in its own units; event outcomes: attributable risk)
#>  condition  milk culling
#>  d1        0.214 0.00737
#>  d2        0.508  0.0239
#>  d3         1.39 0.00398
#> 
#> Totals
#>  outcome quantity          units         raw adjusted lower upper mean median
#>  milk    aggregate         %            2.50     2.11                        
#>  culling attributable risk proportion 0.0435   0.0352                        
#>  q25 q75
#>         
#>         
#> 
#> Each outcome in full: x$results$<outcome> (print, summary, plot); all outcomes:
#>   summary(x), contribution_table(x); the draws: outcome_draws(x).

# Catching a problem by its class: a strong positive link of x with both
# y and z, but a strong negative link between y and z, cannot all hold
pop <- dc_population(dc_conditions(c("x", "y", "z"), c(0.5, 0.5, 0.5)),
                     dc_associations(c("x", "x", "y"), c("y", "z", "z"),
                                     c(25, 25, 0.04)))
clash <- dc_model(pop, dc_impacts(c("x", "y", "z"), c(2, 2, 2)))
res <- tryCatch(deconflate(clash), deconflate_infeasible = function(cond) cond)
class(res)
#> [1] "deconflate_infeasible" "deconflate_error"      "error"                
#> [4] "condition"            
res$triples
#>   condition1 condition2 condition3  gap
#> 1          x          y          z 0.25
```
