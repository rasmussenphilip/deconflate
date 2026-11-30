# Threshold search: where does a conclusion change?

Varies one input over a range, with everything else fixed at the model's
values, and finds the input values at which a conclusion changes:

- `"rank"`: two conditions swap places, ranked by their contribution to
  the total (including interaction shares; `by = "adjusted"` ranks by
  adjusted impact instead);

- `"sign"`: a condition's adjusted impact crosses zero (for event
  impacts, its adjusted hazard ratio crosses 1). This is a sign change
  implied by the model and its inputs, not by itself evidence of a
  protective effect;

- `"total"`: the loss of a set of conditions (the sum of their
  contributions; all conditions when `conditions` is left out, which is
  the adjusted aggregate) crosses `target`. The target is a value in the
  units of the impacts, or, with `relative_to`, a fraction of the set's
  adjusted value (`"adjusted"`, at the model's own inputs) or of its raw
  value (`"raw"`, the conditions unrelated):
  `target = 0.8, relative_to = "adjusted"` finds where the loss is 20%
  below its current value.

## Usage

``` r
threshold(
  model,
  input = NULL,
  range = NULL,
  conclusion = c("rank", "sign", "total"),
  target = NULL,
  conditions = NULL,
  relative_to = NULL,
  by = c("contribution", "adjusted"),
  top = 3,
  inputs = c("entered", "unknown"),
  ranges = NULL,
  sensitivity = NULL,
  three_way = NULL,
  overall_risk = NULL,
  n_grid = 101L,
  log_scale = NULL,
  tol = 1e-08,
  baseline_risk = NULL,
  outcome = NULL,
  interactions = NULL,
  ...
)
```

## Arguments

- model:

  A
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
  result (its settings are used), or a
  [`dc_model()`](https://rasmussenphilip.github.io/deconflate/reference/dc_model.md).

- input:

  The input to vary, named as in
  [`sensitivity()`](https://rasmussenphilip.github.io/deconflate/reference/sensitivity.md):
  `"prob:<condition>"` (the condition's `value`, on the scale it was
  entered), `"associations:<row>"` or `"impacts:<row>"` (any row, by its
  number), `"risk"` (event impacts: the overall or baseline risk,
  whichever is given), or an input that is not entered:
  `"pair:<d1>:<d2>"` (a pair's crude pair row on its measure; a pair
  without one is varied as an odds ratio, so unknown pairs can be
  explored), `"interaction:<d1>;<d2>"` (an interaction: a row for the
  combination adjusted for all; for event impacts a hazard ratio) or
  `"or_ratio:<d1>:<d2>|<d3>"` (how much condition 3 changes the
  association of conditions 1 and 2). Several keys search each in turn;
  left out, the inputs are chosen automatically (see `top`).

- range:

  Two numbers: the range of the input to search (one input only). Left
  out, the default range (see Search ranges).

- conclusion:

  `"rank"`, `"sign"` or `"total"`.

- target:

  For `"total"`: the value of the set's loss (for event impacts, its
  attributable risk), or with `relative_to` a fraction of its adjusted
  or raw value (e.g. `0.8`).

- conditions:

  Condition ids: for `"total"`, the set whose loss is compared; for
  `"rank"` the pairs among them; for `"sign"` the conditions checked.
  Left out: all conditions.

- relative_to:

  For `"total"`: `NULL` (default; `target` is a value), `"adjusted"` or
  `"raw"` (`target` is a fraction of the set's adjusted or raw value at
  the model's own inputs).

- by:

  For `"rank"`: `"contribution"` (default) or `"adjusted"`.

- top:

  Without `input`: how many inputs to search (default 3).

- inputs:

  Without `input`: the candidates, `"entered"`, `"unknown"` or both
  (default), as in
  [`sensitivity()`](https://rasmussenphilip.github.io/deconflate/reference/sensitivity.md).

- ranges:

  Optional data frame with columns `input`, `low` and `high`: the search
  ranges of those inputs (instead of the defaults).

- sensitivity:

  Without `input`: a
  [`sensitivity()`](https://rasmussenphilip.github.io/deconflate/reference/sensitivity.md)
  result of the same model to choose from (it is computed otherwise).

- three_way, interactions:

  Without `input`: three-way inputs and unknown interactions of three or
  more conditions to consider, as in
  [`sensitivity()`](https://rasmussenphilip.github.io/deconflate/reference/sensitivity.md).
  With `input`, an interaction of three or more conditions is named
  directly, e.g. `"interaction:a;b;c"`.

- overall_risk, baseline_risk:

  With a model: as in
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
  (a distribution of the risk is used at its mean). With a result they
  are taken from it.

- n_grid:

  Number of grid points.

- log_scale:

  Use a log-spaced grid? Default `TRUE` for associations measured as
  ratios and three-way ratios with a positive range.

- tol:

  Relative tolerance on the threshold. (The bracket is also narrowed to
  at most 1e-6 of the grid spacing, so that the continuity test is
  reliable.) Because of this argument, the `tol` of
  [`fit_joint()`](https://rasmussenphilip.github.io/deconflate/reference/fit_joint.md)
  cannot be passed through `...`.

- outcome:

  With several impact tables (a
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
  result or a model with a list of impact tables): the outcome to
  analyse, e.g. `outcome = "milk"`.

- ...:

  `joint`, or arguments of
  [`fit_joint()`](https://rasmussenphilip.github.io/deconflate/reference/fit_joint.md)
  (e.g. `backend = "sampled"`).

## Value

For one input, a `dc_threshold` object: `thresholds` (one row per
crossing: conclusion, item, status, threshold, bracket `lower`/`upper`,
the compared quantity just below and above, and a description),
`details` (for each crossing, the adjusted results at the two ends of
its bracket), `scan` (each grid point with its status, the aggregate and
the condition number), `regions` (stretches of unusable grid points),
`summary` (per item: number of thresholds, and whether part of the range
could not be evaluated), and the settings (`input` and its `label`,
`range`, `baseline` value of the input, `method` (the computations
used), `conclusion`, `target`, `level` (the value the loss is compared
with), `conditions`, `relative_to`, `fixed`, and the impact table's
`outcome` and `units`).

For several inputs (or none named), a `dc_threshold_set`: `inputs` (one
row per input: key, label, kind, `effect` (how much it moved the
compared quantity in
[`sensitivity()`](https://rasmussenphilip.github.io/deconflate/reference/sensitivity.md),
when chosen automatically), the range searched and how it was set, the
baseline value, the number of thresholds and the result), `thresholds`
(the crossings of all inputs, with an `input` column) and `searches`
(each input's `dc_threshold`).

## Details

For event impacts (a `measure` column) the total is the risk
attributable to condition, and the contributions are its Shapley
allocation. A set's loss includes its shares of the interactions with
conditions outside the set; it is the set's part of the current total,
not the loss there would be if only those conditions existed.

Without `input`, the inputs are chosen automatically: the `top` inputs
(3 by default) whose low and high values in
[`sensitivity()`](https://rasmussenphilip.github.io/deconflate/reference/sensitivity.md)
move the compared quantity most (the set's loss for `"total"`, the
difference between two conditions for `"rank"`, a condition's adjusted
value for `"sign"`), each searched over its default range (see Search
ranges). Several inputs can also be named. The result is then a
`dc_threshold_set`: one table of the inputs and one of the crossings.

## Search ranges

When `range` (or a row of `ranges`) is not given, each input is searched
over a default range:

- entered inputs with a distribution: its 0.5% and 99.5% quantiles;

- entered inputs without one: the value minus and plus 50%
  (probabilities stay inside (0, 1), risk differences and phi inside
  (-1, 1)); a value of zero needs a range;

- a pair that no row mentions (`pair:`): odds ratios 0.2 to 5;

- an interaction without a combination row (`interaction:`): minus to
  plus the smaller of the two adjusted impacts (in absolute value); for
  event impacts a hazard ratio from 0.5 to 2;

- a three-way association without an `OR_ratio` row (`or_ratio:`): 0.25
  to 4.

## Method

The response need not be monotonic, so the range is first scanned on a
grid. Every grid point is adjusted and classified: `"ok"`, or the reason
it could not be used (`"infeasible"` inputs, a `"singular"` system, an
`"undefined"` (non-finite) result, an `"unresolved"` joint fit, an
`"unsupported"` combination or another `"error"`); an input value that
is itself invalid (e.g. a non-positive odds ratio or a probability of 1)
is `"infeasible"`. Each pair of neighbouring usable grid points whose
conclusion differs brackets a crossing, which is refined by bisection. A
grid point where the compared quantity is exactly zero (or a stretch of
such points) is a crossing only if the quantity has opposite signs at
the usable points on either side; the threshold is then the first zero
point. A refined crossing is reported as a `"threshold"` only if the
quantity being compared is close to zero on both sides of the final
bracket (continuity); a jump across a pole (e.g. where the system
becomes singular) is reported as a `"discontinuity"`, never as a
threshold; so is a bracket whose bisection reaches a singular point. If
a bisection step lands on any other unusable point, the crossing is
`"unresolved"`. All crossings in the range are reported; stretches of
unusable grid points are listed in `regions`, so that "no crossing
found" can be told apart from "part of the range could not be
evaluated". A sign change between usable points separated by unusable
ones is not reported as a crossing; such stretches appear in `regions`.

Each point is adjusted as
[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
would (point estimates). When the input is an impact row, an interaction
or the overall risk (which do not change the joint distribution) and the
adjustment uses the joint distribution, it is fitted once and reused (or
the `joint` passed through `...` is used).

Thresholds are deterministic: they are for the model's input values. For
the probability that a conclusion holds when the other inputs are
uncertain, use
[`threshold_prob()`](https://rasmussenphilip.github.io/deconflate/reference/threshold_prob.md).

## Examples

``` r
m <- example_supplement()
# At what odds ratio between d1 and d2 does the ranking change?
th <- threshold(m, "pair:d1:d2", c(0.2, 20), conclusion = "rank")
th
#> <dc_threshold> where two conditions swap places (by contribution), as
#>   pair:d1:d2 varies from 0.2 to 20 (now 2; method pairwise shortcut)
#> Fixed: all inputs other than pair:d1:d2 at the model's values.
#> 
#> No crossing found in the range.
# What odds ratio between d1 and d3 (an odds ratio of 1 in the example)
# would reduce the aggregate by 10%?
threshold(m, "pair:d1:d3", c(1, 50), conclusion = "total", target = 0.9,
             relative_to = "adjusted")$thresholds
#>   conclusion  item    status threshold    lower    upper        below
#> 1      total total threshold  5.263907 5.263907 5.263907 4.931175e-10
#>           above                                                   description
#> 1 -3.748852e-10 the aggregate falls below 0.9 times its adjusted value (1.90)
# The loss of d2 and d3 together, from a result: its settings are used
res <- deconflate(m, n_draws = 0)
threshold(res, "pair:d2:d3", conclusion = "total", conditions = c("d2", "d3"), target = 1.8)
#> <dc_threshold> where the loss of d2 and d3 crosses 1.80, as pair:d2:d3 varies
#>   from 1.5 to 4.5 (now 3; method pairwise shortcut)
#> Fixed: all inputs other than pair:d2:d3 at the model's values.
#> 
#> Crossings:
#>   total of d2, d3: at 4.28; the loss of d2 and d3 falls below 1.80
# \donttest{
# The three inputs that matter most for the ranking of d1 and d2
threshold(res, conclusion = "rank", conditions = c("d1", "d2"), top = 3)
#> <dc_threshold_set> where d1 and d2 swap places (by contribution); 3 inputs,
#>   chosen by their effect in sensitivity()
#> 
#>  input           now   from    to effect thresholds
#>  d2 impact      5.00   2.50  7.50  0.335          1
#>  d2 prevalence 0.150 0.0750 0.225  0.231          0
#>  d1 impact      2.50   1.25  3.75  0.112          0
#> 
#> Crossings:
#>   d2 impact: d1 vs d2, at 3.25; d1 moves below d2 (by contribution)
#> 
#> No threshold:
#>   d2 prevalence: none found in the range
#>   d1 impact: none found in the range
#> now: the input's value in the model; from, to: the range searched. Each search
#> is in $searches.
# }
```
