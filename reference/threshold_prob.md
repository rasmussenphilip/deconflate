# Probabilistic thresholds: how likely is a conclusion as an input varies?

The probabilistic version of
[`threshold()`](https://rasmussenphilip.github.io/deconflate/reference/threshold.md):
one input is set to each value of a grid while all other uncertain
inputs are drawn from their distributions, as in the draws of
[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md).
At each value it gives the probability that the conclusion holds, and it
finds the input values at which that probability crosses chosen levels
(by default 0.5, 0.8 and 0.95). Where
[`threshold()`](https://rasmussenphilip.github.io/deconflate/reference/threshold.md)
says "SCK overtakes MET when the LAM-SCK odds ratio passes 2.2", this
says "SCK ranks above MET in at least 80% of the draws once the odds
ratio passes 3.1".

## Usage

``` r
threshold_prob(
  model,
  input = NULL,
  range = NULL,
  conclusion = c("rank", "sign", "total"),
  target = NULL,
  conditions = NULL,
  relative_to = NULL,
  by = c("contribution", "adjusted"),
  levels = c(0.5, 0.8, 0.95),
  n_draws = 200L,
  n_grid = 21L,
  seed = NULL,
  sampling = c("random", "lhs"),
  top = 3,
  inputs = c("entered", "unknown"),
  ranges = NULL,
  sensitivity = NULL,
  three_way = NULL,
  log_scale = NULL,
  overall_risk = NULL,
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

- levels:

  Probabilities whose crossings are reported (default 0.5, 0.8 and
  0.95).

- n_draws:

  Number of draws of the other uncertain inputs (default 200).

- n_grid:

  Number of values of the input (default 21).

- seed:

  Seed of the draws (as for
  [`set.seed()`](https://rdrr.io/r/base/Random.html)); `NULL` draws one.

- sampling:

  `"random"` (default) or `"lhs"` (Latin hypercube), as in
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md).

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

- log_scale:

  Use a log-spaced grid? Default `TRUE` for associations measured as
  ratios and three-way ratios with a positive range.

- overall_risk, baseline_risk:

  With a model: as in
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
  (a distribution of the risk is used at its mean). With a result they
  are taken from it.

- outcome:

  With several impact tables (a
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
  result or a model with a list of impact tables): the outcome to
  analyse, e.g. `outcome = "milk"`.

- ...:

  `pool`, or arguments of
  [`fit_joint()`](https://rasmussenphilip.github.io/deconflate/reference/fit_joint.md)
  (e.g. `backend = "sampled"`), with a model.

## Value

A `dc_threshold_prob` object: `curves` (one row per input, grid value
and item: `input`, `value`, `item`, `probability`, `n` (accepted
draws)), `crossings` (one row per input, item and level crossed:
`input`, `label`, `item`, `probability` (the level), `threshold` (the
input value where the probability crosses it), `direction` (`"rises"` or
`"falls"`; a level crossed next to a grid value where no draw could be
adjusted is not reported), and the grid values `lower` and `upper`
around it), `inputs` (as for a `dc_threshold_set`, with the probability
at both ends of the range, `p_low` and `p_high`, when one item is
compared, and whether the grid was log-spaced, `log_scale`), and the
settings (`conclusion`, `target`, `level` (the value the loss is
compared with), `reference`, `conditions`, `relative_to`, `by`,
`levels`, `n_draws`, `seed`, `sampling`).

## Details

The conclusions are those of
[`threshold()`](https://rasmussenphilip.github.io/deconflate/reference/threshold.md),
each as a probability over the draws:

- `"total"`: the loss of the set of conditions (the sum of their
  contributions; all conditions when `conditions` is left out) is below
  `target` (a value, or with `relative_to` a fraction of the set's
  central adjusted or raw value, which is then fixed for every draw);

- `"rank"`: the first condition of each pair ranks above the second (by
  contribution, or by adjusted impact with `by = "adjusted"`);

- `"sign"`: a condition's adjusted impact is above no effect (above 0;
  for event impacts an adjusted hazard ratio above 1).

Inputs are named, or chosen automatically, and searched over their
default ranges, as in
[`threshold()`](https://rasmussenphilip.github.io/deconflate/reference/threshold.md)
(see its Search ranges).

## Method

The draws are those of
[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md):
every distribution of the model, the distribution of the overall or
baseline risk, and the between-study variation of pooled association
rows, with the pooling frozen at the central estimate. The varied input
itself is fixed at the grid value (its own distribution, if any, is not
drawn). The same draws are used at every grid value (common random
numbers from `seed`), so the probability changes only through the input,
and a curve is smooth up to the steps of single draws. A draw that
cannot be adjusted (e.g. an infeasible set of inputs) is left out at
that grid value; the probability is over the accepted draws, whose
number is kept with the curves. A crossing is found by linear
interpolation between the grid values on either side of the level (on
the log scale for a log-spaced grid). The Monte Carlo standard error of
a probability p is sqrt(p (1 - p) / n), at most 0.5 / sqrt(n) with n
accepted draws.

The run time is about `n_grid * n_draws` adjustments per input (4,200 by
default), so the automatic choice searches only the `top` inputs.

## See also

[`threshold()`](https://rasmussenphilip.github.io/deconflate/reference/threshold.md)
for the deterministic thresholds,
[`sensitivity()`](https://rasmussenphilip.github.io/deconflate/reference/sensitivity.md)
for which inputs matter.

## Examples

``` r
m <- dc_model(example_supplement(), example_supplement()$impacts,
              distributions = list("impacts:1" = dist_normal(2.5, 0.5),
                                   "impacts:2" = dist_normal(5, 1)))
res <- deconflate(m, n_draws = 0)
# How likely is the aggregate below 2.1, as the d2-d3 odds ratio varies?
threshold_prob(res, "pair:d2:d3", c(1, 10), conclusion = "total", target = 2.1,
                  n_draws = 50, n_grid = 7, seed = 1)
#> <dc_threshold_prob> P(the aggregate < 2.10), as each input varies; the other
#>   uncertain inputs drawn (50 draws, random sampling, seed 1)
#> 
#>  input     now from   to P at from P at to
#>  d2-d3 OR 3.00 1.00 10.0         0    1.00
#> 
#> Levels crossed:
#>   d2-d3 OR: rises to 0.5 at 3.16; rises to 0.8 at 4.53; rises to 0.95 at 6.12
#> Each probability is over the accepted draws (50); its Monte Carlo standard
#> error is at most 0.0707. Curves in $curves.
```
