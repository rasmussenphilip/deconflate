# Sensitivity of the results to entered and unknown inputs

Reruns the adjustment with one input at a time at a low and a high
value, everything else at its central value, and reports how much the
total (the adjusted aggregate; for event impacts, the risk attributable
to condition), each condition's adjusted impact and the ranking of
conditions change. Inputs you entered and inputs you did not enter
(unknown associations, interactions, three-way associations) are varied
in the same table, so you can see which missing estimates would matter
most next to the uncertainty of the ones you have.

## Usage

``` r
sensitivity(
  x,
  inputs = c("entered", "unknown"),
  change = 0.2,
  ranges = NULL,
  three_way = NULL,
  keys = NULL,
  overall_risk = NULL,
  baseline_risk = NULL,
  outcome = NULL,
  interactions = NULL,
  ...
)
```

## Arguments

- x:

  A
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
  result, or a
  [`dc_model()`](https://rasmussenphilip.github.io/deconflate/reference/dc_model.md):
  a model is adjusted first (point estimates; it may have no association
  rows, to see which associations would matter).

- inputs:

  `"entered"`, `"unknown"` or both (default).

- change:

  Relative change of entered inputs without a distribution (default 0.2:
  20% down and up).

- ranges:

  Optional data frame with columns `input` (a key as above), `low` and
  `high`, replacing the default range of those inputs. A key
  `or_ratio:<d1>:<d2>|<d3>` adds that three-way input.

- three_way:

  Three-way inputs to add: a list of character vectors of three
  condition ids (the association of the first two, among the third), or
  `"all"` (every triple, which can be many). Default none.

- keys:

  Optional input keys: vary only these (to save time).

- overall_risk, baseline_risk:

  With a model: as in
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md).
  With a result they are taken from it.

- outcome:

  With several impact tables (a
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
  result or a model with a list of impact tables): the outcome to
  analyse, e.g. `outcome = "milk"`. The prevalences and associations are
  shared by all outcomes; the result is that outcome's.

- interactions:

  Unknown interactions of three or more conditions to add: a list of
  character vectors of condition ids (e.g.
  `list(c("LAM", "MAS", "SCK"))`), or `"triples"` (every combination of
  three conditions without a combination row, which can be many).
  Default none; unknown pairwise interactions are always included.

- ...:

  With a model: `pool`, `joint`, or arguments of
  [`fit_joint()`](https://rasmussenphilip.github.io/deconflate/reference/fit_joint.md).

## Value

A `dc_sensitivity` object:

- `inputs`: one row per input, sorted by swing: `input` (key), `label`,
  `kind` (`"entered"` or `"unknown"`), `range` (how the range was set),
  `value` (entered inputs), `low`, `high`, `total_low`, `total_high`,
  `swing` (`|total_high - total_low|`), `rank_shift` (the most places
  any condition moves in the ranking by contribution, at low or high),
  `first` (the condition ranked first at low or high, when it is not the
  central one), `share` (of the variance over the draws, a fraction;
  `NA` without draws) and `failed` (why a run could not be used);

- `by_condition`: each input's effect on each condition (`adjusted_low`,
  `adjusted_high`; hazard ratios for event impacts; `contribution_low`,
  `contribution_high`);

- `variance`: the variance shares of all drawn inputs (with
  `r_squared`), or `NULL` without draws;

- `central`: the central total, contributions and ranking.

## Inputs and their ranges

Entered inputs (`inputs = "entered"`), named as in the input tables:
`prob:<condition>`, `associations:<row>`, `impacts:<row>`, and for event
impacts `risk` (the overall or baseline risk, whichever was given).

- With a distribution: one SD down and up, on the normal score of the
  distribution (the 16% and 84% quantiles when the value is the median).

- Without one: the value times `1 - change` and `1 + change`
  (probabilities stay inside (0, 1), risk differences and phi inside
  (-1, 1)). A value of zero has no relative change: give it a range with
  `ranges`.

Unknown inputs (`inputs = "unknown"`), which are not in the tables:

- `pair:<d1>:<d2>`: a pair that no association row mentions, as a crude
  odds ratio from 0.5 to 3 (a pair mentioned only by other rows, e.g.
  within a subgroup or in an `OR_ratio` row, is not varied);

- `interaction:<d1>;<d2>`: an interaction of two conditions that have no
  combination row, as a row for the combination adjusted for all (see
  [`dc_impacts()`](https://rasmussenphilip.github.io/deconflate/reference/dc_impacts.md)):
  for additive impacts from minus to plus half the smaller of the two
  adjusted impacts (in absolute value), for event impacts a hazard ratio
  from 0.67 to 1.5;

- `interaction:<d1>;<d2>;<d3>` (three or more conditions): only on
  request (`interactions`), as for pairs, with half the smallest
  adjusted impact of its conditions;

- `or_ratio:<d1>:<d2>|<d3>`: only on request (`three_way`), how much
  condition 3 changes the association of conditions 1 and 2 (an
  `OR_ratio` row), from 0.5 to 2. Triples that already have an
  `OR_ratio` row are entered inputs (`associations:<row>`).

Any range can be changed with `ranges`. With crude impact rows, a
positive interaction lowers the aggregate: the rows already contain it,
once in each condition's row, so the model takes it out twice and adds
it back once.

## Variance shares

When the result has draws (`n_draws` in
[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)),
each uncertain input's share of the variance of the total is estimated
from them: the total is regressed on the normal scores of all drawn
inputs, and the share of an input is its squared standardised
coefficient. `r_squared` says how much of the variance the linear fit
explains; below 0.8 the shares are rough (the response is far from
linear, or inputs interact). Only inputs with a distribution have a
share.

## See also

[`threshold()`](https://rasmussenphilip.github.io/deconflate/reference/threshold.md)
for the value of one input at which a conclusion changes; `$ranks` of a
[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
result for how often each condition ranks first over the draws.

## Examples

``` r
res <- deconflate(example_supplement(), n_draws = 0)
s <- sensitivity(res)
s
#> Sensitivity of the aggregate [%]: central value 2.11 (ranked first: d3)
#> 12 inputs varied one at a time (9 entered, 3 unknown); the 10 largest swings:
#>  input                          low  high at low at high  swing rank
#>  d3 impact                     6.00  9.00   1.84    2.37  0.530    0
#>  d3 prevalence                0.160 0.240   1.85    2.37  0.523    0
#>  d2 impact                     4.00  6.00   2.00    2.22  0.222    0
#>  d2 prevalence                0.120 0.180   2.03    2.20  0.171    0
#>  d2;d3 interaction (unknown)  -1.69  1.69   2.17    2.04  0.130    0
#>  d2-d3 OR                      2.40  3.60   2.17    2.06  0.108    0
#>  d1 impact                     2.00  3.00   2.06    2.16 0.0918    0
#>  d1 prevalence               0.0800 0.120   2.07    2.15 0.0805    0
#>  d1-d3 OR                     0.800  1.20   2.14    2.08 0.0548    0
#>  d1;d3 interaction (unknown)  -1.07  1.07   2.13    2.09 0.0448    0
#> ... 2 more: print(x, n = Inf) shows all; keys and ranges in x$inputs.
#> low, high: entered inputs move 1 SD (with a distribution) or by 20%; unknown
#> inputs over their default ranges (see ?sensitivity) or the ranges given. at
#> low, at high: the aggregate. rank: the most places any condition moves in the
#> ranking by contribution.
print(s, n = Inf)
#> Sensitivity of the aggregate [%]: central value 2.11 (ranked first: d3)
#> 12 inputs varied one at a time (9 entered, 3 unknown):
#>  input                          low  high at low at high  swing rank
#>  d3 impact                     6.00  9.00   1.84    2.37  0.530    0
#>  d3 prevalence                0.160 0.240   1.85    2.37  0.523    0
#>  d2 impact                     4.00  6.00   2.00    2.22  0.222    0
#>  d2 prevalence                0.120 0.180   2.03    2.20  0.171    0
#>  d2;d3 interaction (unknown)  -1.69  1.69   2.17    2.04  0.130    0
#>  d2-d3 OR                      2.40  3.60   2.17    2.06  0.108    0
#>  d1 impact                     2.00  3.00   2.06    2.16 0.0918    0
#>  d1 prevalence               0.0800 0.120   2.07    2.15 0.0805    0
#>  d1-d3 OR                     0.800  1.20   2.14    2.08 0.0548    0
#>  d1;d3 interaction (unknown)  -1.07  1.07   2.13    2.09 0.0448    0
#>  d1;d2 interaction (unknown)  -1.07  1.07   2.13    2.09 0.0432    0
#>  d1-d2 OR                      1.60  2.40   2.13    2.09 0.0339    0
#> low, high: entered inputs move 1 SD (with a distribution) or by 20%; unknown
#> inputs over their default ranges (see ?sensitivity) or the ranges given. at
#> low, at high: the aggregate. rank: the most places any condition moves in the
#> ranking by contribution.
# An unknown association from 1 to 5 instead of 0.5 to 3
m <- example_supplement()
m$associations <- m$associations[m$associations$associated_with != "d3" |
                                   m$associations$condition != "d1", ]
sensitivity(deconflate(m, n_draws = 0),
               ranges = data.frame(input = "pair:d1:d3", low = 1, high = 5))
#> Sensitivity of the aggregate [%]: central value 2.09 (ranked first: d3)
#> 12 inputs varied one at a time (8 entered, 4 unknown); the 10 largest swings:
#>  input                          low  high at low at high  swing rank
#>  d3 impact                     6.00  9.00   1.83    2.35  0.524    0
#>  d3 prevalence                0.160 0.240   1.84    2.35  0.518    0
#>  d2 impact                     4.00  6.00   1.98    2.20  0.223    0
#>  d1-d3 OR (unknown)            1.00  5.00   2.11    1.90  0.206    0
#>  d2 prevalence                0.120 0.180   2.01    2.18  0.168    0
#>  d2;d3 interaction (unknown)  -1.70  1.70   2.16    2.03  0.131    0
#>  d2-d3 OR                      2.40  3.60   2.16    2.04  0.115    0
#>  d1 impact                     2.00  3.00   2.05    2.14 0.0895    0
#>  d1 prevalence               0.0800 0.120   2.05    2.13 0.0735    0
#>  d1-d2 OR                      1.60  2.40   2.12    2.07 0.0448    0
#> ... 2 more: print(x, n = Inf) shows all; keys and ranges in x$inputs.
#> low, high: entered inputs move 1 SD (with a distribution) or by 20%; unknown
#> inputs over their default ranges (see ?sensitivity) or the ranges given. at
#> low, at high: the aggregate. rank: the most places any condition moves in the
#> ranking by contribution.
```
