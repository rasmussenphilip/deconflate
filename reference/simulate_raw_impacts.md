# Simulate the raw impacts that studies would report

For validation: given a population whose condition combinations follow
the maximum-entropy distribution of `model` (see
[`fit_joint()`](https://rasmussenphilip.github.io/deconflate/reference/fit_joint.md)),
and known true impacts (and optional interactions), computes what a
study would estimate for each impact row (see
[`dc_impacts()`](https://rasmussenphilip.github.io/deconflate/reference/dc_impacts.md)
for what a row means). With `n = NULL` the exact population values are
returned; with `n` set, `n` units are sampled, which adds sampling
error.

## Usage

``` r
simulate_raw_impacts(
  model,
  true_impacts,
  interactions = NULL,
  rows = NULL,
  adjusted_for = NA_character_,
  n = NULL,
  joint = NULL,
  units = NULL,
  measure = NULL,
  overall_risk = NULL,
  baseline_risk = NULL,
  ...
)
```

## Arguments

- model:

  A
  [`dc_population()`](https://rasmussenphilip.github.io/deconflate/reference/dc_population.md)
  or
  [`dc_model()`](https://rasmussenphilip.github.io/deconflate/reference/dc_model.md)
  (its impacts are ignored).

- true_impacts:

  Named numeric vector of true impacts, one per condition (any units;
  for event impacts, hazard ratios).

- interactions:

  Optional named numeric vector of true interactions, named by
  combination (e.g. `c("d1;d2" = 0.5)`), in the same units (for event
  impacts, hazard ratio multipliers).

- rows:

  Optional data frame of the rows to simulate, with column `condition`
  and optional `among`, `adjusted_for` and (event impacts) `measure`.
  Default: one row per condition (with `adjusted_for`) and one crude row
  per interaction.

- adjusted_for:

  For the default rows: adjustment sets (ids separated by `";"`, or
  `"all"`), one per condition or recycled.

- n:

  Optional number of units to sample.

- joint:

  Optional pre-computed
  [`fit_joint()`](https://rasmussenphilip.github.io/deconflate/reference/fit_joint.md)
  result. It must match the model and have converged; a joint fitted
  here that does not converge stops with class
  `deconflate_nonconvergence`.

- units:

  Optional units label for the returned impacts.

- measure:

  `NULL` (default) for additive impacts; for event impacts (without a
  `measure` column in `rows`), the measure of every row (`"HR"`,
  `"rate_ratio"`, `"RR"`, `"OR"` or `"RD"`), or one per row.

- overall_risk, baseline_risk:

  For event impacts, as in
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
  (single proportions).

- ...:

  Not used (arguments of earlier versions give a message).

## Value

A
[`dc_impacts()`](https://rasmussenphilip.github.io/deconflate/reference/dc_impacts.md)
object with the simulated raw impacts.

## Details

- Additive impacts: the crude difference between the two groups the row
  compares, or the regression coefficient of an adjusted row.

- Event impacts (with `measure`, or a `measure` column in `rows`):
  `true_impacts` and `interactions` are hazard ratios (each condition's
  own hazard multiplier, and the interaction multipliers), and the
  baseline is set by `overall_risk` or `baseline_risk`, as in
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md).
  Each row gives the hazard ratio, rate ratio, risk ratio, odds ratio or
  risk difference (`measure`) of the snapshot model. With `n`, every
  sampled unit gets an event time from its hazard over a period of
  length 1; risk ratios, odds ratios and risk differences come from the
  events in each group, and hazard and rate ratios from events per
  unit-time (a rate ratio, which approximates the snapshot hazard ratio
  well when events are uncommon). Rows adjusted for other conditions are
  estimated within strata of those conditions, with the weights of the
  model (see
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)).

Adjusting the returned raw impacts with
[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
recovers `true_impacts` and `interactions` exactly (for `n = NULL`),
whenever the rows determine them.

## Examples

``` r
raw <- simulate_raw_impacts(example_supplement(), c(d1 = 2, d2 = 4, d3 = 6),
                            interactions = c("d1;d2" = 1))
raw
#>   row condition among adjusted_for measure    value study                 note
#> 1   1        d1  <NA>         <NA>    <NA> 2.666100  <NA> simulated (expected)
#> 2   2        d2  <NA>         <NA>    <NA> 5.569634  <NA> simulated (expected)
#> 3   3        d3  <NA>         <NA>    <NA> 6.691225  <NA> simulated (expected)
#> 4   4     d1;d2  <NA>         <NA>    <NA> 8.082420  <NA> simulated (expected)
deconflate(dc_model(example_supplement(), raw))$adjusted
#>   condition        kind      raw adjusted     change rows
#> 1        d1   condition 2.666100        2 -0.2498407    1
#> 2        d2   condition 5.569634        4 -0.2818199    1
#> 3        d3   condition 6.691225        6 -0.1033032    1
#> 4     d1;d2 interaction 8.082420        1         NA    1

# Event impacts: what studies would report as hazard ratios and a risk ratio
ev <- simulate_raw_impacts(example_supplement(), c(d1 = 1.2, d2 = 1.5, d3 = 1.1),
                           measure = c("HR", "HR", "RR"), overall_risk = 0.2)
ev
#>   row condition among adjusted_for measure    value study                 note
#> 1   1        d1  <NA>         <NA>      HR 1.259627  <NA> simulated (expected)
#> 2   2        d2  <NA>         <NA>      HR 1.553205  <NA> simulated (expected)
#> 3   3        d3  <NA>         <NA>      RR 1.161794  <NA> simulated (expected)
deconflate(dc_model(example_supplement(), ev), overall_risk = 0.2, n_draws = 0)$adjusted
#>   condition      kind measure      raw adjusted      change rows risk_alone
#> 1        d1 condition      HR 1.259627      1.2 -0.04733681    1  0.2133158
#> 2        d2 condition      HR 1.553205      1.5 -0.03425516    1  0.2591154
#> 3        d3 condition      RR 1.161794      1.1 -0.06227878    1  0.1974285
#>   rr_alone   rd_alone or_alone
#> 1 1.177107 0.03209541 1.225131
#> 2 1.429836 0.07789507 1.580166
#> 3 1.089439 0.01620813 1.111440
```
