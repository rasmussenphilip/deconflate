# Combine a population with an impact table

Combine a population with an impact table

## Usage

``` r
dc_model(
  population,
  impacts = NULL,
  associations = NULL,
  distributions = NULL,
  ...,
  scale = NULL,
  bounds = NULL
)
```

## Arguments

- population:

  A
  [`dc_population()`](https://rasmussenphilip.github.io/deconflate/reference/dc_population.md).
  For convenience, a
  [`dc_conditions()`](https://rasmussenphilip.github.io/deconflate/reference/dc_conditions.md)
  object can be given instead, together with `associations`.

- impacts:

  A
  [`dc_impacts()`](https://rasmussenphilip.github.io/deconflate/reference/dc_impacts.md)
  object, or a named list of them, one per outcome (e.g.
  `list(milk = dc_impacts(...), culling = dc_impacts(...))`): several
  impact tables on one population (see
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md),
  section "Several impact tables"). The names are the outcomes; a table
  without `outcome` takes its name.

- associations:

  Used only when `population` is a
  [`dc_conditions()`](https://rasmussenphilip.github.io/deconflate/reference/dc_conditions.md)
  object; see
  [`dc_population()`](https://rasmussenphilip.github.io/deconflate/reference/dc_population.md).

- distributions:

  Optional named list of distributions
  ([distributions](https://rasmussenphilip.github.io/deconflate/reference/distributions.md))
  for uncertain inputs, used when
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
  runs draws. Names are keys: `"prob:<condition>"` (the condition's
  `value`, on the scale it was entered), `"associations:<row>"` and
  `"impacts:<row>"` (a row of those tables, by its number in `row`). For
  convenience, `"assoc:<d1>:<d2>"` names the crude row of a pair and
  `"impact:<id>"` the row of a condition or combination, when there is
  exactly one.
  [`dc_read_inputs()`](https://rasmussenphilip.github.io/deconflate/reference/dc_read_inputs.md)
  fills this in from the `dist` columns of the tables. When `population`
  is a model and `distributions` is not given, its distributions are
  kept, except those of impact rows that are replaced or changed. With
  several impact tables, impact rows are keyed by outcome:
  `"impacts:<outcome>:<row>"` (or `"impact:<outcome>:<id>"`); population
  keys apply to every outcome.

- ...:

  Not used (arguments of earlier versions give a message).

- scale, bounds:

  Optional: the scale of the impacts and, for `"logit"`, the bounds of
  the outcome, as in
  [`dc_impacts()`](https://rasmussenphilip.github.io/deconflate/reference/dc_impacts.md).
  Given with a model and no `impacts`, they switch the scale of the
  model's own impact table (e.g. `dc_model(m, scale = "additive")` to
  compare with a multiplicative table); the values are checked again for
  the new scale. With several impact tables: one value for all, or by
  outcome (e.g. `scale = c(yield = "multiplicative")`,
  `bounds = list(welfare = c(0, 100))`).

## Value

A `dc_model` object (which is also a `dc_population`). With a list of
impact tables, a `dc_outcomes_model`: `models` (one `dc_model` per
outcome, all with the same population), `conditions` and `associations`.

## Details

Rows without a number in `row`, or with the number of an earlier row,
get the next free numbers (also in
[`dc_population()`](https://rasmussenphilip.github.io/deconflate/reference/dc_population.md)),
so that tables joined with
[`rbind()`](https://rdrr.io/r/base/cbind.html) need no renumbering, e.g.
`dc_model(m, rbind(m$impacts, dc_impacts("d1;d2", 1, adjusted_for = "all")))`
adds an interaction row to the model `m` (and keeps the distributions of
its other rows). Distribution keys refer to the numbers after this (see
`$impacts` and `$associations` of the model). Additive and event impact
rows cannot be joined.

## Examples

``` r
m <- dc_model(
  dc_conditions(c("d1", "d2", "d3"), c(0.10, 0.15, 0.20)),
  dc_impacts(c("d1", "d2", "d3"), c(2.5, 5, 7.5), units = "%"),
  associations = dc_associations(c("d1", "d2"), c("d2", "d3"), c(2, 3)),
  distributions = list("impact:d1" = dist_normal(2.5, 0.5))
)
m
#> <dc_model>
#>   Conditions: 3 (d1, d2, d3)
#>   Association rows: 2 (OR: 2)
#>   Condition pairs: 3 (2 with a crude pair row, 1 unknown)
#>   Impacts: outcome not given [%] (additive)
#>   Impact rows: 3 (0 adjusted, 0 within subgroups)
#>   Uncertain inputs (with a distribution): 1
# The same impacts, losses multiplying instead of adding
m_mult <- dc_model(m, scale = "multiplicative")
deconflate(m_mult, n_draws = 0)$totals
#>   raw_total adjusted_total interaction_total
#> 1  2.483153       2.085058                 0
deconflate(m, n_draws = 0)$totals
#>   raw_total adjusted_total interaction_total
#> 1       2.5        2.09087                 0
```
