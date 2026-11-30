# Describe raw impact estimates

An impact table holds the estimates of one outcome, one row per estimate
(for several outcomes, one table each; see
[`dc_model()`](https://rasmussenphilip.github.io/deconflate/reference/dc_model.md)).
A condition can have several rows (e.g. from several studies, or crude
and adjusted), and a row can be about a combination of conditions or a
subgroup. There are two kinds of impact table:

## Usage

``` r
dc_impacts(
  condition,
  value,
  ...,
  among = NA_character_,
  adjusted_for = NA_character_,
  measure = NULL,
  study = NA_character_,
  note = NA_character_,
  outcome = NULL,
  units = NULL,
  scale = "additive",
  bounds = NULL
)
```

## Arguments

- condition:

  Character vector of condition ids or combinations (`"a;b"`).

- value:

  Numeric raw impacts.

- ...:

  Not used (arguments of earlier versions give a message; `source` is
  ignored: put free text in `note`). The arguments after it must be
  named.

- among, adjusted_for:

  Optional subgroups and adjustment sets (see What a row means).

- measure:

  `NULL` (default) for additive impacts; for event impacts, one measure
  per row or recycled.

- study:

  Optional study label: identifies the row in `$estimates` and the
  diagnosis.

- note:

  Optional free text (e.g. the citation); never used by the package.

- outcome, units:

  Optional: what the impacts are about and their units, one text each
  (e.g. `outcome = "milk yield loss"`, `units = "% of yield"`). They are
  carried into the results and used in the printouts and plot titles;
  without them, these use general wording and the axes show no unit.
  (`label` is the old name of `outcome`: it still works, with a
  message.)

- scale:

  For additive impacts: how the conditions combine (see
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md),
  section "Non-linear scales"). `"additive"` (default): impacts add.
  `"multiplicative"`: losses multiply (two 10% losses give 19%); values
  are % of the outcome lost (4.8 = 4.8% less than without the condition;
  negative = a gain), below 100. `"logit"`: an outcome with bounds (e.g.
  a 0-100 score), whose effects shrink near the bounds; values are
  points lost (positive = a lower outcome), and
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
  needs `overall_mean` or `baseline_mean`.

- bounds:

  For `scale = "logit"` (required): the lowest and highest possible
  values of the outcome, e.g. `c(0, 100)`.

## Value

A `dc_impacts` data frame (attributes `outcome`, `units`, `kind`,
`"additive"` or `"event"`, and for a non-linear scale `scale` and
`bounds`). Tables joined with
[`rbind()`](https://rdrr.io/r/base/cbind.html) keep the attributes of
the first.

## Details

- **Additive impacts** (no `measure`): amounts in the outcome's own
  units, the same for every row (e.g. kg of milk, percent of yield,
  days, a welfare score). The package does not convert units; results
  come back in the units supplied. Adjust them with
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md).

- **Event impacts** (`measure` given): comparisons of the risk of an
  event (e.g. death or culling), as hazard ratios (`"HR"`), rate ratios
  (`"rate_ratio"`), risk ratios (`"RR"`), odds ratios (`"OR"`) or risk
  differences (`"RD"`), which can be mixed. Adjust them with
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
  (snapshot hazard model).

## What a row means

The model has an impact for each condition and an interaction for each
combination that appears in `condition`. A row compares the group with
all the conditions in `condition` against the group with none of them
(for one condition: with against without), within the subgroup `among`
(as in
[`dc_associations()`](https://rasmussenphilip.github.io/deconflate/reference/dc_associations.md),
including `"no others"`, e.g. "only this condition against the
condition-free group").

- Crude (empty `adjusted_for`): the difference in the outcome between
  the two groups (event impacts: the ratio or difference of their
  hazards or risks).

- Adjusted (`adjusted_for` names conditions, separated by `";"`):
  additive impacts are coefficients of a linear regression of the
  outcome on the condition (for a combination: its members, their
  smaller combinations and the combination itself) and the conditions in
  `adjusted_for`; event impacts are comparisons within strata of those
  conditions (for a combination, the interaction contrast), combined
  with Mantel-Haenszel-type weights. `"all"` means every other condition
  and combination term of the model: the row is then the term's own
  value (a combination adjusted for `all` is its interaction; for event
  impacts this holds for hazard and rate ratios). Within a subgroup
  `among` naming present conditions, it is the sum of the term and the
  terms that combine it with those conditions (e.g. `a` among `c`,
  adjusted for all, is the impact of `a` plus the `a;c` interaction,
  when the model has one). Names that are not conditions of the model
  are factors outside the model, ignored with a note.

Every condition needs at least one row of its own (for no effect: 0 for
additive impacts and risk differences, 1 for ratios). The rows must
determine every impact and interaction;
[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
says which are not determined otherwise. Several rows about the same
impacts are fitted together by weighted least squares (see
[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)).

A Cox hazard ratio estimated over follow-up is not exactly a snapshot
comparison (see
[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md),
"Event impacts"); entering one is an approximation and the user's
assumption. Risk ratios, odds ratios and risk differences refer to the
period of the overall risk given to
[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md).

## Examples

``` r
dc_impacts(c("d1", "d2", "d3"), c(2.5, 5, 7.5), outcome = "yield", units = "%")
#>   row condition among adjusted_for measure value study note
#> 1   1        d1  <NA>         <NA>    <NA>   2.5  <NA> <NA>
#> 2   2        d2  <NA>         <NA>    <NA>   5.0  <NA> <NA>
#> 3   3        d3  <NA>         <NA>    <NA>   7.5  <NA> <NA>
# Two estimates for d1, and the interaction of d1 and d2
dc_impacts(c("d1", "d1", "d2", "d3", "d1;d2"), c(2.5, 2.1, 5, 7.5, 1),
           adjusted_for = c(NA, "d2", NA, NA, "all"), units = "%")
#>   row condition among adjusted_for measure value study note
#> 1   1        d1  <NA>         <NA>    <NA>   2.5  <NA> <NA>
#> 2   2        d1  <NA>           d2    <NA>   2.1  <NA> <NA>
#> 3   3        d2  <NA>         <NA>    <NA>   5.0  <NA> <NA>
#> 4   4        d3  <NA>         <NA>    <NA>   7.5  <NA> <NA>
#> 5   5     d1;d2  <NA>          all    <NA>   1.0  <NA> <NA>
# Event impacts: culling, with mixed measures
dc_impacts(c("d1", "d2", "d3"), c(1.5, 1.3, 0.04), measure = c("HR", "RR", "RD"),
           outcome = "culling")
#>   row condition among adjusted_for measure value study note
#> 1   1        d1  <NA>         <NA>      HR  1.50  <NA> <NA>
#> 2   2        d2  <NA>         <NA>      RR  1.30  <NA> <NA>
#> 3   3        d3  <NA>         <NA>      RD  0.04  <NA> <NA>
# Losses that multiply, and a 0-100 score
dc_impacts(c("d1", "d2", "d3"), c(4.8, 3.3, 5.6), units = "% of yield", scale = "multiplicative")
#>   row condition among adjusted_for measure value study note
#> 1   1        d1  <NA>         <NA>    <NA>   4.8  <NA> <NA>
#> 2   2        d2  <NA>         <NA>    <NA>   3.3  <NA> <NA>
#> 3   3        d3  <NA>         <NA>    <NA>   5.6  <NA> <NA>
dc_impacts(c("d1", "d2", "d3"), c(10, 6, 5), units = "points", scale = "logit", bounds = c(0, 100))
#>   row condition among adjusted_for measure value study note
#> 1   1        d1  <NA>         <NA>    <NA>    10  <NA> <NA>
#> 2   2        d2  <NA>         <NA>    <NA>     6  <NA> <NA>
#> 3   3        d3  <NA>         <NA>    <NA>     5  <NA> <NA>
```
