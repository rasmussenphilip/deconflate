# Describe the population: conditions and their associations

A population holds the condition probabilities and the association rows.
Combine it with an impact table, or a named list of them, in
[`dc_model()`](https://rasmussenphilip.github.io/deconflate/reference/dc_model.md).
Every row is checked against the conditions (see
[`dc_associations()`](https://rasmussenphilip.github.io/deconflate/reference/dc_associations.md)
for what a row means).

## Usage

``` r
dc_population(conditions, associations = NULL, ...)
```

## Arguments

- conditions:

  A
  [`dc_conditions()`](https://rasmussenphilip.github.io/deconflate/reference/dc_conditions.md)
  object.

- associations:

  Optional
  [`dc_associations()`](https://rasmussenphilip.github.io/deconflate/reference/dc_associations.md)
  object.
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
  needs at least one association;
  [`sensitivity()`](https://rasmussenphilip.github.io/deconflate/reference/sensitivity.md)
  and
  [`threshold()`](https://rasmussenphilip.github.io/deconflate/reference/threshold.md)
  also run without any. Rows without a number, or with the number of an
  earlier row (e.g. after
  [`rbind()`](https://rdrr.io/r/base/cbind.html)), get the next free
  numbers.

- ...:

  Not used (arguments of earlier versions give a message).

## Value

A `dc_population` object.

## Examples

``` r
pop <- dc_population(
  dc_conditions(c("d1", "d2", "d3"), c(0.10, 0.15, 0.20)),
  dc_associations(c("d1", "d2"), c("d2", "d3"), c(2, 3))
)
pop
#> <dc_population>
#>   Conditions: 3 (d1, d2, d3)
#>   Association rows: 2 (OR: 2)
#>   Condition pairs: 3 (2 with a crude pair row, 1 unknown)
```
