# Check model input tables

Runs the checks of
[`dc_read_inputs()`](https://rasmussenphilip.github.io/deconflate/reference/dc_read_inputs.md)
and returns every problem found, without stopping.

## Usage

``` r
dc_check_inputs(
  conditions = NULL,
  associations = NULL,
  impacts = NULL,
  ...,
  outcome = NULL,
  units = NULL,
  scale = NULL,
  bounds = NULL
)
```

## Arguments

- conditions, associations, impacts:

  Paths to CSV files (any names) or data frames. `conditions` and
  `impacts` are required; `associations` can be left out only for the
  sensitivity tools
  ([`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
  needs at least one association). `impacts` can also be a named list of
  files or data frames, one per outcome (e.g.
  `impacts = list(milk = "yield.csv", culling = "culling.csv")`):
  several impact tables on one population (see
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md),
  section "Several impact tables"). Problems found in one of them are
  reported for `impacts (<outcome>)`.

- ...:

  Not used (arguments of earlier versions give a message). The arguments
  after it must be named.

- outcome, units:

  Optional: what the impacts are about and their units, one text each
  (e.g. `outcome = "milk yield loss"`, `units = "% of yield"`). They are
  used in the printouts and the plot titles and axes; without them,
  these use general wording and the axes show no unit. See
  [`dc_impacts()`](https://rasmussenphilip.github.io/deconflate/reference/dc_impacts.md).
  With several impact tables: one value for all, or a named vector by
  outcome (e.g. `units = c(milk = "% of yield")`); the outcome defaults
  to the table's name.

- scale, bounds:

  Optional: the scale of the impacts (`"additive"`, the default,
  `"multiplicative"` or `"logit"`) and, for `"logit"`, the bounds of the
  outcome (e.g. `c(0, 100)`); see
  [`dc_impacts()`](https://rasmussenphilip.github.io/deconflate/reference/dc_impacts.md)
  and
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md),
  "Non-linear scales". With several impact tables: one value for all, or
  by outcome (e.g. `scale = c(milk = "multiplicative")`,
  `bounds = list(welfare = c(0, 100))`).

## Value

A data frame (class `dc_problems`) with `table`, `row`, `column`,
`severity` (`"error"` or `"note"`) and `problem`. No rows means the
inputs can be read.

## Examples

``` r
dc_check_inputs(
  conditions = data.frame(condition = c("d1", "d2"), value = c(0.10, 1.5)),
  impacts = data.frame(condition = c("d1", "d3"), value = c(2, "x"))
)
#> Found 4 problem(s) in the inputs:
#>   conditions, row 2, column 'value': Gives a probability of 1.5; it must be strictly between 0 and 1.
#>   impacts, row 2, column 'value': 'x' is not a number.
#>   impacts, row 2, column 'condition': unknown condition in `condition`: d3.
#>   impacts: No impact for: d2. Every condition needs a row of its own (for no effect: 0). 
```
