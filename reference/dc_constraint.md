# Constraint: the sign of the adjusted impacts

A constraint for
[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md):
every single-condition adjusted impact is on a stated side of no effect,
or at it.

- `"nonnegative"`: 0 or more (event impacts: an adjusted hazard ratio of
  1 or more). For impacts entered as losses (yield lost, days added,
  culling hazard ratios): no condition improves the outcome.

- `"nonpositive"`: 0 or less (event impacts: a hazard ratio of 1 or
  less). For protective factors (e.g. a vaccine) on the same scale.

- `"raw_sign"`: the side of no effect of the condition's own raw
  estimate (its row, or the pooled value of its rows; see
  `$adjusted$raw`), so the data set the direction, condition by
  condition. A condition without a raw value, or with a raw value at no
  effect, is not constrained.

## Usage

``` r
dc_constraint(
  sign = "nonnegative",
  by_condition = NULL,
  exempt = NULL,
  draws = c("auto", "targeted", "rejection"),
  margin = c(0.1, 0.25, 0.5),
  start = NULL
)
```

## Arguments

- sign:

  `"nonnegative"` (default), `"nonpositive"` or `"raw_sign"`: one value
  for every table, or a named vector by outcome with several impact
  tables (outcomes not named: `"nonnegative"`).

- by_condition:

  Signs for particular conditions, overriding `sign`: a named vector
  (condition id = sign, in every outcome), or a named list of such
  vectors by outcome, e.g. `c(VAC = "nonpositive")`.

- exempt:

  Conditions left unconstrained: condition ids (in every outcome), or a
  named list of condition ids by outcome.

- draws:

  How the draws under the constraint are made: `"auto"` (default:
  `"rejection"` when the constraint is expected to hold in at least 20%
  of ordinary draws, else `"targeted"`), `"targeted"` or `"rejection"`.
  See the section "Constraint on the sign of the adjusted impacts" of
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md).

- margin:

  For targeted draws: the regions from which the draws are proposed, as
  widenings of the linearised limits in SDs of each constrained impact
  (default `c(0.1, 0.25, 0.5)`). Most draws (70%) come from the
  narrowest region, the rest evenly from the wider ones; every draw is
  checked on the full model, and the kept draws carry importance
  weights, so the results do not depend on the margins (only the number
  of runs needed does), as long as the region where the constraint holds
  lies within the widest one. `$constraint$draws$targeted` reports the
  weight from each region; a warning follows when the widest region
  carries much of it. A single value gives one region and equal weights.

- start:

  A saved
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
  result computed with a constraint (or its
  [`dc_nearest_inputs()`](https://rasmussenphilip.github.io/deconflate/reference/dc_nearest_inputs.md)):
  the search for the nearest inputs starts from the inputs found there
  instead of the entered ones. When the model, the entered inputs and
  the constrained impacts are the same and the saved result is recent
  enough to hold the search's last linearisation (`$constraint$search`),
  the search is not repeated: one run checks that the constraint holds
  at the saved inputs. Otherwise (e.g. a sensitivity test that changes
  some inputs) the saved shifts, in SDs, are the starting point, and the
  search usually needs one or two iterations instead of several. The
  result is the same as without `start`, up to the search's tolerance.

## Value

A `dc_constraint` object.

## Details

`deconflate(constraint = "nonnegative")` is short for
`deconflate(constraint = dc_constraint("nonnegative"))`. Interactions
(combination terms) are not constrained. Under the constraint,
[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
reports the central result at the nearest inputs that satisfy it (see
[`dc_nearest_inputs()`](https://rasmussenphilip.github.io/deconflate/reference/dc_nearest_inputs.md)),
and keeps only the draws in which it holds. See the section "Constraint
on the sign of the adjusted impacts" of
[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md).

## See also

[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md),
[`dc_nearest_inputs()`](https://rasmussenphilip.github.io/deconflate/reference/dc_nearest_inputs.md)

## Examples

``` r
dc_constraint()
#> Constraint on the sign of the adjusted impacts: adjusted impacts nonnegative
#>   (event impacts: hazard ratio of 1 or more).
dc_constraint("nonnegative", by_condition = c(d3 = "nonpositive"))
#> Constraint on the sign of the adjusted impacts: adjusted impacts nonnegative
#>   (event impacts: hazard ratio of 1 or more); signs set by condition.
#> By condition: d3 nonpositive.
dc_constraint("raw_sign", exempt = "d2")
#> Constraint on the sign of the adjusted impacts: adjusted impacts on the side of
#>   no effect of each condition's raw estimate; exempt conditions.
#> Exempt: d2.
```
