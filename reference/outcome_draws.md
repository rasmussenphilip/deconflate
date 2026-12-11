# Draws of a result with several impact tables

The accepted draws of a
[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
result with several impact tables (all outcomes on the same population,
so draw `k` of every outcome comes from the same drawn prevalences and
associations). Use them to combine outcomes draw by draw, e.g. a
weighted sum of their totals, and take intervals over the draws; the
package itself does not weight or value outcomes.

## Usage

``` r
outcome_draws(result)
```

## Arguments

- result:

  A
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
  result with several impact tables (class `dc_outcomes`).

## Value

A data frame with one row per draw and quantity: `draw` (the draw's
number), `outcome`, `quantity` (`adjusted`, `contribution`, `total`,
`raw_total` and, for event outcomes, `fraction`), `condition` (the
condition or interaction; `NA` for totals), `value` and `weight` (the
draw's weight, adding up to 1 over the draws: equal, except for targeted
draws under a constraint, which carry importance weights; use them for
means and quantiles, e.g. `weighted.mean(value, weight)`). For event
outcomes, `adjusted` is the hazard ratio and `total` the attributable
risk.

## Examples

``` r
dir <- file.path(tempdir(), "outcome-draws")
dc_template(dir, overwrite = TRUE)
#> Wrote 4 files to /tmp/RtmpGBjmJX/outcome-draws
m <- dc_read_inputs(conditions = file.path(dir, "conditions.csv"),
                    associations = file.path(dir, "associations.csv"),
                    impacts = list(yield = file.path(dir, "yield.csv"),
                                   culling = file.path(dir, "culling.csv")),
                    units = c(yield = "% of yield"))
res <- deconflate(m, overall_risk = list(culling = 0.25), n_draws = 20, seed = 1)
d <- outcome_draws(res)
head(d)
#>   draw outcome quantity condition    value weight
#> 1    1   yield adjusted       LAM 3.152057   0.05
#> 2    2   yield adjusted       LAM 3.478673   0.05
#> 3    3   yield adjusted       LAM 3.584877   0.05
#> 4    4   yield adjusted       LAM 3.362059   0.05
#> 5    5   yield adjusted       LAM 2.983529   0.05
#> 6    6   yield adjusted       LAM 3.871300   0.05
# Draw by draw: the yield total and the culling attributable risk
tot <- d[d$quantity == "total", ]
wide <- reshape(tot[, c("draw", "outcome", "value")], idvar = "draw",
                timevar = "outcome", direction = "wide")
cor(wide$value.yield, wide$value.culling)
#> [1] -0.3116116
```
