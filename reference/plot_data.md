# Data of a plot

The data frame that a
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of the same
object and `type` draws (see
[plots](https://rasmussenphilip.github.io/deconflate/reference/plots.md)),
in long format (one row per point, bar or line segment), to draw the
plot with other tools.

## Usage

``` r
# S3 method for class 'dc_outcomes'
plot_data(
  x,
  type = c("impacts", "contributions", "groups", "ranks", "group_ranks", "rows"),
  outcome = NULL,
  ...
)

plot_data(x, ...)

# S3 method for class 'dc_result'
plot_data(
  x,
  type = c("impacts", "contributions", "groups", "ranks", "group_ranks", "rows"),
  ...
)

# S3 method for class 'dc_event_result'
plot_data(
  x,
  type = c("impacts", "contributions", "groups", "ranks", "group_ranks", "rows"),
  ...
)

# S3 method for class 'dc_sensitivity'
plot_data(x, type = "tornado", n = Inf, ...)

# S3 method for class 'dc_threshold'
plot_data(x, type = c("curves", "thresholds"), ...)

# S3 method for class 'dc_threshold_set'
plot_data(x, type = c("curves", "thresholds"), ...)

# S3 method for class 'dc_threshold_prob'
plot_data(x, type = c("curves", "crossings"), ...)
```

## Arguments

- x:

  A
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
  result, or a result of
  [`sensitivity()`](https://rasmussenphilip.github.io/deconflate/reference/sensitivity.md),
  [`threshold()`](https://rasmussenphilip.github.io/deconflate/reference/threshold.md)
  (one input or a set of inputs) or
  [`threshold_prob()`](https://rasmussenphilip.github.io/deconflate/reference/threshold_prob.md).

- type:

  Which plot's data (see Details); the first is the default.

- outcome:

  For a result with several impact tables: one outcome (default: all,
  with an `outcome` column).

- ...:

  Not used.

- n:

  For
  [`sensitivity()`](https://rasmussenphilip.github.io/deconflate/reference/sensitivity.md)
  results: the number of inputs (largest swings first).

## Value

A data frame.

## Details

Results of
[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
(`type`):

- `"impacts"`: `term`, `kind` (`"condition"` or `"interaction"`),
  `measure` (event impacts), `raw`, `adjusted`, `lower`, `upper`
  (intervals from the draws, else `NA`) and `same_scale` (whether `raw`
  is on the scale of `adjusted`: always for additive impacts; for event
  impacts, hazard and rate ratios).

- `"contributions"`: `condition`, `raw_contribution`, `contribution`,
  `lower`, `upper`, `main`, `interaction` and `share`.

- `"groups"`: the result's `$groups` table (`group`, `conditions`,
  `raw_contribution`, `contribution`, `lower`, `upper`, `main`,
  `interaction`, `share`).

- `"ranks"`: `condition`, `rank`, `share` (of the accepted draws in
  which the condition has that rank) and `mean_rank`; `"group_ranks"`:
  the same with `group`.

- `"rows"`: one row per impact row: `row`, `term`, `among`,
  `adjusted_for`, `measure`, `study`, `value`, `lower` and `upper` (the
  2.5% and 97.5% quantiles of its distribution, when it has one),
  `fitted`, `std_residual`, `disagrees` (`|std_residual| >= 2`) and
  `log_scale` (ratios of event impacts, drawn on a log axis).

[`sensitivity()`](https://rasmussenphilip.github.io/deconflate/reference/sensitivity.md)
(`"tornado"`): `input`, `label`, `kind`, `low`, `high` (the input's
values), `total_low`, `total_high` (the aggregate or attributable risk
at them), `central` and `swing`, largest swing first.

[`threshold()`](https://rasmussenphilip.github.io/deconflate/reference/threshold.md)
(one input or a set of inputs): `"curves"`: `input`, `label`, `value`
(of the input), `item`, `quantity` (the compared quantity: the loss of
the set, the adjusted value or the difference in score), `level` (what
it is compared with) and `status` (of the grid point; `quantity` is `NA`
where it could not be evaluated); `"thresholds"`: `input`, `label`,
`item`, `status`, `threshold`, `lower`, `upper` and `level`.

[`threshold_prob()`](https://rasmussenphilip.github.io/deconflate/reference/threshold_prob.md):
`"curves"`: `input`, `label`, `value`, `item`, `probability` and `n`
(the draws used); `"crossings"`: its `crossings` table.

## Examples

``` r
res <- deconflate(example_supplement(), n_draws = 0)
plot_data(res, "contributions")
#>   condition raw_contribution contribution lower upper      main interaction
#> 1        d1             0.25    0.2143250    NA    NA 0.2143250           0
#> 2        d2             0.75    0.5080619    NA    NA 0.5080619           0
#> 3        d3             1.50    1.3868419    NA    NA 1.3868419           0
#>       share
#> 1 0.1016130
#> 2 0.2408757
#> 3 0.6575113
# The same plot with ggplot2:
# d <- plot_data(res, "contributions")
# ggplot2::ggplot(d, ggplot2::aes(contribution, reorder(condition, contribution))) +
#   ggplot2::geom_col() + ggplot2::geom_point(ggplot2::aes(raw_contribution), shape = 1)
```
