# Plots

Plots of the results, the sensitivity analyses and the threshold
searches, in base graphics. Each plot draws the data frame that
[`plot_data()`](https://rasmussenphilip.github.io/deconflate/reference/plot_data.md)
returns for the same object and `type`, and returns it invisibly, so the
same plot can be drawn with other tools (e.g. ggplot2).

## Usage

``` r
# S3 method for class 'dc_outcomes'
plot(
  x,
  type = c("impacts", "contributions", "groups", "ranks", "group_ranks", "rows"),
  main = NULL,
  outcome = NULL,
  ...
)

# S3 method for class 'dc_result'
plot(
  x,
  type = c("impacts", "contributions", "groups", "ranks", "group_ranks", "rows"),
  main = NULL,
  ...
)

# S3 method for class 'dc_event_result'
plot(
  x,
  type = c("impacts", "contributions", "groups", "ranks", "group_ranks", "rows"),
  main = NULL,
  ...
)

# S3 method for class 'dc_sensitivity'
plot(x, n = 10, main = NULL, ...)

# S3 method for class 'dc_threshold'
plot(x, items = NULL, main = NULL, ...)

# S3 method for class 'dc_threshold_set'
plot(x, items = NULL, main = NULL, ...)

# S3 method for class 'dc_threshold_prob'
plot(x, main = NULL, ...)
```

## Arguments

- x:

  The object to plot.

- type:

  What to plot (see above).

- main:

  Optional title, instead of the one the plot chooses.

- outcome:

  For a result with several impact tables: the outcome to plot (default:
  each outcome in turn).

- ...:

  Not used.

- n:

  For
  [`sensitivity()`](https://rasmussenphilip.github.io/deconflate/reference/sensitivity.md)
  plots: the number of inputs to show.

- items:

  For threshold plots: the items to show (default all).

## Value

The plotted data
([`plot_data()`](https://rasmussenphilip.github.io/deconflate/reference/plot_data.md)),
invisibly.

## Details

- `plot(<result>, type = "impacts")`: the raw and adjusted impacts of
  each condition and interaction, with 95% intervals of the adjusted
  values when the result has draws. For event impacts, the adjusted
  hazard ratios on a log scale; raw values are shown for hazard and rate
  ratios (the other measures are on another scale).

- `type = "contributions"`: each condition's contribution to the
  aggregate (event impacts: to the attributable risk), with its interval
  and its raw contribution (the conditions unrelated).

- `type = "groups"`: the same for the groups of `deconflate(groups = )`
  (and the conditions not in a group).

- `type = "ranks"`: how often each condition ranks 1st, 2nd, ... by
  contribution over the draws (needs draws); `"group_ranks"`: the same
  for the groups.

- `type = "rows"`: each impact row as entered, with the central 95% of
  its distribution when it has one, and as the model fits it; rows the
  fit disagrees with (standardised residual of 2 or more) are marked.

- `plot(<dc_sensitivity>)`: the aggregate (or attributable risk) at each
  input's low and high value, for the inputs with the largest swings.

- `plot(<dc_threshold>)`: the compared quantity over the searched range,
  the line it is compared with, and the thresholds.

- `plot(<dc_threshold_set>)`: one panel per input, on a common y-axis.

- `plot(<dc_threshold_prob>)`: the probability that the conclusion holds
  over each input's range, and where it crosses the chosen levels.

Titles and axes use the optional `outcome` and `units` given when the
impacts were read
([`dc_read_inputs()`](https://rasmussenphilip.github.io/deconflate/reference/dc_read_inputs.md))
or built
([`dc_impacts()`](https://rasmussenphilip.github.io/deconflate/reference/dc_impacts.md));
without them they use general wording, and the axes show no unit.

## See also

[`plot_data()`](https://rasmussenphilip.github.io/deconflate/reference/plot_data.md)
for the data of each plot.

## Examples

``` r
res <- deconflate(example_supplement(), n_draws = 0)
plot(res)

plot(res, type = "contributions")

plot(sensitivity(res))

plot(threshold(res, "pair:d1:d2", c(0.2, 20), conclusion = "rank"))
```
