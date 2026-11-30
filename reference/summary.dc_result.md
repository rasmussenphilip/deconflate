# Summarise an adjustment result

The full report of a
[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
result, in sections that each fit the console: the impacts, (event
impacts: the risk of a unit with only these conditions), the
contributions, the totals, the ranks over the draws, the diagnostics and
the notes. `print(result)` gives the short overview;
[`contribution_table()`](https://rasmussenphilip.github.io/deconflate/reference/contribution_table.md)
the table for export.

## Usage

``` r
# S3 method for class 'dc_outcomes'
summary(object, ...)

# S3 method for class 'dc_result'
summary(object, ...)

# S3 method for class 'dc_event_result'
summary(object, ...)
```

## Arguments

- object:

  A
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
  result.

- ...:

  Unused.

## Value

A `summary.dc_result` list with `method`, `outcome`, `units`, `event`,
`impacts` (one row per condition and interaction: raw, adjusted,
interval, change and, when some term has several rows, `rows`), `alone`
(event impacts: `risk_alone`, `rr_alone`, `rd_alone`), `contributions`
(per condition: `contribution` with `lower` and `upper`, `main`,
`interaction`, `share`), `groups` and `group_ranks` (with
`deconflate(groups = )`; see
[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)),
`totals` (one row per quantity: `quantity`, `value` (the central value),
`lower`, `upper` (the 95% interval of the draws), `mean`, `median`,
`q25`, `q75` (the mean, median and quartiles of the draws; for the
adjusted total or attributable risk only, `NA` elsewhere); additive
impacts: raw total, adjusted total, interactions and the reduction;
event impacts: overall, condition-free, attributable and raw
attributable risk, the attributable fraction, the reduction and, when
the Shapley allocation is incomplete, the part not allocated), `ranks`
(with draws: how often each condition ranks 1st, 2nd, ... by
contribution, and its mean rank; see `$ranks` of
[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)),
`diagnostics` (lines of text) and `notes`.
