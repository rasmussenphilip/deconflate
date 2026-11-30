# Contribution table

One row per condition with the raw estimate (of its row, when it has
exactly one), the adjusted value and the condition's contribution to the
total, at full precision, for export. The columns are the same for every
result of a model (intervals are `NA` without draws), so a script that
writes the table out does not depend on the run. Interactions are in the
result's `adjusted` table; their contributions are shared among their
conditions here.

## Usage

``` r
contribution_table(result)
```

## Arguments

- result:

  A
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
  result.

## Value

A data frame with the columns `condition`, (event impacts: `measure`),
`raw`, `adjusted`, `adjusted_lower`, `adjusted_upper`, `adjusted_mean`,
`adjusted_median`, `adjusted_q25`, `adjusted_q75`, `change`, (event
impacts: `risk_alone`, `rr_alone`, `rd_alone`), `raw_contribution`,
`contribution`, `contribution_lower`, `contribution_upper`,
`contribution_mean`, `contribution_median`, `contribution_q25`,
`contribution_q75`, `main`, `interaction`, `share` and `group` (with
`deconflate(groups = )`: the condition's group, else `NA`). `adjusted`
and `contribution` are the central values (at the central inputs, or at
the nearest inputs under a constraint); `_lower` and `_upper` the 95%
interval of the draws; `_mean`, `_median`, `_q25` and `_q75` the mean,
median and quartiles of the draws (`NA` without draws).

## Details

- Additive impacts: the contribution to the aggregate (its Shapley
  value, including any interaction share), in the units of the impacts.

- Event impacts: the adjusted hazard ratio (`adjusted`), the risk of an
  unit with only this condition and its risk ratio and risk difference
  against the condition-free group, the relative change from the raw
  estimate (on the raw estimate's measure), and the condition's share of
  the risk attributable to condition (`contribution`: Shapley
  allocation, as a proportion of units).

`raw_contribution` is the condition's contribution with the conditions
unrelated (the same model without association rows; these add up to the
raw total or raw attributable risk).

In both cases the contribution is split into the condition's own part
(`main`: its Shapley value with the interactions set to zero) and its
share of the interactions (`interaction`: the rest; for event impacts it
also holds the small changes the interaction terms make, through
non-additive risks, to conditions outside them). `share` is the
contribution as a fraction of the total.

## Examples

``` r
contribution_table(deconflate(example_supplement()))
#>   condition raw adjusted adjusted_lower adjusted_upper adjusted_mean
#> 1        d1 2.5 2.143250             NA             NA            NA
#> 2        d2 5.0 3.387080             NA             NA            NA
#> 3        d3 7.5 6.934209             NA             NA            NA
#>   adjusted_median adjusted_q25 adjusted_q75      change raw_contribution
#> 1              NA           NA           NA -0.14269981             0.25
#> 2              NA           NA           NA -0.32258408             0.75
#> 3              NA           NA           NA -0.07543874             1.50
#>   contribution contribution_lower contribution_upper contribution_mean
#> 1    0.2143250                 NA                 NA                NA
#> 2    0.5080619                 NA                 NA                NA
#> 3    1.3868419                 NA                 NA                NA
#>   contribution_median contribution_q25 contribution_q75      main interaction
#> 1                  NA               NA               NA 0.2143250           0
#> 2                  NA               NA               NA 0.5080619           0
#> 3                  NA               NA               NA 1.3868419           0
#>       share group
#> 1 0.1016130  <NA>
#> 2 0.2408757  <NA>
#> 3 0.6575113  <NA>
```
