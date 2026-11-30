# Worked example from the Supplementary File of Rasmussen et al. (2022)

Three hypothetical conditions with prevalences 0.10, 0.15 and 0.20,
yield impacts of 2.5%, 5% and 7.5% (entered in percent, so results are
in percent), and odds ratios of 2 (d1:d2), 1 (d1:d3) and 3 (d2:d3). The
observed mean yield in the example is 10,000 units per animal per year.

## Usage

``` r
example_supplement()
```

## Value

A
[`dc_model()`](https://rasmussenphilip.github.io/deconflate/reference/dc_model.md).

## Examples

``` r
deconflate(example_supplement())
#> <dc_result> pairwise shortcut; yield [%]
#> 
#>  condition  raw adjusted  change contribution share
#>         d1 2.50     2.14  -0.143        0.214 0.102
#>         d2 5.00     3.39  -0.323        0.508 0.241
#>         d3 7.50     6.93 -0.0754         1.39 0.658
#> 
#> Total: raw (conditions unrelated) 2.50; adjusted 2.11; reduction 0.156.
#> 
#> Notes:
#> * No input has a distribution, so no draws were run: the results are point
#>   estimates.
```
