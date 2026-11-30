# Write a template set of input files

Writes an example set of input files to a folder, to edit and read back
with
[`dc_read_inputs()`](https://rasmussenphilip.github.io/deconflate/reference/dc_read_inputs.md).
The values are illustrative. Some values have a distribution in their
row (columns `dist` and `p1`-`p4`); the others are point values. The
files are:

## Usage

``` r
dc_template(dir, overwrite = FALSE)
```

## Arguments

- dir:

  Folder to write to (created if needed).

- overwrite:

  Overwrite existing files?

## Value

The file paths, invisibly.

## Details

- `conditions.csv`: three conditions (dairy diseases);

- `associations.csv`: their associations (odds ratios);

- `yield.csv`: additive impacts on milk yield, in percent of yield (any
  units can be used; give them with `dc_read_inputs(units = )`);

- `culling.csv`: event impacts on culling (hazard ratios and a risk
  ratio), for `deconflate(..., overall_risk = ...)`.

## Examples

``` r
dir <- file.path(tempdir(), "my-inputs")
dc_template(dir, overwrite = TRUE)
#> Wrote 4 files to /tmp/RtmpbjBafT/my-inputs
yield <- dc_read_inputs(conditions = file.path(dir, "conditions.csv"),
                        associations = file.path(dir, "associations.csv"),
                        impacts = file.path(dir, "yield.csv"),
                        outcome = "milk yield loss", units = "% of yield")
deconflate(yield, n_draws = 200, seed = 1)
#> <dc_result> pairwise shortcut; milk yield loss [% of yield]
#> 
#>  condition  raw adjusted lower upper  change contribution  share
#>        LAM 4.81     2.87 0.600  4.70  -0.403        0.718  0.179
#>        SCK 8.40     7.82  5.47  10.1 -0.0692         2.98  0.742
#>        MET 5.61     3.17  2.30  4.01  -0.435        0.317 0.0789
#> 
#> Total: raw (conditions unrelated) 4.97; adjusted 4.02 (95% interval 3.11 to
#>   4.93); reduction 0.191.
#> 95% intervals from 200 draws (0 rejected; random sampling; seed 1).
culling <- dc_read_inputs(conditions = file.path(dir, "conditions.csv"),
                          associations = file.path(dir, "associations.csv"),
                          impacts = file.path(dir, "culling.csv"), outcome = "culling")
deconflate(culling, overall_risk = 0.25, n_draws = 0)
#> <dc_event_result> culling; snapshot
#> 
#>  condition measure  raw adjusted  change contribution  share
#>        LAM      HR 1.74     1.51  -0.130       0.0223  0.304
#>        SCK      HR 1.92     1.78 -0.0719       0.0471  0.642
#>        MET      RR 1.45     1.20  -0.187      0.00394 0.0537
#> 
#> Overall risk 0.250; condition-free risk 0.177; attributable to condition
#>   0.0733, 0.293 of the overall risk; raw attributable risk (conditions
#>   unrelated) 0.0892.
#> 
#> Notes:
#> * 3 inputs have a distribution, but n_draws = 0: the results are point
#>   estimates without intervals.
```
