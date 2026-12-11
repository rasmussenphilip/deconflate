# Read model inputs from CSV files or data frames

Builds a model
([`dc_model()`](https://rasmussenphilip.github.io/deconflate/reference/dc_model.md))
from the conditions, their associations and an impact table, or a named
list of impact tables (one per outcome). Each table can be a path to a
CSV file (with any name) or a data frame typed in R. Values with a
distribution (see Uncertainty) are kept in the model, and
[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
uses them to compute intervals.
[`dc_template()`](https://rasmussenphilip.github.io/deconflate/reference/dc_template.md)
writes an example set to start from.

## Usage

``` r
dc_read_inputs(
  conditions,
  associations = NULL,
  impacts,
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

A
[`dc_model()`](https://rasmussenphilip.github.io/deconflate/reference/dc_model.md)
(with several impact tables, a `dc_outcomes_model`; see
[`dc_model()`](https://rasmussenphilip.github.io/deconflate/reference/dc_model.md)),
with the distributions of uncertain values in `$distributions` (keyed by
table and row, e.g. `"associations:3"`) and any notes from the checks in
attribute `"problems"`. If the checks find errors, `dc_read_inputs()`
stops with an error of class `deconflate_input_problems`; its field
`problems` is the full table of problems, in the form
[`dc_check_inputs()`](https://rasmussenphilip.github.io/deconflate/reference/dc_check_inputs.md)
uses. Notes are shown as a message (class `deconflate_input_notes`, with
the same `problems` field), which
[`suppressMessages()`](https://rdrr.io/r/base/message.html) hides.

## Details

All tables are checked before anything is built, and every problem is
reported at once, with its table, row and column (row 1 is the first row
below the header).
[`dc_check_inputs()`](https://rasmussenphilip.github.io/deconflate/reference/dc_check_inputs.md)
runs the same checks without stopping.

For several outcomes (e.g. milk yield and calving interval), keep one
impact table per outcome and give them as a named list
(`impacts = list(milk = "yield.csv", calving = "calving.csv")`):
[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
then adjusts every outcome on one population, with shared draws.

## Columns

Column names are not case-sensitive. Optional columns can be left out or
left empty; unrecognised columns are ignored (with a note). Every table
can have a `note` column for free text (e.g. the source of a value),
which the package never uses. In every table, `condition` (and
`associated_with`) take a condition id or a combination of ids separated
by `;` (e.g. `MAS;SCK`), and `among` takes a subgroup (`SCK`, `no SCK`,
`SCK;no MET`, or `no others`).

**conditions** (one row per condition; whole-population values only):
`condition`, `value` (required); `measure` (`prevalence` (default),
`probability` or `incidence_rate`, converted with `1 - exp(-value)`),
`note`. Ids must not contain `|`, `;` or `:` or start with `no `; `all`
and `others` are reserved. Prevalences, probabilities, associations,
impacts and the overall risk must all refer to the same period (e.g. a
lactation or a year) and population.

**associations** (one row per estimate; any row about two or more
conditions): `condition`, `value` (required); `associated_with`,
`among`, `adjusted_for`, `measure` (`OR` (default), `RR`, `RD`, `phi`,
`prevalence` or `OR_ratio`), `study` (identifies the row in `$estimates`
and the diagnosis), `note`. See
[`dc_associations()`](https://rasmussenphilip.github.io/deconflate/reference/dc_associations.md)
for what each row means. Pairs that no row mentions are unknown: the
model fills in their association. An odds ratio of 1 states that two
conditions are unrelated. Several rows about the same association are
pooled.

**impacts** (one row per estimate): `condition`, `value` (required);
`among`, `adjusted_for`, `measure`, `study`, `note`. Every condition
needs a row of its own; a row for a combination (e.g. `SCK;SCM`) adds an
interaction to the model, and a combination adjusted for `all` is the
interaction itself. See
[`dc_impacts()`](https://rasmussenphilip.github.io/deconflate/reference/dc_impacts.md).
Without a `measure` column the impacts are additive, in any units (the
same for every row; results come back in those units). With a `measure`
column they are event impacts: every row needs a measure (`HR`,
`rate_ratio`, `RR`, `OR` or `RD`), and they are adjusted with
[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
(with the overall or baseline risk). What the impacts are about and
their units are not columns: give them as `outcome` and `units` (see
Arguments).

Files in the layout of earlier versions (columns `id` and `type`,
`condition1` and `condition2`, `estimand`; three-way and interaction
files) are reported with what to change. The columns `label` (of the
conditions and associations tables), `time_horizon`,
`reference_population` and `source` are no longer read: files with them
still load, with a note. The columns `outcome`, `label` and `units` of
an impact table are no longer read either (a note says which arguments
to use instead), but a table whose rows have different outcomes or units
is an error.

## Uncertainty

Every table can have the columns `dist` and `p1`-`p4`. A row with a
`dist` has an uncertain value:
[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
draws it from its distribution (`n_draws`), while `value` gives the
central estimate. A row with an empty `dist` is a fixed point value
(and, when a condition or association has several rows, an exact one),
so point values and uncertain values can be mixed freely. Values are
drawn on the scale they were entered on (e.g. an incidence rate, an odds
ratio, a hazard ratio or a percent impact). A point value outside the
support of its distribution is noted. Distributions and their
parameters:

|  |  |  |  |  |
|----|----|----|----|----|
| `dist` | `p1` | `p2` | `p3` | `p4` |
| `fixed` | value |  |  |  |
| `normal` | mean | sd | lower bound (optional) | upper bound (optional) |
| `lognormal` | meanlog | sdlog |  |  |
| `lognormal_ci` | estimate | lower CI | upper CI | level (default 0.95) |
| `beta` | shape1 | shape2 | min (default 0) | max (default 1) |
| `pert` | min | mode | max | lambda (default 4) |
| `pert_mean` | min | mean | max | lambda (default 4) |
| `uniform` | min | max |  |  |

## Examples

``` r
dir <- file.path(tempdir(), "deconflate-inputs")
dc_template(dir, overwrite = TRUE)
#> Wrote 4 files to /tmp/RtmpGBjmJX/deconflate-inputs
m <- dc_read_inputs(conditions = file.path(dir, "conditions.csv"),
                    associations = file.path(dir, "associations.csv"),
                    impacts = file.path(dir, "yield.csv"),
                    outcome = "milk yield loss", units = "% of yield")
m
#> <dc_model>
#>   Conditions: 3 (LAM, SCK, MET)
#>   Association rows: 3 (OR: 3)
#>   Condition pairs: 3 (3 with a crude pair row, 0 unknown)
#>   Impacts: milk yield loss [% of yield] (additive)
#>   Impact rows: 3 (0 adjusted, 0 within subgroups)
#>   Uncertain inputs (with a distribution): 4
deconflate(m, n_draws = 0)
#> <dc_result> pairwise shortcut; milk yield loss [% of yield]
#> 
#>  condition  raw adjusted  change contribution  share
#>        LAM 4.81     2.87  -0.403        0.718  0.179
#>        SCK 8.40     7.82 -0.0692         2.98  0.742
#>        MET 5.61     3.17  -0.435        0.317 0.0789
#> 
#> Total: raw (conditions unrelated) 4.97; adjusted 4.02; reduction 0.191.
#> 
#> Notes:
#> * 4 inputs have a distribution, but n_draws = 0: the results are point
#>   estimates without intervals.

# The same kind of tables typed in R
m2 <- dc_read_inputs(
  conditions = data.frame(condition = c("d1", "d2"), value = c(0.10, 0.15)),
  associations = data.frame(condition = "d1", associated_with = "d2", value = 2),
  impacts = data.frame(condition = c("d1", "d2"), value = c(2.5, 5)),
  units = "% of yield"
)
deconflate(m2)
#> <dc_result> pairwise shortcut [% of yield]
#> 
#>  condition  raw adjusted  change contribution share
#>         d1 2.50     1.99  -0.204        0.199 0.215
#>         d2 5.00     4.85 -0.0296        0.728 0.785
#> 
#> Total: raw (conditions unrelated) 1.00; adjusted 0.927; reduction 0.0733.
#> 
#> Notes:
#> * No input has a distribution, so no draws were run: the results are point
#>   estimates.
```
