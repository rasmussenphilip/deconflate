# Describe the conditions in a system

One row per condition: how common it is in the whole population. Rows
about two or more conditions (associations, combinations, prevalences
within subgroups) belong in
[`dc_associations()`](https://rasmussenphilip.github.io/deconflate/reference/dc_associations.md).

## Usage

``` r
dc_conditions(
  condition,
  value,
  measure = "prevalence",
  note = NA_character_,
  ...
)
```

## Arguments

- condition:

  Character vector of unique condition ids (no `|`, `;` or `:`; `"all"`
  and `"others"` are reserved).

- value:

  Numeric vector of condition occurrence values, interpreted according
  to `measure`.

- measure:

  Character, one per condition (or recycled):

  - `"prevalence"`: proportion of units affected at a representative
    point in time (used as the probability directly).

  - `"probability"`: probability of at least one case within the period
    (used directly).

  - `"incidence_rate"`: expected number of cases per unit within the
    period (e.g. `0.48` for 48 cases per 100 lactations). Converted to a
    probability assuming Poisson-distributed events, `1 - exp(-value)`,
    as in Rasmussen et al. (2024), eq. 1.

- note:

  Optional free text (e.g. the source of the value); never used by the
  package.

- ...:

  Not used. Arguments of earlier versions give a message: `label`,
  `time_horizon`, `reference_population` and `source` are ignored (put
  free text in `note`).

## Value

A `dc_conditions` data frame with the converted probability in column
`prob` and the inputs retained.

## Details

Probabilities, associations, impacts and the overall risk must all refer
to the same period (for example a lactation or a year) and the same
population.

## Examples

``` r
dc_conditions(c("SCK", "PTB"), c(0.4789, 0.1001),
            measure = c("incidence_rate", "prevalence"),
            note = c("per lactation", "herd prevalence"))
#>   condition      prob  value        measure            note
#> 1       SCK 0.3805356 0.4789 incidence_rate   per lactation
#> 2       PTB 0.1001000 0.1001     prevalence herd prevalence
```
