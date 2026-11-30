# Describe associations between conditions

Each row is one estimate from a study: an association between two
conditions, or between combinations of conditions, possibly within a
subgroup or adjusted for other conditions. Several rows can describe the
same association (they are pooled). Pairs that no row mentions are
unknown: the model fills in their association from the others (see
[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)).
To state that two conditions are unrelated, give the pair an odds ratio
of 1.

## Usage

``` r
dc_associations(
  condition,
  associated_with = NA_character_,
  value,
  measure = "OR",
  ...,
  among = NA_character_,
  adjusted_for = NA_character_,
  study = NA_character_,
  note = NA_character_
)
```

## Arguments

- condition, associated_with:

  Condition ids or combinations (`"a;b"`).

- value:

  Numeric association values (required).

- measure:

  Character, one per row or recycled (see What a row means).

- ...:

  Not used (arguments of earlier versions give a message; `source` is
  ignored: put free text in `note`). The arguments after it must be
  named.

- among:

  Optional subgroups (see What a row means).

- adjusted_for:

  Optional adjustment sets (see What a row means).

- study:

  Optional study label: identifies the row in `$estimates` and the
  diagnosis.

- note:

  Optional free text (e.g. the citation); never used by the package.

## Value

A `dc_associations` data frame (with the row number of each row in
column `row`).

## What a row means

`condition` (G) is the outcome and `associated_with` (H) the comparison:
the group with all of H against the group with none of H (for one
condition, with against without). Each can be one condition or a
combination, with ids separated by `";"` (e.g. `"MAS;SCK"`). `among`
narrows the population to a subgroup: ids that are present (`"SCK"`),
absent (`"no SCK"`), both (`"SCK;no MET"`), or `"no others"` (none of
the conditions not named in the row).

- `"OR"` (default), `"RR"`, `"RD"`, `"phi"`: odds ratio, risk ratio
  `P(G | H) / P(G | no H)`, risk difference and phi correlation of the
  2x2 table of G by H, within `among`.

- `"prevalence"`: `P(G | H)` within `among`; without `associated_with`,
  the prevalence of G (a combination, or a condition within a subgroup).
  The prevalence of one condition in the whole population belongs in
  [`dc_conditions()`](https://rasmussenphilip.github.io/deconflate/reference/dc_conditions.md).

- `"OR_ratio"`: the odds ratio of G and H among `among` divided by their
  odds ratio among the complement of `among` (one condition, present or
  absent): how much a third condition changes an association, as a study
  that reports stratum-specific odds ratios would give it.

`adjusted_for`: an odds ratio adjusted for other conditions of the model
(ids separated by `";"`, or `"all"` for every other condition), from a
logistic regression of G on H and those conditions, is an exact
conditional association and is used as such (G and H must be single
conditions). Names that are not conditions of the model (e.g.
`"parity"`) are factors outside the model: they are ignored, with a
note, and a row adjusted only for them is used as a crude association.

Measures are applied to the modelled population's own probabilities
("transported"): this assumes the measure is the same in the source
study and in the modelled population.

## Examples

``` r
dc_associations(c("d1", "d2"), c("d2", "d3"), c(2, 3))
#>   row condition associated_with among adjusted_for measure value study note
#> 1   1        d1              d2  <NA>         <NA>      OR     2  <NA> <NA>
#> 2   2        d2              d3  <NA>         <NA>      OR     3  <NA> <NA>
# An odds ratio within a subgroup, and how much d3 changes it
dc_associations(c("d1", "d1"), c("d2", "d2"), c(2.5, 1.8),
                measure = c("OR", "OR_ratio"), among = c("d3", "d3"))
#>   row condition associated_with among adjusted_for  measure value study note
#> 1   1        d1              d2    d3         <NA>       OR   2.5  <NA> <NA>
#> 2   2        d1              d2    d3         <NA> OR_ratio   1.8  <NA> <NA>
```
