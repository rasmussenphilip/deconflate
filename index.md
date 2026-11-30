# deconflate

Impact estimates are usually made one condition at a time: animals (or
people, herds, farms) with a condition are compared with those without
it. But conditions co-occur, so each estimate partly carries the impacts
of the conditions associated with it, and adding such estimates up
counts shared impacts more than once. `deconflate` adjusts
(“de-conflates”) the estimates so that they can be aggregated without
double counting.

A *condition* is anything a unit has or has not and that can co-occur
with others: a disease, a management practice, a housing system, a trait
or an exposure. Nothing in the model is specific to disease or health,
and impacts can be losses or gains.

The package develops the conditional probability model of Rasmussen et
al. (2022, *Prev. Vet. Med.* 203:105617,
[doi:10.1016/j.prevetmed.2022.105617](https://doi.org/10.1016/j.prevetmed.2022.105617)),
applied to global dairy cattle diseases in Rasmussen et al. (2024, *J.
Dairy Sci.* 107:6945–6970,
[doi:10.3168/jds.2023-24626](https://doi.org/10.3168/jds.2023-24626)).
The package is archived on Zenodo
([doi:10.5281/zenodo.24689098](https://doi.org/10.5281/zenodo.24689098),
all versions; version 1.0.0:
[doi:10.5281/zenodo.24689099](https://doi.org/10.5281/zenodo.24689099)).
To cite it, see `citation("deconflate")`.

## Installation

``` r

install.packages("remotes")
remotes::install_github("rasmussenphilip/deconflate")
library(deconflate)
?deconflate
```

The package needs only R (\>= 4.1.0) and the base packages that come
with it. Optional: `lpSolve` (an exact feasibility check,
`check_feasibility(method = "lp")`) and `testthat` (the tests).

## How it works

A model has three kinds of input, each a CSV file (with any name) or a
data frame:

- **conditions:** prevalences or incidences;
- **associations:** odds ratios, risk ratios, risk differences and the
  like, about pairs, combinations or subgroups, crude or adjusted;
- **impacts:** one table per outcome (e.g. milk yield, fertility and
  culling), crude or adjusted, about single conditions or combinations,
  within subgroups or not; several studies of one quantity are pooled.

[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
fits one joint distribution of all combinations of conditions that
matches every prevalence and association (the one with maximum entropy,
i.e. no structure beyond what the inputs require), then solves every
impact row together for each condition’s own impact and the
interactions. Pairs that no study describes are unknown and filled in by
the fit, not set to “unrelated”.

Impacts can be additive (in any units), multiplicative or on a logit
scale, or events (hazard ratios, rate ratios, risk ratios, odds ratios
or risk differences of e.g. culling, through a snapshot hazard model
with the risk attributable to the conditions). Several outcomes are
adjusted on one population with shared draws.

Results include each condition’s adjusted impact and its contribution to
the total (Shapley values, so that interactions are shared and the
contributions add up). When inputs carry distributions,
[`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
reports the mean, median, interquartile range and 95% interval of the
draws.

## Example

``` r

library(deconflate)

# A set of input files to start from
dir <- file.path(tempdir(), "my-inputs")
dc_template(dir)
m <- dc_read_inputs(conditions = file.path(dir, "conditions.csv"),
                    associations = file.path(dir, "associations.csv"),
                    impacts = list(yield = file.path(dir, "yield.csv"),
                                   culling = file.path(dir, "culling.csv")),
                    units = c(yield = "% of yield"))
res <- deconflate(m, overall_risk = list(culling = 0.25), n_draws = 200, seed = 1)
res
contribution_table(res)

# A small example typed in R: three conditions
res2 <- deconflate(example_supplement())
sensitivity(res2)                # which inputs matter, entered or not
plot(res2, type = "contributions")
```

## Features

- **Inputs:**
  [`dc_read_inputs()`](https://rasmussenphilip.github.io/deconflate/reference/dc_read_inputs.md)
  reads CSV files or data frames and reports every problem at once
  ([`dc_check_inputs()`](https://rasmussenphilip.github.io/deconflate/reference/dc_check_inputs.md));
  uncertain values carry their distribution in their own columns. In R:
  [`dc_conditions()`](https://rasmussenphilip.github.io/deconflate/reference/dc_conditions.md),
  [`dc_associations()`](https://rasmussenphilip.github.io/deconflate/reference/dc_associations.md),
  [`dc_impacts()`](https://rasmussenphilip.github.io/deconflate/reference/dc_impacts.md),
  [`dc_population()`](https://rasmussenphilip.github.io/deconflate/reference/dc_population.md)
  and
  [`dc_model()`](https://rasmussenphilip.github.io/deconflate/reference/dc_model.md).
- **Adjustment:**
  [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md),
  with interactions, pooling of several rows per quantity (random or
  fixed effects), already-adjusted estimates, partial pooling of unknown
  associations and interactions, groups of conditions, and a diagnosis
  of inputs that conflict.
- **Conflicting inputs and known signs:** conflicts are shown rather
  than hidden. Where the sign of an impact is known,
  [`dc_constraint()`](https://rasmussenphilip.github.io/deconflate/reference/dc_constraint.md)
  imposes it as an explicit, optional assumption, per condition (a loss,
  a gain, or the sign of the raw estimate): the package finds the inputs
  nearest to those entered at which it holds, reports which inputs had
  to move and how far, and draws the intervals from the input
  distributions updated by the assumption.
- **Uncertainty, sensitivity and thresholds:** intervals from draws of
  the inputs (`n_draws`, on several cores with `cores`);
  [`sensitivity()`](https://rasmussenphilip.github.io/deconflate/reference/sensitivity.md)
  ranks the inputs that matter, entered or not;
  [`threshold()`](https://rasmussenphilip.github.io/deconflate/reference/threshold.md)
  and
  [`threshold_prob()`](https://rasmussenphilip.github.io/deconflate/reference/threshold_prob.md)
  find where a ranking, a sign or a total changes, and how likely that
  is.
- **Validation and plots:**
  [`simulate_raw_impacts()`](https://rasmussenphilip.github.io/deconflate/reference/simulate_raw_impacts.md)
  shows what studies would report given true impacts;
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
  [`plot_data()`](https://rasmussenphilip.github.io/deconflate/reference/plot_data.md)
  for results, sensitivity and thresholds.

## Funding

Co-funded by the European Union (European Partnership on Animal Health
and Welfare, EUPAHW, grant agreement 101136346). Views and opinions
expressed are however those of the author(s) only and do not necessarily
reflect those of the European Union or the European Research Executive
Agency. Neither the European Union nor the granting authority can be
held responsible for them.

## Getting help

See
[`?deconflate`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
and the help pages it links to. Worked examples across livestock
sectors, human health and conditions outside health will follow with a
forthcoming paper. Questions and problems: [GitHub
issues](https://github.com/rasmussenphilip/deconflate/issues).
