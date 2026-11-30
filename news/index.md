# Changelog

## deconflate 1.0.0

First public release.

- One model for the impact estimates of co-occurring conditions: the
  maximum-entropy joint distribution of the conditions that matches
  every prevalence and association row, and the condition impacts and
  interactions that reproduce every impact row (exactly, or by weighted
  least squares).
- Inputs as CSV files or data frames
  ([`dc_read_inputs()`](https://rasmussenphilip.github.io/deconflate/reference/dc_read_inputs.md),
  [`dc_check_inputs()`](https://rasmussenphilip.github.io/deconflate/reference/dc_check_inputs.md),
  [`dc_template()`](https://rasmussenphilip.github.io/deconflate/reference/dc_template.md))
  or built in R
  ([`dc_conditions()`](https://rasmussenphilip.github.io/deconflate/reference/dc_conditions.md),
  [`dc_associations()`](https://rasmussenphilip.github.io/deconflate/reference/dc_associations.md),
  [`dc_impacts()`](https://rasmussenphilip.github.io/deconflate/reference/dc_impacts.md),
  [`dc_population()`](https://rasmussenphilip.github.io/deconflate/reference/dc_population.md),
  [`dc_model()`](https://rasmussenphilip.github.io/deconflate/reference/dc_model.md)):
  crude or adjusted rows, about pairs, combinations or subgroups;
  several studies of one quantity pooled with random effects; estimates
  already adjusted for the other conditions.
- Additive, multiplicative and logit impacts, and event impacts (hazard
  ratios, rate ratios, risk ratios, odds ratios, risk differences)
  through a snapshot hazard model with the attributable risk.
- Several outcomes adjusted on one population with shared draws
  ([`outcome_draws()`](https://rasmussenphilip.github.io/deconflate/reference/outcome_draws.md)).
- Contributions by Shapley values; groups of conditions; partial pooling
  of unknown associations and interactions.
- Uncertainty: draws of the input distributions, with the mean, median,
  interquartile range and 95% interval of every result; draws can run on
  several cores (`cores`), with identical results whatever the number of
  cores.
- Conflicting inputs: a diagnosis of the inputs behind adjusted impacts
  that change sign, and an optional constraint on the sign of the
  adjusted impacts, set per condition
  ([`dc_constraint()`](https://rasmussenphilip.github.io/deconflate/reference/dc_constraint.md)):
  the nearest inputs at which it holds
  ([`dc_nearest_inputs()`](https://rasmussenphilip.github.io/deconflate/reference/dc_nearest_inputs.md)),
  and draws of the input distributions given the constraint (targeted
  draws from several regions with importance weights).
- Sensitivity and thresholds:
  [`sensitivity()`](https://rasmussenphilip.github.io/deconflate/reference/sensitivity.md),
  [`threshold()`](https://rasmussenphilip.github.io/deconflate/reference/threshold.md),
  [`threshold_prob()`](https://rasmussenphilip.github.io/deconflate/reference/threshold_prob.md);
  feasibility checks
  ([`check_feasibility()`](https://rasmussenphilip.github.io/deconflate/reference/check_feasibility.md));
  simulation of what studies would report
  ([`simulate_raw_impacts()`](https://rasmussenphilip.github.io/deconflate/reference/simulate_raw_impacts.md));
  plots and their data
  ([`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`plot_data()`](https://rasmussenphilip.github.io/deconflate/reference/plot_data.md)).
