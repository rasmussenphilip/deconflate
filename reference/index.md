# Package index

## Describing the population and impacts

- [`dc_conditions()`](https://rasmussenphilip.github.io/deconflate/reference/dc_conditions.md)
  : Describe the conditions in a system
- [`dc_associations()`](https://rasmussenphilip.github.io/deconflate/reference/dc_associations.md)
  : Describe associations between conditions
- [`dc_population()`](https://rasmussenphilip.github.io/deconflate/reference/dc_population.md)
  : Describe the population: conditions and their associations
- [`dc_impacts()`](https://rasmussenphilip.github.io/deconflate/reference/dc_impacts.md)
  : Describe raw impact estimates
- [`dc_model()`](https://rasmussenphilip.github.io/deconflate/reference/dc_model.md)
  : Combine a population with an impact table

## Reading inputs

- [`dc_read_inputs()`](https://rasmussenphilip.github.io/deconflate/reference/dc_read_inputs.md)
  : Read model inputs from CSV files or data frames
- [`dc_check_inputs()`](https://rasmussenphilip.github.io/deconflate/reference/dc_check_inputs.md)
  : Check model input tables
- [`dc_template()`](https://rasmussenphilip.github.io/deconflate/reference/dc_template.md)
  : Write a template set of input files

## Adjustment

- [`deconflate()`](https://rasmussenphilip.github.io/deconflate/reference/deconflate.md)
  : Adjust raw impact estimates for co-occurring conditions
- [`outcome_draws()`](https://rasmussenphilip.github.io/deconflate/reference/outcome_draws.md)
  : Draws of a result with several impact tables
- [`dc_constraint()`](https://rasmussenphilip.github.io/deconflate/reference/dc_constraint.md)
  : Constraint: the sign of the adjusted impacts
- [`dc_nearest_inputs()`](https://rasmussenphilip.github.io/deconflate/reference/dc_nearest_inputs.md)
  : The nearest inputs at which the constraint holds

## Joint distribution and feasibility

- [`fit_joint()`](https://rasmussenphilip.github.io/deconflate/reference/fit_joint.md)
  : Fit the maximum-entropy distribution of condition combinations
- [`check_feasibility()`](https://rasmussenphilip.github.io/deconflate/reference/check_feasibility.md)
  : Check whether the pairwise associations are jointly feasible

## Contributions

- [`contribution_table()`](https://rasmussenphilip.github.io/deconflate/reference/contribution_table.md)
  : Contribution table
- [`summary(`*`<dc_outcomes>`*`)`](https://rasmussenphilip.github.io/deconflate/reference/summary.dc_result.md)
  [`summary(`*`<dc_result>`*`)`](https://rasmussenphilip.github.io/deconflate/reference/summary.dc_result.md)
  [`summary(`*`<dc_event_result>`*`)`](https://rasmussenphilip.github.io/deconflate/reference/summary.dc_result.md)
  : Summarise an adjustment result

## Uncertainty

- [`dist_fixed()`](https://rasmussenphilip.github.io/deconflate/reference/distributions.md)
  [`dist_normal()`](https://rasmussenphilip.github.io/deconflate/reference/distributions.md)
  [`dist_lognormal()`](https://rasmussenphilip.github.io/deconflate/reference/distributions.md)
  [`dist_lognormal_ci()`](https://rasmussenphilip.github.io/deconflate/reference/distributions.md)
  [`dist_beta()`](https://rasmussenphilip.github.io/deconflate/reference/distributions.md)
  [`dist_pert()`](https://rasmussenphilip.github.io/deconflate/reference/distributions.md)
  [`dist_pert_mean()`](https://rasmussenphilip.github.io/deconflate/reference/distributions.md)
  [`dist_uniform()`](https://rasmussenphilip.github.io/deconflate/reference/distributions.md)
  [`dist_mixture()`](https://rasmussenphilip.github.io/deconflate/reference/distributions.md)
  : Input distributions

## Sensitivity and thresholds

- [`sensitivity()`](https://rasmussenphilip.github.io/deconflate/reference/sensitivity.md)
  : Sensitivity of the results to entered and unknown inputs
- [`threshold()`](https://rasmussenphilip.github.io/deconflate/reference/threshold.md)
  : Threshold search: where does a conclusion change?
- [`threshold_prob()`](https://rasmussenphilip.github.io/deconflate/reference/threshold_prob.md)
  : Probabilistic thresholds: how likely is a conclusion as an input
  varies?

## Plots

- [`plot(`*`<dc_outcomes>`*`)`](https://rasmussenphilip.github.io/deconflate/reference/plots.md)
  [`plot(`*`<dc_result>`*`)`](https://rasmussenphilip.github.io/deconflate/reference/plots.md)
  [`plot(`*`<dc_event_result>`*`)`](https://rasmussenphilip.github.io/deconflate/reference/plots.md)
  [`plot(`*`<dc_sensitivity>`*`)`](https://rasmussenphilip.github.io/deconflate/reference/plots.md)
  [`plot(`*`<dc_threshold>`*`)`](https://rasmussenphilip.github.io/deconflate/reference/plots.md)
  [`plot(`*`<dc_threshold_set>`*`)`](https://rasmussenphilip.github.io/deconflate/reference/plots.md)
  [`plot(`*`<dc_threshold_prob>`*`)`](https://rasmussenphilip.github.io/deconflate/reference/plots.md)
  : Plots
- [`plot_data()`](https://rasmussenphilip.github.io/deconflate/reference/plot_data.md)
  : Data of a plot

## Examples and validation

- [`example_supplement()`](https://rasmussenphilip.github.io/deconflate/reference/example_supplement.md)
  : Worked example from the Supplementary File of Rasmussen et al.
  (2022)
- [`simulate_raw_impacts()`](https://rasmussenphilip.github.io/deconflate/reference/simulate_raw_impacts.md)
  : Simulate the raw impacts that studies would report
