# deconflate 1.0.0

First public release.

* One model for the impact estimates of co-occurring conditions: the maximum-entropy joint distribution of the conditions that matches every prevalence and association row, and the condition impacts and interactions that reproduce every impact row (exactly, or by weighted least squares).
* Inputs as CSV files or data frames (`dc_read_inputs()`, `dc_check_inputs()`, `dc_template()`) or built in R (`dc_conditions()`, `dc_associations()`, `dc_impacts()`, `dc_population()`, `dc_model()`): crude or adjusted rows, about pairs, combinations or subgroups; several studies of one quantity pooled with random effects; estimates already adjusted for the other conditions.
* Additive, multiplicative and logit impacts, and event impacts (hazard ratios, rate ratios, risk ratios, odds ratios, risk differences) through a snapshot hazard model with the attributable risk.
* Several outcomes adjusted on one population with shared draws (`outcome_draws()`).
* Contributions by Shapley values; groups of conditions; partial pooling of unknown associations and interactions.
* Uncertainty: draws of the input distributions, with the mean, median, interquartile range and 95% interval of every result; draws can run on several cores (`cores`), with identical results whatever the number of cores.
* Conflicting inputs: a diagnosis of the inputs behind adjusted impacts that change sign, and an optional constraint on the sign of the adjusted impacts, set per condition (`dc_constraint()`): the nearest inputs at which it holds (`dc_nearest_inputs()`), and draws of the input distributions given the constraint (targeted draws from several regions with importance weights).
* Sensitivity and thresholds: `sensitivity()`, `threshold()`, `threshold_prob()`; feasibility checks (`check_feasibility()`); simulation of what studies would report (`simulate_raw_impacts()`); plots and their data (`plot()`, `plot_data()`).
