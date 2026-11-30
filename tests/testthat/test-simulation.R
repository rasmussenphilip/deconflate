# Validation against simulated populations with known effects
# (R/simulate.R). True impacts 2, 4, 6 (any units; here percent). Reference
# values from reference_v020_tests.py and reference_v020.py (the latter uses
# 0.02, 0.04, 0.06: the values here are 100 times its values).

t2_ids <- c("d1", "d2", "d3")
t2_pop <- function() supp_population()
supp_truth <- c(d1 = 2, d2 = 4, d3 = 6)
supp_raw_crude <- c(2.42130633452375, 5.40643769141281, 6.66817508583985)

test_that("simulated crude raw impacts match the Python reference", {
  pop <- t2_pop()
  raw <- simulate_raw_impacts(pop, supp_truth)
  expect_s3_class(raw, "dc_impacts")
  expect_equal(raw$condition, t2_ids)
  expect_equal(raw$value, supp_raw_crude, tolerance = 1e-9)
  expect_true(all(is.na(raw$adjusted_for)))
  expect_equal(raw$note, rep("simulated (expected)", 3))
  expect_equal(attr(raw, "kind"), "additive")
  # The order of true_impacts does not matter; a dc_model works too.
  expect_equal(simulate_raw_impacts(example_supplement(), rev(supp_truth))$value, raw$value)
  expect_equal(attr(simulate_raw_impacts(pop, supp_truth, units = "kg"), "units"), "kg")
  expect_error(simulate_raw_impacts(pop, c(2, 4, 6)), "named")
  expect_error(simulate_raw_impacts(pop, c(d1 = 2, d2 = 4)), "named")
})

test_that("the model recovers the truth (shortcut and full)", {
  pop <- t2_pop()
  m <- dc_model(pop, simulate_raw_impacts(pop, supp_truth))
  res <- deconflate(m)
  expect_equal(res$method, "pairwise shortcut")
  expect_equal(res$adjusted$adjusted, unname(supp_truth), tolerance = 1e-8)
  expect_equal(adjust_additive(m, joint = fit_joint(m))$adjusted$adjusted, unname(supp_truth), tolerance = 1e-8)
  expect_lt(res$diagnostics$max_reconstruction_residual, 1e-10)
})

test_that("adjusted_linear estimands are simulated and recovered", {
  pop <- t2_pop()
  # d1 from a regression adjusted for d2; d2 and d3 crude.
  raw <- simulate_raw_impacts(pop, supp_truth, adjusted_for = c("d2", NA, NA))
  expect_equal(raw$adjusted_for, c("d2", NA, NA))
  expect_equal(raw$value, c(1.8664808346, 5.4064376914, 6.6681750858), tolerance = 1e-9)
  res <- deconflate(dc_model(pop, raw))
  expect_equal(res$adjusted$adjusted, unname(supp_truth), tolerance = 1e-8)
  expect_equal(adjust_additive(dc_model(pop, raw), joint = fit_joint(pop))$adjusted$adjusted,
               unname(supp_truth), tolerance = 1e-8)
  # Treating the adjusted estimate as crude does not recover the truth.
  raw_as_crude <- dc_impacts(t2_ids, raw$value)
  expect_gt(abs(deconflate(dc_model(pop, raw_as_crude))$adjusted$adjusted[1] - 2), 0.1)

  # Adjusted for all other conditions: the coefficients are the true impacts.
  raw_all <- simulate_raw_impacts(pop, supp_truth, adjusted_for = "all")
  expect_equal(raw_all$value, unname(supp_truth), tolerance = 1e-9)
  res_all <- deconflate(dc_model(pop, raw_all))
  expect_equal(res_all$adjusted$adjusted, unname(supp_truth), tolerance = 1e-9)
  expect_equal(unname(res_all$conflation$A), diag(3))

  # Mixed: d1 adjusted for all, d2 crude, d3 adjusted for d1.
  raw_mix <- simulate_raw_impacts(pop, supp_truth, adjusted_for = c("all", NA, "d1"))
  expect_equal(raw_mix$value, c(2, 5.4064376914, 6.6681750858), tolerance = 1e-9)
  expect_equal(deconflate(dc_model(pop, raw_mix))$adjusted$adjusted, unname(supp_truth), tolerance = 1e-8)
})

test_that("results are in the units entered and rescale with them", {
  pop <- t2_pop()
  raw <- simulate_raw_impacts(pop, supp_truth)
  raw_k <- simulate_raw_impacts(pop, 1000 * supp_truth, units = "kg")
  expect_equal(raw_k$value, 1000 * raw$value, tolerance = 1e-10)
  res <- deconflate(dc_model(pop, raw))
  res_k <- deconflate(dc_model(pop, raw_k))
  expect_equal(res_k$adjusted$adjusted, 1000 * res$adjusted$adjusted, tolerance = 1e-10)
  expect_equal(res_k$adjusted$adjusted, 1000 * unname(supp_truth), tolerance = 1e-8)
  expect_equal(res_k$totals$adjusted_total, 1000 * res$totals$adjusted_total, tolerance = 1e-10)
  expect_equal(res_k$units, "kg")
})

test_that("the model recovers the truth with interactions", {
  pop <- t2_pop()
  ints <- c("d1;d2" = 1, "d2;d3" = 1.5)
  raw <- simulate_raw_impacts(pop, supp_truth, interactions = ints)
  # One crude row per condition and per interaction (both against neither).
  expect_equal(raw$condition, c(t2_ids, "d1;d2", "d2;d3"))
  expect_equal(raw$value[1:3], c(2.71461919006052, 6.13690367592731, 7.11667734693017), tolerance = 1e-9)
  res <- deconflate(dc_model(pop, raw))
  expect_equal(res$method, "full model")
  expect_equal(res$adjusted$adjusted, c(unname(supp_truth), 1, 1.5), tolerance = 1e-8)
  expect_lt(res$diagnostics$max_reconstruction_residual, 1e-10)
  expect_equal(res$totals$adjusted_total, 2.1095698976771753, tolerance = 1e-8)
  expect_equal(res$contributions$contribution, c(0.2122396963, 0.6547849488, 1.2425452526), tolerance = 1e-8)
  expect_equal(sum(res$contributions$contribution), res$totals$adjusted_total)
  # The interactions as rows adjusted for all (the interaction itself).
  rows <- data.frame(condition = c(t2_ids, "d1;d2", "d2;d3"), adjusted_for = c(NA, NA, NA, "all", "all"))
  raw_all <- simulate_raw_impacts(pop, supp_truth, interactions = ints, rows = rows)
  expect_equal(raw_all$value[4:5], c(1, 1.5), tolerance = 1e-12)
  expect_equal(deconflate(dc_model(pop, raw_all))$adjusted$adjusted, res$adjusted$adjusted, tolerance = 1e-8)

  # With an adjusted estimate as well.
  raw_adj <- simulate_raw_impacts(pop, supp_truth, interactions = ints, adjusted_for = c("d2", NA, NA))
  res_adj <- deconflate(dc_model(pop, raw_adj))
  expect_equal(res_adj$adjusted$adjusted, c(unname(supp_truth), 1, 1.5), tolerance = 1e-8)
  expect_error(simulate_raw_impacts(pop, supp_truth, interactions = c(d1 = 1)), "two or more conditions")
  expect_error(simulate_raw_impacts(pop, supp_truth, interactions = 1), "named numeric vector")
})

test_that("Shapley shares sum to the total and split interactions equally", {
  pop <- t2_pop()
  m_int <- dc_model(pop, simulate_raw_impacts(pop, supp_truth, c("d1;d2" = 1)))
  res <- deconflate(m_int)
  b <- res$contributions
  P12 <- res$joint_pairs["d1", "d2"]
  expect_equal(b$interaction, c(0.5 * P12, 0.5 * P12, 0), tolerance = 1e-12)
  L <- sum(supp_truth * c(0.10, 0.15, 0.20)) + P12
  expect_equal(sum(b$contribution), L, tolerance = 1e-8)
  expect_equal(sum(b$share), 1)
})

test_that("a finite sample adds sampling error only", {
  pop <- t2_pop()
  set.seed(11)
  raw_n <- simulate_raw_impacts(pop, supp_truth, n = 5000)
  expect_s3_class(raw_n, "dc_impacts")
  expect_equal(raw_n$note, rep("simulated (n = 5000)", 3))
  expect_true(all(is.finite(raw_n$value)))
  expect_lt(max(abs(raw_n$value - supp_raw_crude)), 1)
  res <- deconflate(dc_model(pop, raw_n))
  expect_lt(max(abs(res$adjusted$adjusted - supp_truth)), 1)
  # Reproducible with a seed; a supplied joint gives the same draws.
  set.seed(11)
  expect_equal(simulate_raw_impacts(pop, supp_truth, n = 5000, joint = fit_joint(pop))$value, raw_n$value)
})

test_that("recovery holds in a denser random 6-condition system with unknown pairs", {
  set.seed(42)
  ids <- paste0("x", 1:6)
  pr <- t(utils::combn(ids, 2))
  keep <- stats::runif(nrow(pr)) < 0.6
  prev <- stats::runif(6, 0.03, 0.4)
  ors <- exp(stats::runif(sum(keep), -0.5, log(6)))
  pop <- dc_population(dc_conditions(ids, prev), dc_associations(pr[keep, 1], pr[keep, 2], ors))
  truth <- stats::setNames(stats::runif(6, 0.5, 8), ids)
  # The pairs without a row are unknown: the population follows the
  # maximum-entropy fit, which the full model (chosen automatically) uses.
  expect_gt(sum(!keep), 0)
  m <- dc_model(pop, simulate_raw_impacts(pop, truth))
  res <- deconflate(m, n_draws = 0)
  expect_equal(res$method, "full model")
  expect_equal(nrow(res$unknown_pairs), sum(!keep))
  expect_equal(res$adjusted$adjusted, unname(truth), tolerance = 1e-7)
  adj <- simulate_raw_impacts(pop, truth, adjusted_for = "x1; x2")
  expect_equal(deconflate(dc_model(pop, adj))$adjusted$adjusted, unname(truth), tolerance = 1e-7)
  # With the unlisted pairs given an odds ratio of 1 (independent), the
  # pairwise shortcut recovers the truth of that population.
  or_all <- rep(1, nrow(pr))
  or_all[keep] <- ors
  pop_i <- dc_population(dc_conditions(ids, prev), dc_associations(pr[, 1], pr[, 2], or_all))
  mi <- dc_model(pop_i, simulate_raw_impacts(pop_i, truth))
  ri <- deconflate(mi)
  expect_equal(ri$method, "pairwise shortcut")
  expect_equal(ri$adjusted$adjusted, unname(truth), tolerance = 1e-7)
})
