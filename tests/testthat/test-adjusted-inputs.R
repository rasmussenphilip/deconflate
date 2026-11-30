# Impacts that are already de-conflated (v0.7 item 2): every row additive,
# about one condition and adjusted for every other condition. The results do not
# depend on the associations, so deconflate() runs without them.

adj_conditions <- function() dc_conditions(ids3, c(0.10, 0.15, 0.20))
adj_impacts <- function(adjusted_for = "all", ...) {
  dc_impacts(ids3, c(2.1, 3.4, 6.9), adjusted_for = adjusted_for, units = "%", ...)
}

test_that("de-conflated impacts need no association estimates", {
  res <- deconflate(dc_model(adj_conditions(), adj_impacts()), n_draws = 0)
  expect_s3_class(res, "dc_result")
  expect_equal(res$adjusted$adjusted, c(2.1, 3.4, 6.9), tolerance = 1e-9)
  expect_equal(res$totals$adjusted_total, 0.10 * 2.1 + 0.15 * 3.4 + 0.20 * 6.9, tolerance = 1e-9)
  expect_equal(res$contributions$contribution, c(0.10 * 2.1, 0.15 * 3.4, 0.20 * 6.9), tolerance = 1e-9)
  expect_true(any(grepl("none are needed", res$notes, fixed = TRUE)))
  # Every other condition named instead of "all"
  res2 <- deconflate(dc_model(adj_conditions(), adj_impacts(c("d2;d3", "d1;d3", "d1;d2"))), n_draws = 0)
  expect_equal(res2$adjusted$adjusted, res$adjusted$adjusted, tolerance = 1e-9)
  expect_equal(res2$totals$adjusted_total, res$totals$adjusted_total, tolerance = 1e-9)
  # The same as with any associations
  res3 <- deconflate(dc_model(supp_population(), adj_impacts()), n_draws = 0)
  expect_equal(res3$adjusted$adjusted, res$adjusted$adjusted, tolerance = 1e-7)
  expect_equal(res3$totals$adjusted_total, res$totals$adjusted_total, tolerance = 1e-7)
  expect_false(any(grepl("none are needed", res3$notes, fixed = TRUE)))
})

test_that("de-conflated impacts without associations have draws", {
  m <- dc_model(adj_conditions(), adj_impacts(),
                distributions = list("impacts:1" = dist_normal(2.1, 0.3), "prob:d3" = dist_uniform(0.15, 0.25)))
  res <- deconflate(m, n_draws = 50, seed = 1)
  expect_equal(nrow(res$draws$values), 50L)
  expect_true(all(is.finite(res$adjusted$lower)))
  tot <- res$draws$values[, "total"]
  p3 <- res$draws$params[, "prob:d3"]
  b1 <- res$draws$params[, "impacts:1"]
  expect_equal(unname(tot), unname(0.10 * b1 + 0.15 * 3.4 + p3 * 6.9), tolerance = 1e-7)
})

test_that("association estimates are still needed when the results depend on them", {
  expect_error(deconflate(dc_model(adj_conditions(), adj_impacts(c("all", NA, "all"))), n_draws = 0),
               "No association estimates", class = "deconflate_unsupported")
  expect_error(deconflate(dc_model(adj_conditions(), adj_impacts(c("all", "d1", "all"))), n_draws = 0),
               "No association estimates")
  inter <- rbind(adj_impacts(), dc_impacts("d1;d2", 1, adjusted_for = "all", units = "%"))
  expect_error(deconflate(dc_model(adj_conditions(), inter), n_draws = 0), "No association estimates")
  sub <- rbind(adj_impacts(), dc_impacts("d1", 2, among = "d2", adjusted_for = "all", units = "%"))
  expect_error(deconflate(dc_model(adj_conditions(), sub), n_draws = 0), "No association estimates")
  hr <- dc_impacts(ids3, c(1.5, 2, 1.2), measure = "HR", adjusted_for = "all")
  expect_error(deconflate(dc_model(adj_conditions(), hr), overall_risk = 0.25, n_draws = 0),
               "No association estimates")
  expect_error(deconflate(dc_model(adj_conditions(), adj_impacts(NA)), n_draws = 0), "adjusted_for = \"all\"")
})

test_that("several de-conflated impact tables without associations", {
  m <- dc_model(adj_conditions(), list(milk = adj_impacts(),
                                     fertility = dc_impacts(ids3, c(4, 2, 1), adjusted_for = "all")))
  res <- deconflate(m, n_draws = 0)
  expect_equal(res$totals$adjusted, c(2.1, 0.10 * 4 + 0.15 * 2 + 0.20 * 1), tolerance = 1e-9)
  m2 <- dc_model(adj_conditions(), list(milk = adj_impacts(), fertility = dc_impacts(ids3, c(4, 2, 1), adjusted_for = "all")),
                 distributions = list("impacts:milk:1" = dist_normal(2.1, 0.3), "prob:d1" = dist_uniform(0.08, 0.12)))
  res2 <- deconflate(m2, n_draws = 30, seed = 2)
  expect_equal(nrow(res2$results$fertility$draws$values), 30L)
  expect_true(all(is.finite(res2$totals$lower)))
})
