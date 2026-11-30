# Non-linear scales (v0.7 item 3; design note section 23). Reference values:
# inst/validation/reference_v07_scales.py (an independent implementation on
# reference_v041.py).

two_pop <- function(or12) {
  dc_population(dc_conditions(c("d1", "d2"), c(0.2, 0.3)), dc_associations("d1", "d2", or12))
}
five_scaled <- function(file, scale, bounds = NULL) {
  f <- function(x) extdata("five_diseases", x)
  suppressMessages(dc_read_inputs(conditions = f("diseases.csv"), associations = f("associations.csv"),
                                  impacts = f(file), scale = scale, bounds = bounds))
}

test_that("scales are checked and stored with the impact table", {
  im <- dc_impacts(c("d1", "d2"), c(10, 20), scale = "multiplicative")
  expect_equal(impact_scale(im), "multiplicative")
  expect_null(impact_bounds(im))
  expect_equal(impact_scale(dc_impacts(c("d1", "d2"), c(10, 20))), "additive")
  lg <- dc_impacts(c("d1", "d2"), c(10, 20), scale = "logit", bounds = c(0, 100))
  expect_equal(impact_bounds(lg), c(0, 100))
  expect_error(dc_impacts(c("d1", "d2"), c(1.5, 2), measure = "HR", scale = "multiplicative"), "additive impacts only")
  expect_error(dc_impacts(c("d1", "d2"), c(10, 20), scale = "logit"), "needs `bounds`")
  expect_error(dc_impacts(c("d1", "d2"), c(10, 20), bounds = c(0, 100)), "only with scale")
  expect_error(dc_impacts(c("d1", "d2"), c(10, 120), scale = "multiplicative"), "below 100")
  expect_error(dc_impacts(c("d1", "d2"), c(10, 20), scale = "log"), "must be")
  expect_error(dc_impacts(c("d1", "d2"), c(10, 120), scale = "logit", bounds = c(0, 100)), "range of the bounds")
  expect_error(dc_impacts(c("d1", "d2"), c(10, 20), scale = "logit", bounds = c(100, 0)), "the lower first")
  # Kept when a row is replaced (as the sensitivity tools do)
  m <- dc_model(two_pop(3), lg)
  m2 <- replace_rows(m, "impacts", c(FALSE, TRUE), dc_impacts("d2", 15))
  expect_equal(impact_scale(m2$impacts), "logit")
  expect_equal(impact_bounds(m2$impacts), c(0, 100))
  expect_output(print(m), "logit scale \\(0 to 100\\)")
  # dc_check_inputs() reports a scale that does not fit the values.
  f <- function(x) extdata("five_diseases", x)
  pr <- dc_check_inputs(conditions = f("diseases.csv"), associations = f("associations.csv"),
                        impacts = f("impacts_welfare.csv"), scale = "logit")
  expect_true(any(pr$severity == "error" & grepl("needs `bounds`", pr$problem)))
  pr2 <- dc_check_inputs(conditions = f("diseases.csv"), associations = f("associations.csv"),
                         impacts = f("impacts_welfare.csv"), scale = "logit", bounds = c(0, 100))
  expect_false(any(pr2$severity == "error"))
})

test_that("dc_model() switches the scale of a model's impact tables", {
  y_add <- read_five("impacts_yield.csv")
  y_mult <- five_scaled("impacts_yield.csv", "multiplicative")
  sw <- dc_model(y_add, scale = "multiplicative")
  expect_equal(impact_scale(sw$impacts), "multiplicative")
  expect_equal(sw$distributions, y_add$distributions)
  expect_equal(deconflate(sw, n_draws = 0)$totals$adjusted_total, 2.6955601513, tolerance = 1e-8)
  back <- dc_model(y_mult, scale = "additive")
  expect_equal(impact_scale(back$impacts), "additive")
  expect_equal(deconflate(back, n_draws = 0)$totals$adjusted_total,
               deconflate(y_add, n_draws = 0)$totals$adjusted_total, tolerance = 1e-10)
  # Logit and back: the bounds go with the logit scale.
  w <- read_five("impacts_welfare.csv")
  wl <- dc_model(w, scale = "logit", bounds = c(0, 100))
  expect_equal(impact_bounds(wl$impacts), c(0, 100))
  wa <- dc_model(wl, scale = "additive")
  expect_null(impact_bounds(wa$impacts))
  expect_error(dc_model(w, scale = "logit"), "needs `bounds`")
  expect_error(dc_model(dc_model(two_pop(3), dc_impacts(c("d1", "d2"), c(10, 120))), scale = "multiplicative"),
               "below 100")
  expect_error(dc_model(two_pop(3), scale = "multiplicative"), "model's impact table")
  # Several impact tables, by outcome
  f <- function(x) extdata("five_diseases", x)
  m <- suppressMessages(dc_read_inputs(conditions = f("diseases.csv"), associations = f("associations.csv"),
                                       impacts = list(yield = f("impacts_yield.csv"), welfare = f("impacts_welfare.csv"))))
  m2 <- dc_model(m, scale = c(yield = "multiplicative", welfare = "logit"), bounds = list(welfare = c(0, 100)))
  expect_s3_class(m2, "dc_outcomes_model")
  expect_equal(impact_scale(m2$models$yield$impacts), "multiplicative")
  expect_equal(impact_scale(m2$models$welfare$impacts), "logit")
  expect_error(dc_model(m), "only switches their scale")
  # A scale given with new impacts
  mi <- dc_model(two_pop(3), dc_impacts(c("d1", "d2"), c(10, 20)), scale = "multiplicative")
  expect_equal(impact_scale(mi$impacts), "multiplicative")
})

test_that("multiplicative: two conditions (reference part 1)", {
  for (or12 in c(1, 3)) {
    m <- dc_model(two_pop(or12), dc_impacts(c("d1", "d2"), c(10, 20), adjusted_for = "all", scale = "multiplicative"))
    res <- deconflate(m, n_draws = 0)
    expect_s3_class(res, "dc_result")
    expect_equal(res$scale, "multiplicative")
    expect_equal(res$adjusted$adjusted, c(10, 20), tolerance = 1e-8)
    expect_equal(res$adjusted$ratio, c(0.9, 0.8), tolerance = 1e-10)
    agg <- if (or12 == 1) 7.88 else 7.80
    expect_equal(res$totals$adjusted_total, agg, tolerance = 1e-8)
    expect_equal(sum(res$contributions$contribution), agg, tolerance = 1e-8)
    if (or12 == 3) expect_equal(res$contributions$contribution, c(1.9, 5.9), tolerance = 1e-8)
  }
  # Crude losses implied by true losses of 10% and 20% (OR 3) are recovered.
  m <- dc_model(two_pop(3), dc_impacts(c("d1", "d2"), c(14.7368421053, 21.5458937198), scale = "multiplicative"))
  res <- deconflate(m, n_draws = 0)
  expect_equal(res$adjusted$adjusted, c(10, 20), tolerance = 1e-7)
  expect_output(print(res), "multiplicative scale")
  expect_match(totals_text(res), "losses multiply", fixed = TRUE)
  # An interaction row of 0% lost (adjusted for all): losses multiply.
  mi <- dc_model(two_pop(3), dc_impacts(c("d1", "d2", "d1;d2"), c(14.7368421053, 21.5458937198, 0),
                                        adjusted_for = c(NA, NA, "all"), scale = "multiplicative"))
  ri <- deconflate(mi, n_draws = 0)
  expect_equal(ri$adjusted$adjusted[1:2], c(10, 20), tolerance = 1e-7)
  expect_equal(ri$totals$adjusted_total, res$totals$adjusted_total, tolerance = 1e-8)
})

test_that("logit: two conditions (reference part 2)", {
  m <- dc_model(two_pop(3), dc_impacts(c("d1", "d2"), c(16.3005776904, 23.9268872299), scale = "logit",
                                       bounds = c(0, 100)))
  res <- deconflate(m, overall_mean = 70, n_draws = 0)
  expect_equal(res$adjusted$odds_ratio, c(0.6065306597, 0.3678794412), tolerance = 1e-7)
  expect_equal(res$adjusted$adjusted, c(9.5954337533, 21.1549075255), tolerance = 1e-7)
  expect_equal(res$totals$adjusted_total, 8.5488424195, tolerance = 1e-8)
  expect_equal(res$contributions$contribution, c(2.0607284562, 6.4881139632), tolerance = 1e-7)
  expect_equal(res$level$condition_free_mean, 78.5488424195, tolerance = 1e-8)
  expect_equal(res$level$overall_mean, 70, tolerance = 1e-10)
  expect_output(print(res), "logit scale")
  # The same model from the condition-free mean.
  rb <- deconflate(m, baseline_mean = 78.5488424195, n_draws = 0)
  expect_equal(rb$adjusted$odds_ratio, res$adjusted$odds_ratio, tolerance = 1e-7)
  expect_equal(rb$level$overall_mean, 70, tolerance = 1e-7)
  # The level is required, within the bounds, and only for the logit scale.
  expect_error(deconflate(m, n_draws = 0), "needs `overall_mean`|need `overall_mean`")
  expect_error(deconflate(m, overall_mean = 70, baseline_mean = 75, n_draws = 0), "not both")
  expect_error(deconflate(m, overall_mean = 120, n_draws = 0), "between 0 and 100")
  ma <- dc_model(two_pop(3), dc_impacts(c("d1", "d2"), c(10, 20), scale = "multiplicative"))
  expect_error(deconflate(ma, overall_mean = 70, n_draws = 0), "only for impact tables on the logit scale")
})

test_that("five conditions: yield multiplicative and welfare logit (reference part 3)", {
  y <- deconflate(five_scaled("impacts_yield.csv", "multiplicative"), n_draws = 0)
  expect_equal(y$adjusted$adjusted, c(4.1277944154, 2.3011443543, 4.5615809938, 1.3908385521, 2.6998653184),
               tolerance = 1e-7)
  expect_equal(y$totals$adjusted_total, 2.6955601513, tolerance = 1e-8)
  expect_equal(y$contributions$contribution,
               c(1.0205349695, 0.5878523951, 0.4487973547, 0.4796046329, 0.1587707991), tolerance = 1e-7)
  expect_equal(y$totals$raw_total, 3.6892065662, tolerance = 1e-7)
  expect_equal(sum(y$contributions$raw_contribution), y$totals$raw_total, tolerance = 1e-8)
  # Close to the additive results for small losses
  ya <- deconflate(read_five("impacts_yield.csv"), n_draws = 0)
  expect_equal(y$totals$adjusted_total, ya$totals$adjusted_total, tolerance = 0.01)
  w <- five_scaled("impacts_welfare.csv", "logit", c(0, 100))
  r70 <- deconflate(w, overall_mean = 70, n_draws = 0)
  expect_equal(r70$adjusted$odds_ratio,
               c(0.6613607988, 0.8290897754, 0.8617607773, 0.9469487636, 0.903291253, 0.9414850198, 0.9409909867,
                 1.0362466493), tolerance = 1e-6)
  expect_equal(r70$adjusted$adjusted[1:5], c(8.6742382666, 3.7547393522, 2.9550596436, 1.0595184295, 1.9987455854),
               tolerance = 1e-6)
  expect_equal(r70$totals$adjusted_total, 4.1114447740, tolerance = 1e-7)
  expect_equal(r70$contributions$contribution,
               c(2.2321446202, 1.0753129369, 0.3238738197, 0.3397306375, 0.1403827597), tolerance = 1e-6)
  expect_equal(r70$level$condition_free_mean, 74.1114447740, tolerance = 1e-7)
  expect_equal(r70$estimates$fitted[r70$estimates$table == "impacts"], c(10, 6, 5, 3, 4, 2, 1.5, 11.5),
               tolerance = 1e-6)
  r95 <- deconflate(w, overall_mean = 95, n_draws = 0)
  expect_equal(r95$totals$adjusted_total, 3.7278211618, tolerance = 1e-6)
  expect_equal(r95$adjusted$adjusted[1], 7.9553647023, tolerance = 1e-6)
})

test_that("draws, sensitivity and thresholds on non-linear scales", {
  y <- deconflate(five_scaled("impacts_yield.csv", "multiplicative"), n_draws = 30, seed = 1)
  expect_equal(nrow(y$draws$values) + y$draws$n_rejected, 30L)
  expect_true(all(is.finite(y$adjusted$lower)))
  expect_true(all(c("impacts:1", "prob:LAM") %in% colnames(y$draws$params)))
  # A draw is the model at the drawn inputs.
  p1 <- y$draws$params[1, ]
  r1 <- run_point(set_inputs(y$model, p1), y$settings$plan, warn = FALSE,
                  frozen = list(associations = y$pooling$frozen, impacts = y$row_se))
  expect_equal(unname(y$draws$values[1, "total"]), r1$totals$adjusted_total, tolerance = 1e-6)
  w <- five_scaled("impacts_welfare.csv", "logit", c(0, 100))
  rw <- deconflate(w, overall_mean = dist_normal(70, 2), n_draws = 30, seed = 2)
  expect_true("mean" %in% colnames(rw$draws$params))
  expect_true(all(is.finite(rw$totals$adjusted_total_lower)))
  s <- sensitivity(rw)
  expect_true("mean" %in% s$inputs$input)
  expect_equal(s$inputs$label[s$inputs$input == "mean"], "overall mean")
  th <- threshold(deconflate(w, overall_mean = 70, n_draws = 0), "mean", conclusion = "rank", n_grid = 11L)
  expect_s3_class(th, "dc_threshold")
  sy <- sensitivity(deconflate(five_scaled("impacts_yield.csv", "multiplicative"), n_draws = 0))
  expect_true(all(is.finite(sy$inputs$total_low[startsWith(sy$inputs$input, "prob:")])))
})

test_that("several impact tables with different scales", {
  f <- function(x) extdata("five_diseases", x)
  m <- suppressMessages(dc_read_inputs(conditions = f("diseases.csv"), associations = f("associations.csv"),
                                       impacts = list(yield = f("impacts_yield.csv"), welfare = f("impacts_welfare.csv"),
                                                      culling = f("culling.csv")),
                                       scale = c(yield = "multiplicative", welfare = "logit"),
                                       bounds = list(welfare = c(0, 100))))
  expect_equal(impact_scale(m$models$yield$impacts), "multiplicative")
  expect_equal(impact_scale(m$models$welfare$impacts), "logit")
  expect_output(print(m), "impacts on the logit scale")
  res <- deconflate(m, overall_risk = list(culling = 0.25), overall_mean = list(welfare = 70), n_draws = 0)
  expect_equal(res$totals$adjusted[1:2], c(2.6955601513, 4.1114447740), tolerance = 1e-6)
  expect_error(deconflate(m, overall_risk = list(culling = 0.25), n_draws = 0), "needs its mean")
  expect_error(deconflate(m, overall_risk = list(culling = 0.25), overall_mean = list(yield = 70), n_draws = 0),
               "only for outcomes on the logit scale")
  res2 <- deconflate(m, overall_risk = list(culling = 0.25), overall_mean = list(welfare = dist_normal(70, 2)),
                     n_draws = 20, seed = 3)
  expect_true("mean:welfare" %in% colnames(res2$draws$params))
  expect_equal(nrow(res2$results$welfare$draws$values), nrow(res2$results$yield$draws$values))
})
