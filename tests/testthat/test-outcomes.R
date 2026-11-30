# Several impact tables on one population (v0.7 item 1; design note section
# 22). Reference values: inst/validation/reference_v07_outcomes.py (an
# independent implementation on reference_v041.py).

# The five-condition example with three impact tables.
read_five_outcomes <- function(...) {
  f <- function(x) extdata("five_diseases", x)
  suppressMessages(dc_read_inputs(conditions = f("diseases.csv"), associations = f("associations.csv"),
                                  impacts = list(yield = f("impacts_yield.csv"),
                                                 calving = f("impacts_calving_interval.csv"),
                                                 culling = f("culling.csv")), ...))
}

test_that("a list of impact tables gives one model per outcome", {
  m <- read_five_outcomes(units = c(yield = "% of yield", calving = "days"))
  expect_s3_class(m, "dc_outcomes_model")
  expect_equal(names(m$models), c("yield", "calving", "culling"))
  expect_equal(impact_meta(m$models$yield$impacts)$units, "% of yield")
  expect_equal(impact_meta(m$models$calving$impacts)$units, "days")
  expect_null(impact_meta(m$models$culling$impacts)$units)
  expect_equal(impact_meta(m$models$culling$impacts)$outcome, "culling")
  expect_equal(m$conditions$condition, c("LAM", "MAS", "MET", "SCK", "RP"))
  expect_output(print(m), "3 impact tables on one population")
  # In R: dc_model() with a named list of dc_impacts() tables; distributions of
  # impact rows keyed by outcome.
  m2 <- dc_model(supp_population(), list(milk = dc_impacts(ids3, c(2.5, 5, 7.5)),
                                         culling = dc_impacts(ids3, c(1.5, 2, 1.3), measure = "HR")),
                 distributions = list("impacts:milk:1" = dist_normal(2.5, 0.5), "prob:d1" = dist_uniform(0.08, 0.12)))
  expect_equal(sort(names(m2$models$milk$distributions)), c("impacts:1", "prob:d1"))
  expect_equal(names(m2$models$culling$distributions), "prob:d1")
  expect_equal(impact_meta(m2$models$milk$impacts)$outcome, "milk")
  expect_error(dc_model(supp_population(), list(milk = dc_impacts(ids3, c(2.5, 5, 7.5))),
                        distributions = list("impacts:1" = dist_normal(2.5, 0.5))), "keyed by outcome")
})

test_that("lists of impact tables are checked", {
  f <- function(x) extdata("five_diseases", x)
  expect_error(dc_read_inputs(conditions = f("diseases.csv"), associations = f("associations.csv"),
                              impacts = list(f("impacts_yield.csv"), f("culling.csv"))), "must be named")
  expect_error(suppressMessages(dc_read_inputs(conditions = f("diseases.csv"), associations = f("associations.csv"),
                                               impacts = list(LAM = f("impacts_yield.csv")))), "name of a condition")
  expect_error(dc_read_inputs(conditions = f("diseases.csv"), associations = f("associations.csv"),
                              impacts = list(a = f("impacts_yield.csv"), a = f("culling.csv"))), "different names")
  pr <- dc_check_inputs(conditions = f("diseases.csv"), associations = f("associations.csv"),
                        impacts = list(yield = f("impacts_yield.csv"), bad = data.frame(condition = "LAM", value = 1)))
  expect_true(any(pr$table == "impacts (bad)" & pr$severity == "error"))
  expect_false(any(pr$table == "impacts (yield)" & pr$severity == "error"))
  m <- read_five_outcomes()
  expect_error(deconflate(m, n_draws = 0), "needs a risk")
  expect_error(deconflate(m, overall_risk = list(yield = 0.2, culling = 0.25), n_draws = 0), "only for event outcomes")
  expect_error(deconflate(m, overall_risk = 0.25, n_draws = 0), "given by outcome")
  expect_error(deconflate(m, overall_risk = list(cull = 0.25), n_draws = 0), "not impact tables")
})

test_that("central results equal separate runs", {
  res <- deconflate(read_five_outcomes(), overall_risk = list(culling = 0.25), n_draws = 0)
  expect_s3_class(res, "dc_outcomes")
  expect_s3_class(res$results$yield, "dc_result")
  expect_s3_class(res$results$culling, "dc_event_result")
  y <- deconflate(read_five("impacts_yield.csv"), n_draws = 0)
  ci <- deconflate(read_five("impacts_calving_interval.csv"), n_draws = 0)
  cu <- cull_five(overall_risk = 0.25)
  expect_equal(res$results$yield$adjusted$adjusted, y$adjusted$adjusted, tolerance = 1e-9)
  expect_equal(res$results$calving$adjusted$adjusted, ci$adjusted$adjusted, tolerance = 1e-9)
  expect_equal(res$results$culling$adjusted$adjusted, cu$adjusted$adjusted, tolerance = 1e-7)
  expect_equal(res$results$culling$contributions$contribution, cu$contributions$contribution, tolerance = 1e-7)
  # Python reference (part 1)
  expect_equal(res$totals$outcome, c("yield", "calving", "culling"))
  expect_equal(res$totals$quantity, c("aggregate", "aggregate", "attributable risk"))
  expect_equal(res$totals$adjusted, c(2.7133281669, 7.2649434013, 0.0541469811), tolerance = 1e-7)
  expect_equal(res$results$calving$adjusted$adjusted[1:5],
               c(10.2063061612, 4.7682049994, 14.7741251171, 4.0, 10.0020415569), tolerance = 1e-7)
  # The table of every outcome
  expect_equal(nrow(res$table), 15L)
  expect_equal(names(res$table)[1:3], c("outcome", "units", "condition"))
  expect_equal(res$table$contribution[res$table$outcome == "yield"], y$contributions$contribution)
  expect_equal(contribution_table(res), res$table)
  # A list of one table is a result with one outcome.
  one <- suppressMessages(dc_read_inputs(conditions = extdata("five_diseases", "diseases.csv"),
                                         associations = extdata("five_diseases", "associations.csv"),
                                         impacts = list(yield = extdata("five_diseases", "impacts_yield.csv"))))
  r1 <- deconflate(one, n_draws = 0)
  expect_s3_class(r1, "dc_outcomes")
  expect_equal(r1$results$yield$adjusted$adjusted, y$adjusted$adjusted, tolerance = 1e-9)
})

test_that("each drawn input set adjusts every outcome on one population", {
  m <- read_five_outcomes()
  res <- deconflate(m, overall_risk = list(culling = 0.25), n_draws = 0)
  events <- vapply(m$models, function(x) impact_kind(x$impacts) == "event", logical(1))
  risks <- outcome_risks(list(culling = 0.25), NULL, events)
  ks <- outcome_specs(m$models, res$results, risks)
  expect_true(all(c("prob:LAM", "associations:12", "impacts:yield:1", "impacts:calving:6", "impacts:culling:6")
                  %in% names(ks$specs)))
  expect_false(any(c("prob:RP", "impacts:1", "risk") %in% names(ks$specs)))
  expect_equal(unname(ks$keymap$culling["impacts:culling:6"]), "impacts:6")
  ev <- outcomes_evaluator(m$models, res$results, risks, ks, list())
  at <- function(u) ev(vapply(ks$specs, function(s) s$q(u), numeric(1)))
  # Python reference (part 2): every input with a distribution at u.
  q3 <- at(0.3)
  expect_equal(unname(q3[c("yield:total", "calving:total", "culling:total")]),
               c(2.4751294496, 6.1616909771, 0.0567160841), tolerance = 1e-6)
  expect_equal(unname(q3[paste0("yield:adjusted:", c("LAM", "MAS", "MET", "SCK", "RP"))]),
               c(3.7642875645, 2.0876347717, 4.0917463793, 1.6153985898, 3.0052708062), tolerance = 1e-6)
  expect_equal(unname(q3[paste0("culling:contribution:", c("LAM", "MAS", "MET", "SCK", "RP"))]),
               c(0.0156330925, 0.022229156, 0.0013190058, 0.0129350816, 0.0045997482), tolerance = 1e-6)
  q7 <- at(0.7)
  expect_equal(unname(q7[c("yield:total", "calving:total", "culling:total")]),
               c(3.0696627486, 8.6388693581, 0.0409621285), tolerance = 1e-6)
  expect_equal(unname(q7["culling:adjusted:LAM;MAS"]), 5.6925479115, tolerance = 1e-6)
})

test_that("the draws are shared by every outcome", {
  m <- read_five_outcomes()
  res <- deconflate(m, overall_risk = list(culling = 0.25), n_draws = 30, seed = 2)
  n <- nrow(res$draws$values)
  expect_true(all(vapply(res$results, function(r) nrow(r$draws$values), integer(1)) == n))
  expect_equal(res$results$yield$draws$params[, "prob:LAM"], res$results$culling$draws$params[, "prob:LAM"])
  expect_true(all(c("impacts:1", "prob:LAM") %in% colnames(res$results$culling$draws$uniforms)))
  expect_false(any(grepl("yield", colnames(res$results$culling$draws$uniforms))))
  expect_false(any(startsWith(colnames(res$results$yield$draws$values), "yield:")))
  expect_true(all(c("lower", "upper") %in% names(res$results$calving$adjusted)))
  expect_true(all(is.finite(res$totals$lower)))
  # A draw of one outcome is that outcome adjusted at the drawn inputs.
  p1 <- res$results$yield$draws$params[1, ]
  ce <- res$results$yield
  r1 <- run_point(set_inputs(m$models$yield, p1), ce$settings$plan, warn = FALSE,
                  frozen = list(associations = ce$pooling$frozen, impacts = ce$row_se))
  expect_equal(r1$totals$adjusted_total, unname(ce$draws$values[1, "total"]), tolerance = 1e-7)
  # The draws in a long table
  d <- outcome_draws(res)
  expect_equal(names(d), c("draw", "outcome", "quantity", "condition", "value", "weight"))
  expect_equal(sum(d$weight[d$outcome == d$outcome[1] & d$quantity == "total"]), 1)
  expect_setequal(unique(d$outcome), c("yield", "calving", "culling"))
  tot <- d[d$quantity == "total" & d$outcome == "yield", ]
  expect_equal(tot$value, unname(ce$draws$values[, "total"]))
  expect_equal(tot$draw, res$draws$draw)
  expect_true(all(is.na(d$condition[d$quantity == "total"])))
  expect_equal(unique(d$condition[d$outcome == "culling" & d$quantity == "adjusted"])[1:6],
               c("LAM", "MAS", "MET", "SCK", "RP", "LAM;MAS"))
  expect_equal(nrow(d), n * ncol(res$draws$values))
  expect_error(outcome_draws(ce), "several impact tables")
  expect_error(outcome_draws(deconflate(m, overall_risk = list(culling = 0.25), n_draws = 0)), "no draws")
  # Printing, summary, plots
  expect_output(print(res), "3 outcomes on one population")
  expect_output(print(res), "intervals from 30 draws")
  s <- summary(res)
  expect_s3_class(s, "summary.dc_outcomes")
  expect_output(print(s), "Outcome: culling")
  pd <- plot_data(res, "contributions")
  expect_true("outcome" %in% names(pd))
  expect_setequal(unique(pd$outcome), c("yield", "calving", "culling"))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_error(plot(res, type = "contributions"), NA)
  expect_error(plot(res, type = "impacts", outcome = "culling"), NA)
  expect_error(plot(res, type = "impacts", outcome = "milk"), "must be one of")
})

test_that("a draw that fails for one outcome is rejected for all", {
  m <- dc_model(supp_population(),
                list(milk = dc_impacts(ids3, c(2.5, 5, 7.5)),
                     culling = dc_impacts(ids3, c(0.05, 2, 1.3), measure = c("RD", "HR", "HR"))),
                distributions = list("impacts:culling:1" = dist_normal(0.05, 1), "prob:d1" = dist_uniform(0.08, 0.12)))
  res <- suppressWarnings(deconflate(m, overall_risk = list(culling = 0.25), n_draws = 40, seed = 3))
  rej <- res$draws$rejections
  expect_gt(nrow(rej), 0)
  expect_true("outcome" %in% names(rej))
  expect_true(all(rej$outcome == "culling"))
  expect_equal(nrow(res$results$milk$draws$values), 40L - nrow(rej))
  expect_equal(nrow(res$results$culling$draws$values), 40L - nrow(rej))
  # A single table keeps the rejection table it had.
  single <- suppressWarnings(deconflate(m$models$culling, overall_risk = 0.25, n_draws = 40,
                                        seed = 3))
  expect_false("outcome" %in% names(single$draws$rejections))
})

test_that("groups, the diagnosis and the sensitivity tools work per outcome", {
  m <- read_five_outcomes()
  res <- deconflate(m, overall_risk = list(culling = 0.25), n_draws = 0, groups = list(two = c("LAM", "MAS")))
  expect_equal(res$results$yield$groups$group, c("two", "MET", "SCK", "RP"))
  expect_equal(res$results$culling$groups$contribution[1],
               sum(res$results$culling$contributions$contribution[1:2]))
  expect_equal(res$table$group[res$table$condition == "LAM"], rep("two", 3))
  expect_error(sensitivity(res), "choose one with `outcome = `")
  expect_error(threshold(res), "choose one with `outcome = `")
  expect_error(threshold_prob(res), "choose one with `outcome = `")
  s1 <- sensitivity(res, outcome = "yield", keys = c("prob:LAM", "associations:3"))
  s2 <- sensitivity(res$results$yield, keys = c("prob:LAM", "associations:3"))
  expect_equal(s1$inputs, s2$inputs)
  expect_error(sensitivity(res$results$yield, outcome = "yield"), "only with several impact tables")
  # A model with several tables: the chosen outcome's model.
  expect_s3_class(pick_outcome(m, "calving"), "dc_model")
  # event_model is no longer needed (a message says so).
  expect_message(deconflate(m, overall_risk = list(culling = 0.25), event_model = TRUE, n_draws = 0),
                 "no longer needed")
})
