# deconflate(constraint = ): the sign of the adjusted impacts
# (design note section 25). Reference values: inst/validation/
# reference_v10_constraints.py (SQP checked against scipy SLSQP).

# Five conditions with fixed prevalences; five crude odds ratios and five crude
# additive impacts, each with a distribution. SCK's raw impact (0.8) is
# smaller than its associated conditions alone produce: adjusted -0.554.
con_model <- function(rp = 4.2) {
  ids <- c("LAM", "MAS", "MET", "SCK", "RP")
  d <- dc_conditions(ids, c(0.25, 0.30, 0.10, 0.35, 0.06))
  a <- dc_associations(c("LAM", "LAM", "MET", "MET", "MAS"), c("MAS", "SCK", "RP", "SCK", "SCK"),
                       c(2.0, 2.0, 6.0, 1.5, 2.5))
  v <- c(4.8, 3.3, 5.6, 0.8, rp)
  im <- dc_impacts(ids, v, units = "%")
  sl <- c(0.15, 0.2, 0.3, 0.2, 0.25)
  sd <- c(0.9, 0.8, 1.2, 0.6, 1.0)
  dists <- c(stats::setNames(lapply(1:5, function(i) dist_lognormal(log(a$value[i]), sl[i])), paste0("associations:", 1:5)),
             stats::setNames(lapply(1:5, function(i) dist_normal(v[i], sd[i])), paste0("impacts:", 1:5)))
  dc_model(d, im, associations = a, distributions = dists)
}
adj_of <- function(res, d) res$adjusted$adjusted[match(d, res$adjusted$condition)]

test_that("the nearest inputs match the reference (one impact held at no effect)", {
  expect_warning(res <- deconflate(con_model(), n_draws = 0, constraint = "nonnegative"), class = "deconflate_sign_change")
  nr <- dc_nearest_inputs(res, all = TRUE)
  expect_s3_class(nr, "dc_nearest")
  expect_true(nr$converged)
  z <- stats::setNames(nr$inputs$shift_sd, nr$inputs$key)
  ref <- c("associations:1" = 0.03668582, "associations:2" = -0.19465271, "associations:3" = 0,
           "associations:4" = -0.11371763, "associations:5" = -0.15725748, "impacts:1" = -0.10737619,
           "impacts:2" = -0.16087315, "impacts:3" = -0.04736226, "impacts:4" = 0.69791755, "impacts:5" = 0)
  expect_equal(unname(z[names(ref)]), unname(ref), tolerance = 1e-4)
  expect_equal(nr$distance, 0.77694211, tolerance = 1e-5)
  expect_equal(nr$inputs$nearest[nr$inputs$key == "impacts:4"], 1.21875053, tolerance = 1e-4)
  # The central result is at the nearest inputs; the raw values stay.
  expect_equal(adj_of(res, c("LAM", "MAS", "MET", "SCK", "RP")),
               c(4.28102596, 2.54117046, 4.97084916, 0, 2.83046398), tolerance = 1e-4)
  expect_equal(res$totals$adjusted_total, 2.49952038, tolerance = 1e-4)
  expect_equal(res$adjusted$raw, c(4.8, 3.3, 5.6, 0.8, 4.2))
  expect_equal(adj_of(res$unconstrained, "SCK"), -0.5537966707, tolerance = 1e-6)
  expect_equal(nr$impacts$condition[nr$impacts$at_no_effect], "SCK")
  expect_true(any(grepl("nearest inputs", res$notes)))
  expect_output(print(nr), "held\\s+at\\s+no\\s+effect:\\s+SCK")
})

test_that("the nearest inputs match the reference (two impacts held at no effect)", {
  res <- suppressWarnings(deconflate(con_model(rp = 1.2), n_draws = 0, constraint = "nonnegative"))
  nr <- dc_nearest_inputs(res, all = TRUE)
  expect_equal(nr$distance, 0.82297818, tolerance = 1e-5)
  expect_equal(nr$inputs$shift_sd[nr$inputs$key == "impacts:5"], 0.24652842, tolerance = 1e-4)
  expect_equal(nr$inputs$shift_sd[nr$inputs$key == "associations:3"], -0.08201984, tolerance = 1e-4)
  expect_equal(sort(nr$impacts$condition[nr$impacts$at_no_effect]), c("RP", "SCK"))
  expect_equal(adj_of(res, c("LAM", "MAS", "MET")), c(4.28184513, 2.54243599, 5.35643681), tolerance = 1e-4)
  expect_true(all(abs(adj_of(res, c("SCK", "RP"))) < 1e-5))
})

test_that("nothing changes when the constraint holds, or for exempt conditions", {
  r0 <- deconflate(example_supplement(), n_draws = 0)
  r1 <- deconflate(example_supplement(), n_draws = 0, constraint = "nonnegative")
  expect_equal(r1$adjusted$adjusted, r0$adjusted$adjusted)
  expect_equal(r1$constraint$nearest$distance, 0)
  expect_null(r1$unconstrained)
  re <- suppressWarnings(deconflate(con_model(), n_draws = 0, constraint = dc_constraint(exempt = "SCK")))
  expect_equal(re$constraint$nearest$distance, 0)
  expect_lt(adj_of(re, "SCK"), 0)
  # A protective factor: SCK nonpositive, the others nonnegative, holds as entered.
  rp <- suppressWarnings(deconflate(con_model(), n_draws = 0,
                                    constraint = dc_constraint(by_condition = c(SCK = "nonpositive"))))
  expect_equal(rp$constraint$nearest$distance, 0)
  expect_equal(rp$constraint$targets$sign[rp$constraint$targets$condition == "SCK"], -1)
  # raw_sign: every raw impact is positive, so the same as nonnegative.
  rs <- suppressWarnings(deconflate(con_model(), n_draws = 0, constraint = "raw_sign"))
  expect_equal(rs$constraint$nearest$distance, 0.77694211, tolerance = 1e-5)
  expect_equal(rs$constraint$targets$rule, rep("raw_sign", 5))
})

test_that("draws under the constraint are the draws that satisfy it", {
  ru <- suppressWarnings(deconflate(con_model(), n_draws = 100, seed = 3))
  rc <- suppressWarnings(deconflate(con_model(), n_draws = 100, seed = 3,
                                    constraint = dc_constraint(draws = "rejection")))
  v <- rc$draws$values
  expect_true(all(v[, paste0("adjusted:", c("LAM", "MAS", "MET", "SCK", "RP"))] >= 0))
  expect_gte(nrow(v), 100)
  ok_u <- ru$draws$values[, "adjusted:SCK"] >= 0 & ru$draws$values[, "adjusted:RP"] >= 0 &
    ru$draws$values[, "adjusted:LAM"] >= 0 & ru$draws$values[, "adjusted:MAS"] >= 0 &
    ru$draws$values[, "adjusted:MET"] >= 0
  # The first batch uses the same uniforms as the unconstrained draws.
  first <- rc$draws$draw <= 100
  expect_equal(rc$draws$draw[first], ru$draws$draw[ok_u])
  expect_equal(unname(v[first, "adjusted:SCK"]), unname(ru$draws$values[ok_u, "adjusted:SCK"]), tolerance = 1e-8)
  cn <- rc$constraint$draws
  expect_equal(cn$n_kept, nrow(v))
  expect_equal(cn$acceptance, cn$n_kept / cn$n_evaluated)
  expect_equal(rc$draws$n_draws %% 100, 0)
  expect_equal(unname(cn$violations[["SCK"]]), 1 - cn$acceptance, tolerance = 0.2)
  expect_true(any(grepl("satisfied the constraint", rc$notes)))
  # Too few draws allowed: a warning.
  expect_warning(withCallingHandlers(
    deconflate(con_model(), n_draws = 20, seed = 3, constraint = dc_constraint(draws = "rejection"), max_draws = 20),
    deconflate_sign_change = function(w) invokeRestart("muffleWarning")),
    class = "deconflate_constraint")
})

test_that("targeted draws agree with rejection sampling (reference)", {
  # inst/validation/reference_v10_targeted.py, case 2: about 9% of ordinary
  # draws satisfy the constraint; rejection sampling (1055 kept of 12000):
  # SCK 0.407, RP 0.822, total 2.440 (means).
  m <- con_model(rp = 1.2)
  # One region (margin 0.1): equal weights.
  rt <- suppressWarnings(deconflate(m, n_draws = 300, seed = 11, constraint = dc_constraint(draws = "targeted", margin = 0.1)))
  cn <- rt$constraint$draws
  w1 <- rt$draws$weights
  expect_equal(w1, rep(1 / nrow(rt$draws$values), nrow(rt$draws$values)))
  expect_equal(cn$method, "targeted")
  # Targeted draws stop at the draw that brings the number kept to n_draws.
  expect_equal(cn$n_kept, 300)
  expect_equal(nrow(rt$draws$values), 300)
  expect_lt(cn$n_tried, 600)
  expect_gt(cn$acceptance, 0.7)
  v <- rt$draws$values
  expect_true(all(v[, paste0("adjusted:", c("LAM", "MAS", "MET", "SCK", "RP"))] >= 0))
  expect_equal(mean(v[, "adjusted:SCK"]), 0.407, tolerance = 0.25)
  expect_equal(mean(v[, "adjusted:RP"]), 0.822, tolerance = 0.2)
  expect_equal(mean(v[, "total"]), 2.440, tolerance = 0.05)
  expect_true(any(grepl("targeted", rt$notes)))
  # The central result is the nearest inputs' result, whatever the draws.
  r0 <- suppressWarnings(deconflate(m, n_draws = 0, constraint = "nonnegative"))
  expect_equal(rt$adjusted$adjusted, r0$adjusted$adjusted, tolerance = 1e-8)
  # Reproducible with the seed.
  rt2 <- suppressWarnings(deconflate(m, n_draws = 300, seed = 11, constraint = dc_constraint(draws = "targeted", margin = 0.1)))
  expect_identical(rt2$draws$values, rt$draws$values)
  # "auto" picks targeted draws here (few ordinary draws pass).
  ra <- suppressWarnings(deconflate(m, n_draws = 30, seed = 1, constraint = "nonnegative"))
  expect_equal(ra$constraint$draws$method, "targeted")
  expect_lt(ra$constraint$draws$expected, 0.2)
  expect_error(dc_constraint(draws = "mcmc"), class = "deconflate_invalid_input")
  expect_error(dc_constraint(margin = -1), class = "deconflate_invalid_input")
  expect_error(dc_constraint(margin = c(0.1, 0.1)), class = "deconflate_invalid_input")
  expect_equal(dc_constraint(margin = c(0.5, 0.1))$margin, c(0.1, 0.5))
  expect_equal(dc_constraint()$margin, c(0.1, 0.25, 0.5))
  # The expected share in words.
  expect_equal(expected_text(0), "fewer than 1 in 20,000")
  expect_equal(expected_text(0.0123), "about 1.2%")
  expect_equal(expected_text(NA), "an unknown share")
  # Draw summaries next to the central value; the central value of an impact
  # held at no effect lies on the boundary, its draws inside.
  a <- rt$adjusted
  expect_true(all(c("lower", "upper", "mean", "median", "q25", "q75") %in% names(a)))
  k <- a$kind == "condition"
  expect_true(all(a$lower[k] <= a$q25[k] & a$q25[k] <= a$median[k] & a$median[k] <= a$q75[k] & a$q75[k] <= a$upper[k]))
  expect_equal(rt$totals$adjusted_total_mean, mean(v[, "total"]))
  expect_true(rt$totals$adjusted_total_q25 <= rt$totals$adjusted_total_median &&
                rt$totals$adjusted_total_median <= rt$totals$adjusted_total_q75)
})

test_that("targeted draws from several regions are weighted (reference)", {
  # The default: regions widened by 0.1, 0.25 and 0.5 SD; the kept draws
  # carry importance weights. Weighted means agree with rejection sampling
  # (inst/validation/reference_v10_targeted.py).
  m <- con_model(rp = 1.2)
  rt <- suppressWarnings(deconflate(m, n_draws = 300, seed = 11, constraint = dc_constraint(draws = "targeted")))
  cn <- rt$constraint$draws
  tw <- cn$targeted
  expect_equal(tw$margins, c(0.1, 0.25, 0.5))
  expect_equal(sum(tw$proposals), cn$n_tried)
  expect_equal(tw$proposals / sum(tw$proposals), c(0.7, 0.15, 0.15), tolerance = 0.01)
  expect_equal(sum(tw$kept), cn$n_kept)
  expect_equal(cn$n_kept, 300)
  expect_equal(sum(tw$weight), 1)
  expect_equal(tw$rho[1], 1)
  expect_true(all(diff(tw$rho) >= 0))
  w <- rt$draws$weights
  expect_length(w, nrow(rt$draws$values))
  expect_equal(sum(w), 1)
  expect_equal(tw$ess, 1 / sum(w^2))
  v <- rt$draws$values
  expect_true(all(v[, paste0("adjusted:", c("LAM", "MAS", "MET", "SCK", "RP"))] >= 0))
  expect_equal(sum(w * v[, "adjusted:SCK"]), 0.407, tolerance = 0.25)
  expect_equal(sum(w * v[, "adjusted:RP"]), 0.822, tolerance = 0.2)
  expect_equal(sum(w * v[, "total"]), 2.440, tolerance = 0.05)
  # The summaries are weighted.
  expect_equal(rt$totals$adjusted_total_mean, sum(w * v[, "total"]))
  expect_true(any(grepl("effective number of draws", rt$notes)))
  # The central result does not depend on the draws.
  r0 <- suppressWarnings(deconflate(m, n_draws = 0, constraint = "nonnegative"))
  expect_equal(rt$adjusted$adjusted, r0$adjusted$adjusted, tolerance = 1e-8)
})

test_that("parallel search and targeted draws give the results of one core", {
  skip_on_cran()
  skip_if(parallel::detectCores() < 2L)
  cl <- suppressMessages(start_cluster(2L))
  ok <- !is.null(cl)
  stop_cluster(cl)
  skip_if_not(ok, "parallel workers cannot load this version of deconflate (install it first)")
  m <- con_model(rp = 1.2)
  r1 <- suppressWarnings(deconflate(m, n_draws = 60, seed = 5, constraint = dc_constraint(draws = "targeted")))
  r2 <- suppressWarnings(deconflate(m, n_draws = 60, seed = 5, constraint = dc_constraint(draws = "targeted"), cores = 2))
  # The search's runs warm-start differently on each worker: the nearest
  # inputs agree to the search's tolerance.
  expect_equal(dc_nearest_inputs(r2)$distance, dc_nearest_inputs(r1)$distance, tolerance = 1e-6)
  expect_equal(r2$adjusted$adjusted, r1$adjusted$adjusted, tolerance = 1e-6)
  # Draws from the same nearest inputs (start = r1): identical.
  r3 <- suppressWarnings(deconflate(m, n_draws = 60, seed = 5, constraint = dc_constraint(draws = "targeted", start = r1), cores = 2))
  r4 <- suppressWarnings(deconflate(m, n_draws = 60, seed = 5, constraint = dc_constraint(draws = "targeted", start = r1)))
  expect_equal(r3$draws$values, r4$draws$values, tolerance = 1e-12)
  expect_equal(r3$draws$weights, r4$draws$weights, tolerance = 1e-12)
})

test_that("weighted targeted draws recover a region the narrow margin cuts off", {
  # Toy: two standard normal scores; the linearised constraint is z_a >= 0,
  # but the true region is z_a >= -0.2, beyond the narrow margin (0.1).
  # Target: z ~ N(0, I) given z_a >= -0.2, so E(z_a) = dnorm(-0.2) / pnorm(0.2)
  # and P(z_a < 0) = (0.5 - pnorm(-0.2)) / pnorm(0.2).
  search <- list(z = c(a = 0, b = 0), c = 0, J = matrix(c(1, 0), 1L), keys = c("a", "b"), reached = TRUE)
  specs <- list(a = NULL, b = NULL)
  run <- function(margin, n = 40000L) {
    set.seed(3)
    gen <- targeted_uniforms(specs, search, margin)
    U <- gen(n)$U
    z <- stats::qnorm(U)
    keep <- z[, "a"] >= -0.2
    w <- attr(gen, "weights")(U[keep, , drop = FALSE])
    list(mean = sum(w * z[keep, "a"]), below = sum(w * (z[keep, "a"] < 0)), b = sum(w * z[keep, "b"]),
         info = attr(gen, "info")(U[keep, , drop = FALSE], w))
  }
  exact_mean <- stats::dnorm(-0.2) / stats::pnorm(0.2)
  exact_below <- (0.5 - stats::pnorm(-0.2)) / stats::pnorm(0.2)
  mix <- run(c(0.1, 0.25, 0.5))
  expect_lt(abs(mix$mean - exact_mean), 0.02)
  expect_lt(abs(mix$below - exact_below), 0.01)
  expect_lt(abs(mix$b), 0.03)
  # The ratios of the regions' masses: pnorm(0.25) / pnorm(0.1), pnorm(0.5) / pnorm(0.1).
  expect_equal(mix$info$rho, c(1, stats::pnorm(0.25) / stats::pnorm(0.1), stats::pnorm(0.5) / stats::pnorm(0.1)),
               tolerance = 0.02)
  # The weight beyond the linearised boundary and the narrow margin.
  expect_gt(sum(mix$info$weight[-1]), 0.03)
  expect_equal(mix$info$weight[3], 0)
  # The narrow margin alone misses the draws with z_a below -0.1: biased.
  narrow <- run(0.1)
  expect_gt(narrow$mean - exact_mean, 0.04)
  expect_lt(narrow$below, exact_below - 0.04)
})

test_that("a saved result is the start of the nearest-inputs search", {
  m <- con_model(rp = 1.2)
  r0 <- suppressWarnings(deconflate(m, n_draws = 0, constraint = "nonnegative"))
  n0 <- dc_nearest_inputs(r0)
  expect_gt(n0$iterations, 0)
  # The same problem: the search is not repeated.
  rs <- suppressWarnings(deconflate(m, n_draws = 0, constraint = dc_constraint(start = r0)))
  ns <- dc_nearest_inputs(rs)
  expect_equal(ns$iterations, 0L)
  expect_lte(ns$runs, 2L)
  expect_match(ns$message, "not repeated")
  expect_equal(rs$adjusted$adjusted, r0$adjusted$adjusted, tolerance = 1e-10)
  expect_identical(rs$constraint$search$J, r0$constraint$search$J)
  expect_output(print(dc_constraint(start = r0)), "saved result")
  # The targeted draws can follow at once (the saved linearisation).
  rd <- suppressWarnings(deconflate(m, n_draws = 50, seed = 2, constraint = dc_constraint(start = r0, draws = "targeted")))
  expect_equal(rd$constraint$draws$method, "targeted")
  expect_equal(rd$adjusted$adjusted, r0$adjusted$adjusted, tolerance = 1e-10)
  # Only the shifts (dc_nearest_inputs(), or a changed model): the search
  # starts there and ends where it would from the entered inputs.
  rn <- suppressWarnings(deconflate(m, n_draws = 0, constraint = dc_constraint(start = n0)))
  expect_gt(dc_nearest_inputs(rn)$iterations, 0)
  expect_equal(rn$adjusted$adjusted, r0$adjusted$adjusted, tolerance = 1e-4)
  m2 <- con_model(rp = 1.3)
  f2 <- suppressWarnings(deconflate(m2, n_draws = 0, constraint = "nonnegative"))
  s2 <- suppressWarnings(deconflate(m2, n_draws = 0, constraint = dc_constraint(start = r0)))
  expect_equal(s2$adjusted$adjusted, f2$adjusted$adjusted, tolerance = 1e-4)
  expect_equal(dc_nearest_inputs(s2)$distance, dc_nearest_inputs(f2)$distance, tolerance = 1e-4)
  # Not a constrained result.
  free <- suppressWarnings(deconflate(m, n_draws = 0))
  expect_error(dc_constraint(start = free), class = "deconflate_invalid_input")
  expect_error(dc_constraint(start = list()), class = "deconflate_invalid_input")
})

test_that("event impacts are held at a hazard ratio of 1", {
  m <- dc_model(supp_population(), dc_impacts(ids3, c(1.5, 2.0, 0.9), measure = "HR", outcome = "culling"),
                distributions = list("impacts:3" = dist_lognormal_ci(0.9, 0.6, 1.35),
                                     "impacts:2" = dist_lognormal_ci(2.0, 1.5, 2.7)))
  r0 <- deconflate(m, overall_risk = 0.25, n_draws = 0)
  expect_lt(adj_of(r0, "d3"), 1)
  rc <- deconflate(m, overall_risk = 0.25, n_draws = 0, constraint = "nonnegative")
  expect_equal(adj_of(rc, "d3"), 1, tolerance = 1e-6)
  nr <- dc_nearest_inputs(rc)
  expect_true(nr$converged)
  expect_gt(nr$inputs$shift_sd[nr$inputs$key == "impacts:3"], 0)
  rd <- suppressWarnings(deconflate(m, overall_risk = 0.25, n_draws = 60, seed = 1, constraint = "nonnegative"))
  expect_true(all(rd$draws$values[, "adjusted:d3"] >= 1))
  # raw_sign: d3's raw HR (0.9) is below 1, so its adjusted HR may stay below 1.
  rr <- deconflate(m, overall_risk = 0.25, n_draws = 0, constraint = "raw_sign")
  expect_equal(rr$constraint$targets$sign, c(1, 1, -1))
  expect_equal(rr$constraint$nearest$distance, 0)
  expect_equal(adj_of(rr, "d3"), adj_of(r0, "d3"))
})

two_tables <- function(culling_dists = TRUE, met_hr = 0.95) {
  m <- con_model()
  d <- m$distributions
  names(d) <- sub("^impacts:", "impacts:yield:", names(d))
  hr <- c(1.6, 1.4, met_hr, 1.2, 1.3)
  if (culling_dists) {
    d <- c(d, stats::setNames(lapply(hr, function(h) dist_lognormal_ci(h, h / 1.35, h * 1.35)),
                              paste0("impacts:culling:", 1:5)))
  }
  dc_model(dc_population(m$conditions, m$associations),
           list(yield = m$impacts, culling = dc_impacts(m$conditions$condition, hr, measure = "HR")),
           distributions = d)
}

test_that("several impact tables are constrained together", {
  res <- suppressWarnings(deconflate(two_tables(), overall_risk = list(culling = 0.25), n_draws = 0,
                                     constraint = "nonnegative"))
  nr <- dc_nearest_inputs(res)
  expect_true(nr$converged)
  y <- res$results$yield
  cu <- res$results$culling
  expect_gte(min(y$adjusted$adjusted), -1e-5)
  expect_gte(min(cu$adjusted$adjusted[cu$adjusted$kind == "condition"]), 1 - 1e-6)
  expect_lt(min(cu$unconstrained$adjusted$adjusted), 1)
  expect_s3_class(nr, "dc_nearest")
  expect_true("outcome" %in% names(nr$impacts))
  expect_true(all(c("SCK", "MET") %in% nr$impacts$condition[nr$impacts$at_no_effect]))
  expect_identical(res$results$yield$constraint$nearest, res$constraint$nearest)
  # Exempt by outcome.
  rx <- suppressWarnings(deconflate(two_tables(), overall_risk = list(culling = 0.25), n_draws = 0,
                                    constraint = dc_constraint(exempt = list(culling = "MET"))))
  expect_false(any(rx$constraint$targets$outcome == "culling" & rx$constraint$targets$condition == "MET"))
  # MET's culling hazard ratio (0.95) has no distribution and cannot be
  # raised to 1 by the associations: no inputs within reach satisfy the
  # constraint; the central results stay at the entered inputs.
  expect_warning(withCallingHandlers(
    rf <- deconflate(two_tables(culling_dists = FALSE), overall_risk = list(culling = 0.25), n_draws = 0,
                     constraint = "nonnegative"),
    deconflate_sign_change = function(w) invokeRestart("muffleWarning")),
    "No inputs within reach", class = "deconflate_constraint")
  nf <- dc_nearest_inputs(rf)
  expect_false(nf$converged)
  expect_null(rf$results$yield$unconstrained)
  # The single inputs that would satisfy it: among them MET's culling HR
  # (no distribution), raised above 0.95; with that value alone, MET's
  # adjusted culling HR is 1.
  s <- nf$single
  expect_true(nrow(s) > 0)
  hit <- s$key == "impacts:culling:3" & s$condition == "MET"
  expect_true(any(hit))
  expect_false(s$distribution[hit])
  need <- s$needed[hit]
  expect_gt(need, 0.95)
  r2 <- suppressWarnings(deconflate(two_tables(culling_dists = FALSE, met_hr = need),
                                    overall_risk = list(culling = 0.25), n_draws = 0))
  a2 <- r2$results$culling$adjusted
  expect_equal(a2$adjusted[a2$condition == "MET"], 1, tolerance = 1e-5)
  expect_output(print(nf), "no distribution")
})

test_that("invalid constraints are refused", {
  m <- example_supplement()
  expect_error(deconflate(m, n_draws = 0, constraint = "none"), class = "deconflate_invalid_input")
  expect_error(deconflate(m, n_draws = 0, constraint = "no_benefit"), class = "deconflate_invalid_input")
  expect_error(dc_constraint(sign = "up"), class = "deconflate_invalid_input")
  expect_error(dc_constraint(by_condition = "nonpositive"), class = "deconflate_invalid_input")
  expect_error(deconflate(m, n_draws = 0, constraint = dc_constraint(by_condition = c(x9 = "nonpositive"))),
               class = "deconflate_invalid_input")
  expect_error(deconflate(m, n_draws = 0, constraint = dc_constraint(exempt = "x9")), class = "deconflate_invalid_input")
  expect_error(deconflate(m, n_draws = 0, constraint = dc_constraint(exempt = c("d1", "d2", "d3"))),
               class = "deconflate_invalid_input")
  expect_error(deconflate(m, n_draws = 10, constraint = "nonnegative", max_draws = 5), class = "deconflate_invalid_input")
  expect_error(dc_nearest_inputs(deconflate(m, n_draws = 0)), class = "deconflate_invalid_input")
  expect_output(print(dc_constraint(exempt = "d3")), "Exempt: d3")
  expect_output(print(dc_constraint(by_condition = c(d2 = "nonpositive"))), "d2 nonpositive")
})

test_that("the diagnosis compares with the same raw values as the warnings", {
  # Crude and adjusted rows of d1: the raw value is the crude row's.
  m <- example_supplement()
  im <- dc_impacts(c("d1", "d1", "d2", "d3"), c(2.5, 1.9, 5, 7.5), adjusted_for = c(NA, "d2", NA, NA))
  m3 <- dc_model(m$conditions, im, associations = m$associations,
                 distributions = list("impacts:1" = dist_normal(2.5, 0.5), "impacts:2" = dist_normal(1.9, 0.4)))
  r <- deconflate(m3, n_draws = 0, diagnose = TRUE)
  f <- r$problems$flagged
  expect_equal(f$raw[f$condition == "d1"], 2.5)
  # Several crude rows: the random-effects pooled value, as in $adjusted.
  lam <- read_five("impacts_yield.csv")
  lam <- add_pooled_row(lam, "impacts", dc_impacts("LAM", 2.0, study = "Study 6"), dist_normal(2.0, 0.5))$model
  lam <- add_pooled_row(lam, "impacts", dc_impacts("LAM", 6.5, study = "Study 7"), dist_normal(6.5, 0.7))$model
  rl <- deconflate(lam, n_draws = 0, diagnose = TRUE)
  fl <- rl$problems$flagged
  expect_equal(fl$raw[fl$condition == "LAM"], rl$adjusted$raw[rl$adjusted$condition == "LAM"], tolerance = 1e-12)
  h <- rl$heterogeneity
  expect_equal(fl$raw[fl$condition == "LAM"], h$pooled[h$table == "impacts" & h$item == "LAM"], tolerance = 1e-10)
})
