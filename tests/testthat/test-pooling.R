# Partial pooling of unknown interactions and associations (v0.7 item 5;
# design note section 24). Reference values:
# inst/validation/reference_v07_pooling.py.

sd_of <- function(d) d$q(stats::pnorm(1)) - d$q(0.5)

# The five-condition example without the association rows of LAM-RP, MAS-RP
# and RP-SCK (three unknown pairs).
five_without_rp <- function(impacts = "impacts_yield.csv") {
  f <- function(x) extdata("five_diseases", x)
  a <- utils::read.csv(f("associations.csv"), stringsAsFactors = FALSE)
  drop <- (a$condition == "RP" | a$associated_with == "RP") & !(a$condition == "MET" | a$associated_with == "MET")
  suppressMessages(dc_read_inputs(conditions = f("diseases.csv"), associations = a[!drop, ], impacts = f(impacts)))
}

test_that("unknown interactions pooled from the estimated ones (reference part 1)", {
  m <- read_five("impacts_welfare.csv")
  base <- deconflate(m, n_draws = 0)
  res <- deconflate(m, unknown_interactions = "pooled", n_draws = 0)
  pin <- res$settings$pooling$interactions
  expect_equal(pin$tau, 0.6013135083, tolerance = 1e-8)
  expect_equal(unname(pin$estimated), c(0.5219217843, 0.6971721817, -0.5712113497), tolerance = 1e-8)
  expect_equal(pin$terms, c("LAM;MET", "LAM;RP", "MAS;MET", "MAS;SCK", "MAS;RP", "MET;SCK", "SCK;RP"))
  sds <- vapply(pin$keys, function(k) sd_of(res$model$distributions[[k]]), numeric(1))
  expect_equal(unname(sds), c(1.9228554577, 1.2937553823, 1.9228554577, 0.6527610126, 1.2937553823, 0.6527610126,
                              0.6527610126), tolerance = 1e-7)
  # The central estimate is unchanged.
  expect_equal(res$totals$adjusted_total, base$totals$adjusted_total, tolerance = 1e-9)
  expect_equal(res$totals$adjusted_total, 4.1479565223, tolerance = 1e-8)
  expect_true(any(grepl("Unknown interactions pooled: 7 combinations", res$notes, fixed = TRUE)))
  expect_true(all(res$model$impacts$study[res$model$impacts$condition %in% pin$terms] == "pooled (unknown interaction)"))
  # Every unknown interaction at +1 SD
  m1 <- set_inputs(res$model, stats::setNames(sds, pin$keys))
  expect_equal(deconflate(m1, n_draws = 0)$totals$adjusted_total, 3.9091834606, tolerance = 1e-7)
  # Triples too
  r3 <- deconflate(m, unknown_interactions = "pooled", unknown_triples = TRUE, n_draws = 0)
  p3 <- r3$settings$pooling$interactions
  expect_equal(length(p3$terms), 17L)
  k <- p3$keys[p3$terms == "LAM;MAS;SCK"]
  expect_equal(sd_of(r3$model$distributions[[k]]), 0.6527610126, tolerance = 1e-7)
  # Draws include them; sensitivity() sees them as uncertain inputs.
  rd <- deconflate(m, unknown_interactions = "pooled", n_draws = 40, seed = 1)
  expect_true(all(pin$keys %in% colnames(rd$draws$params)))
  expect_gt(nrow(rd$draws$values), 30L)
  s <- sensitivity(rd, inputs = "entered", keys = pin$keys[1:2])
  expect_setequal(s$inputs$input, pin$keys[1:2])
})

test_that("unknown interactions: a given tau, event impacts, and errors", {
  y <- read_five("impacts_yield.csv")
  expect_error(deconflate(y, unknown_interactions = "pooled", n_draws = 0), "at least 3 estimated pairwise interactions")
  ry <- deconflate(y, unknown_interactions = 0.25, n_draws = 0)
  py <- ry$settings$pooling$interactions
  expect_equal(length(py$terms), 10L)
  adj <- stats::setNames(ry$adjusted$adjusted, ry$adjusted$condition)
  expect_equal(sd_of(ry$model$distributions[[py$keys[1]]]), 0.25 * min(abs(adj[c("LAM", "MAS")])), tolerance = 1e-9)
  expect_equal(ry$totals$adjusted_total, deconflate(y, n_draws = 0)$totals$adjusted_total, tolerance = 1e-9)
  # Event impacts: hazard ratio rows at 1, lognormal(0, tau)
  cm <- read_five("culling.csv")
  expect_error(deconflate(cm, overall_risk = 0.25, unknown_interactions = "pooled", n_draws = 0),
               "at least 3")
  rc <- deconflate(cm, overall_risk = 0.25, unknown_interactions = 0.2, n_draws = 0)
  pc <- rc$settings$pooling$interactions
  expect_equal(length(pc$terms), 9L)
  d1 <- rc$model$distributions[[pc$keys[1]]]
  expect_equal(d1$q(0.5), 1, tolerance = 1e-12)
  expect_equal(log(d1$q(stats::pnorm(1))), 0.2, tolerance = 1e-9)
  expect_equal(rc$attributable$summary$attributable, cull_five(overall_risk = 0.25)$attributable$summary$attributable,
               tolerance = 1e-7)
  # Errors
  expect_error(deconflate(y, unknown_interactions = "some", n_draws = 0), "must be")
  expect_error(deconflate(y, unknown_interactions = -1, n_draws = 0), "must be")
  expect_error(deconflate(y, unknown_triples = TRUE, n_draws = 0), "needs `unknown_interactions`")
  w <- suppressMessages(dc_read_inputs(conditions = extdata("five_diseases", "diseases.csv"),
                                       associations = extdata("five_diseases", "associations.csv"),
                                       impacts = extdata("five_diseases", "impacts_welfare.csv"),
                                       scale = "logit", bounds = c(0, 100)))
  expect_error(deconflate(w, overall_mean = 70, unknown_interactions = 0.2, n_draws = 0), "logit scale")
})

test_that("unknown associations pooled from the pairs with rows (reference part 2)", {
  m <- five_without_rp()
  r0 <- deconflate(m, n_draws = 0)
  expect_equal(r0$totals$adjusted_total, 2.7363269512, tolerance = 1e-7)
  res <- deconflate(m, unknown_associations = "pooled", n_draws = 0)
  pa <- res$settings$pooling$associations
  expect_equal(pa$meanlog, 0.7236484019, tolerance = 1e-7)
  expect_equal(pa$sdlog, 0.4935420492, tolerance = 1e-7)
  expect_equal(pa$odds_ratio, 2.0619422984, tolerance = 1e-7)
  expect_equal(pa$pairs, c("LAM-RP", "MAS-RP", "SCK-RP"))
  expect_equal(pa$n_estimated, 7L)
  expect_equal(res$totals$adjusted_total, 2.6459598150, tolerance = 1e-7)
  expect_equal(res$adjusted$adjusted, c(4.0211775337, 2.2779670459, 4.6902793515, 1.3671287172, 1.7122482203),
               tolerance = 1e-6)
  expect_true(any(grepl("Unknown associations pooled: 3 pairs", res$notes, fixed = TRUE)))
  expect_equal(nrow(res$unknown_pairs), 0L)
  d <- res$model$distributions[[pa$keys[1]]]
  expect_equal(log(d$q(0.5)), 0.7236484019, tolerance = 1e-7)
  # A distribution given
  rg <- deconflate(m, unknown_associations = dist_lognormal(log(1.5), 0.3), n_draws = 0)
  expect_equal(rg$settings$pooling$associations$odds_ratio, 1.5, tolerance = 1e-10)
  # Draws
  rd <- deconflate(m, unknown_associations = "pooled", n_draws = 30, seed = 2)
  expect_true(all(pa$keys %in% colnames(rd$draws$params)))
  # Every pair known: nothing to pool
  rf <- deconflate(read_five("impacts_yield.csv"), unknown_associations = "pooled", n_draws = 0)
  expect_null(rf$settings$pooling$associations)
  expect_true(any(grepl("nothing was pooled", rf$notes, fixed = TRUE)))
  expect_error(deconflate(m, unknown_associations = "maxent", n_draws = 0), "must be")
})

test_that("pooling with several impact tables", {
  f <- function(x) extdata("five_diseases", x)
  a <- utils::read.csv(f("associations.csv"), stringsAsFactors = FALSE)
  drop <- (a$condition == "RP" | a$associated_with == "RP") & !(a$condition == "MET" | a$associated_with == "MET")
  m <- suppressMessages(dc_read_inputs(conditions = f("diseases.csv"), associations = a[!drop, ],
                                       impacts = list(yield = f("impacts_yield.csv"), welfare = f("impacts_welfare.csv"))))
  res <- deconflate(m, unknown_associations = "pooled", unknown_interactions = 0.3, n_draws = 0)
  expect_equal(res$results$yield$totals$adjusted_total, 2.6459598150, tolerance = 1e-7)
  expect_identical(res$results$yield$model$associations, res$results$welfare$model$associations)
  expect_true(length(res$results$welfare$settings$pooling$interactions$terms) > 0)
  rd <- deconflate(m, unknown_associations = "pooled", n_draws = 20, seed = 3)
  expect_equal(nrow(rd$results$yield$draws$values), nrow(rd$results$welfare$draws$values))
  expect_true(all(res$results$yield$settings$pooling$associations$keys %in% colnames(rd$draws$params)))
})
