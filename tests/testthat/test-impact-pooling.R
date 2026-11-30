# Random-effects pooling of impact rows about the same quantity (found in the
# revised 2024 analysis: several crude yield estimates of one condition).

# DerSimonian-Laird by hand (independent of pool_values()).
dl <- function(z, se) {
  w <- 1 / se^2
  zf <- sum(w * z) / sum(w)
  Q <- sum(w * (z - zf)^2)
  tau2 <- max(0, (Q - (length(z) - 1)) / (sum(w) - sum(w^2) / sum(w)))
  ws <- 1 / (se^2 + tau2)
  list(mean = sum(ws * z) / sum(ws), se = sqrt(1 / sum(ws)), tau2 = tau2, Q = Q, fixed = zf, se_fixed = sqrt(1 / sum(w)))
}

# The five-condition yield model with two more crude rows for LAM.
three_lam <- function() {
  m <- read_five("impacts_yield.csv")
  m <- add_pooled_row(m, "impacts", dc_impacts("LAM", 2.0, study = "Study 6"), dist_normal(2.0, 0.5))$model
  add_pooled_row(m, "impacts", dc_impacts("LAM", 6.5, study = "Study 7"), dist_normal(6.5, 0.7))$model
}

# The same model with the LAM rows replaced by one row.
one_lam <- function(m, value, sd) {
  hit <- m$impacts$condition == "LAM"
  m1 <- replace_rows(m, "impacts", hit, dc_impacts("LAM", value, study = "pooled"))
  r <- m1$impacts$row[m1$impacts$condition == "LAM"]
  m1$distributions[[paste0("impacts:", r)]] <- dist_normal(value, sd)
  m1
}

test_that("crude impact rows of one condition are pooled with random effects", {
  m <- three_lam()
  ref <- dl(c(4.8, 2.0, 6.5), c(0.9, 0.5, 0.7))
  res <- deconflate(m, n_draws = 0)
  h <- res$heterogeneity
  hl <- h[h$table == "impacts" & h$item == "LAM", ]
  expect_equal(nrow(hl), 1L)
  expect_equal(hl$pooled, ref$mean, tolerance = 1e-10)
  expect_equal(hl$tau2, ref$tau2, tolerance = 1e-10)
  expect_equal(hl$Q, ref$Q, tolerance = 1e-10)
  expect_equal(hl$method, "random")
  expect_equal(hl$rows, "1, 6, 7")
  # The raw value of LAM is its rows' pooled value.
  expect_equal(res$adjusted$raw[res$adjusted$condition == "LAM"], ref$mean, tolerance = 1e-10)
  expect_true(any(grepl("Several impact rows about the same quantity were pooled for 1 item", res$notes, fixed = TRUE)))
  # The fit gives the group its random-effects mean: the same result as one
  # row at that mean.
  r1 <- deconflate(one_lam(m, ref$mean, ref$se), n_draws = 0)
  expect_equal(res$adjusted$adjusted, r1$adjusted$adjusted, tolerance = 1e-9)
  expect_equal(res$totals$adjusted_total, r1$totals$adjusted_total, tolerance = 1e-9)
  expect_equal(res$totals$raw_total, r1$totals$raw_total, tolerance = 1e-9)
  # Fixed effect: the inverse-variance weighted mean, as before.
  rf <- deconflate(m, n_draws = 0, pool = "fixed")
  hf <- rf$heterogeneity[rf$heterogeneity$item == "LAM", ]
  expect_equal(hf$pooled, ref$fixed, tolerance = 1e-10)
  expect_equal(hf$method, "fixed")
  r1f <- deconflate(one_lam(m, ref$fixed, ref$se_fixed), n_draws = 0)
  expect_equal(rf$adjusted$adjusted, r1f$adjusted$adjusted, tolerance = 1e-9)
})

test_that("rows about different quantities are not pooled together", {
  m <- three_lam()
  # A LAM row adjusted for MAS is another quantity.
  m <- add_pooled_row(m, "impacts", dc_impacts("LAM", 3.0, adjusted_for = "MAS", study = "Study 8"),
                      dist_normal(3.0, 0.6))$model
  res <- deconflate(m, n_draws = 0)
  h <- res$heterogeneity[res$heterogeneity$table == "impacts" & res$heterogeneity$item != "all impact rows", ]
  expect_equal(h$item, "LAM")
  expect_equal(h$k, 3L)
  # Exact rows win, as for association rows.
  m2 <- add_pooled_row(read_five("impacts_yield.csv"), "impacts", dc_impacts("SCK", 3.5, study = "Study 9"),
                       dist_normal(3.5, 0.4))$model
  r2 <- deconflate(m2, n_draws = 0)
  h2 <- r2$heterogeneity[r2$heterogeneity$item == "SCK", ]
  expect_equal(h2$method, "exact row")
  expect_equal(r2$adjusted$adjusted[r2$adjusted$condition == "SCK"],
               deconflate(read_five("impacts_yield.csv"), n_draws = 0)$adjusted$adjusted[r2$adjusted$condition == "SCK"],
               tolerance = 1e-9)
})

test_that("event impact rows are pooled on the log scale", {
  m <- read_five("culling.csv")
  m <- add_pooled_row(m, "impacts", dc_impacts("LAM", 2.3, measure = "HR", study = "Study 6"),
                      dist_lognormal(log(2.3), (log(3.3) - log(1.6)) / (2 * stats::qnorm(0.975))))$model
  se1 <- (log(2.16) - log(1.40)) / (2 * stats::qnorm(0.975))
  ref <- dl(log(c(1.74, 2.3)), c(se1, (log(3.3) - log(1.6)) / (2 * stats::qnorm(0.975))))
  res <- deconflate(m, overall_risk = 0.25, n_draws = 0)
  hl <- res$heterogeneity[res$heterogeneity$table == "impacts" & res$heterogeneity$item == "LAM", ]
  expect_equal(hl$scale, "log HR")
  expect_equal(hl$pooled, exp(ref$mean), tolerance = 1e-8)
  # The same as one row at the pooled hazard ratio.
  aj <- m$impacts$adjusted_for
  hit <- m$impacts$condition == "LAM" & (is.na(aj) | aj == "")
  m1 <- replace_rows(m, "impacts", hit, dc_impacts("LAM", exp(ref$mean), measure = "HR", study = "pooled"))
  r <- m1$impacts$row[m1$impacts$study == "pooled"]
  m1$distributions[[paste0("impacts:", r)]] <- dist_lognormal(ref$mean, ref$se)
  r1 <- deconflate(m1, overall_risk = 0.25, n_draws = 0)
  expect_equal(res$adjusted$adjusted, r1$adjusted$adjusted, tolerance = 1e-7)
})

test_that("draws add the between-study variation of pooled impact rows", {
  m <- three_lam()
  ref <- dl(c(4.8, 2.0, 6.5), c(0.9, 0.5, 0.7))
  rd <- deconflate(m, n_draws = 400, seed = 1)
  expect_true("between:impacts:1,6,7" %in% colnames(rd$draws$params))
  # With the other impact rows and the probabilities fixed, the raw total
  # (the conditions unrelated: sum of p times each condition's pooled value)
  # varies with the random-effects SD of the pooled LAM value. The
  # association rows keep their distributions (two of them are pooled).
  m0 <- m
  keep <- grepl("^impacts:(1|6|7)$", names(m0$distributions)) | startsWith(names(m0$distributions), "associations:")
  m0$distributions <- m0$distributions[keep]
  r0 <- deconflate(m0, n_draws = 2000, seed = 2)
  p_lam <- m0$conditions$prob[m0$conditions$condition == "LAM"]
  expect_equal(stats::sd(r0$draws$values[, "raw_total"]), p_lam * ref$se, tolerance = 0.08)
  # Fixed effect: no between-study deviate.
  rf <- deconflate(m, n_draws = 20, seed = 1, pool = "fixed")
  expect_false(any(startsWith(colnames(rf$draws$params), "between:impacts")))
})

test_that("pooled impact rows with several outcomes", {
  f <- function(x) extdata("five_diseases", x)
  y <- utils::read.csv(f("impacts_yield.csv"), stringsAsFactors = FALSE)
  extra <- y[c(1, 1), ]
  extra$value <- c(2.0, 6.5)
  extra$study <- c("Study 6", "Study 7")
  extra$p1 <- c(2.0, 6.5)
  extra$p2 <- c(0.5, 0.7)
  tmp <- tempfile(fileext = ".csv")
  utils::write.csv(rbind(y, extra), tmp, row.names = FALSE, na = "")
  m <- suppressMessages(dc_read_inputs(conditions = f("diseases.csv"), associations = f("associations.csv"),
                                       impacts = list(yield = tmp, welfare = f("impacts_welfare.csv"))))
  res <- deconflate(m, n_draws = 30, seed = 3)
  expect_true(any(res$results$yield$heterogeneity$item == "LAM"))
  expect_false(any(res$results$welfare$heterogeneity$item == "LAM", na.rm = TRUE))
  expect_true("between:impacts:yield:1,6,7" %in% colnames(res$draws$params))
  expect_gt(nrow(res$results$yield$draws$values), 20L)
})
