# Unknown interactions of three or more conditions in the sensitivity tools
# (v0.7 item 4).

test_that("set_combination() adds an interaction of three conditions", {
  m <- read_five("impacts_yield.csv")
  m3 <- set_combination(m, c("SCK", "LAM", "MAS"), 0.5)
  im <- m3$impacts
  expect_equal(utils::tail(im$condition, 1), "LAM;MAS;SCK")
  expect_equal(utils::tail(im$adjusted_for, 1), "all")
  res <- deconflate(m3, n_draws = 0)
  expect_equal(res$adjusted$adjusted[res$adjusted$condition == "LAM;MAS;SCK"], 0.5, tolerance = 1e-9)
  # Replaced, not added, when set again
  m4 <- set_combination(m3, c("LAM", "MAS", "SCK"), -0.2)
  expect_equal(nrow(m4$impacts), nrow(m3$impacts))
  expect_equal(utils::tail(m4$impacts$value, 1), -0.2)
  expect_error(set_combination(m, c("LAM", "LAM"), 1), "two different")
  expect_error(set_combination(m, c("LAM", "zz", "MAS"), 1), "Unknown conditions")
  # Pairs as before
  expect_equal(set_interaction(m, "MAS", "LAM", 1)$impacts$condition[nrow(m$impacts) + 1L], "LAM;MAS")
})

test_that("sensitivity() varies requested interactions of three or more conditions", {
  res <- deconflate(read_five("impacts_yield.csv"), n_draws = 0)
  s0 <- sensitivity(res, inputs = "unknown")
  expect_false(any(grepl("^interaction:[^;]+;[^;]+;", s0$inputs$input)))
  s <- sensitivity(res, inputs = "unknown", interactions = list(c("SCK", "LAM", "MAS")))
  row <- s$inputs[s$inputs$input == "interaction:LAM;MAS;SCK", ]
  expect_equal(nrow(row), 1L)
  adj <- stats::setNames(res$adjusted$adjusted, res$adjusted$condition)
  half <- 0.5 * min(abs(adj[c("LAM", "MAS", "SCK")]))
  expect_equal(c(row$low, row$high), c(-half, half), tolerance = 1e-12)
  expect_match(row$range, "smallest")
  expect_equal(row$label, "LAM;MAS;SCK interaction (unknown)")
  # Each end is the model with that interaction.
  lo <- deconflate(set_combination(res$model, c("LAM", "MAS", "SCK"), -half), n_draws = 0)
  expect_equal(row$total_low, lo$totals$adjusted_total, tolerance = 1e-8)
  # Every triple
  st <- sensitivity(res, inputs = "unknown", interactions = "triples")
  expect_equal(sum(grepl("^interaction:[^;]+;[^;]+;[^;]+$", st$inputs$input)), choose(5, 3))
  expect_error(sensitivity(res, interactions = list(c("LAM", "MAS"))), "three or more")
  expect_error(sensitivity(res, interactions = list(c("LAM", "MAS", "zz"))), "three or more")
  # Event impacts: a hazard ratio from 0.67 to 1.5
  cu <- cull_five(overall_risk = 0.25)
  sc <- sensitivity(cu, inputs = "unknown", interactions = list(c("LAM", "MAS", "SCK")))
  rc <- sc$inputs[sc$inputs$input == "interaction:LAM;MAS;SCK", ]
  expect_equal(c(rc$low, rc$high), c(0.67, 1.5))
})

test_that("threshold() searches an interaction of three conditions", {
  res <- deconflate(read_five("impacts_yield.csv"), n_draws = 0)
  # The aggregate is linear in the interaction: the threshold is where it
  # gives the aggregate of the model with the interaction at 0.5.
  target <- deconflate(set_combination(res$model, c("LAM", "MAS", "SCK"), 0.5), n_draws = 0)$totals$adjusted_total
  th <- threshold(res, "interaction:LAM;MAS;SCK", conclusion = "total", target = target, n_grid = 11)
  expect_s3_class(th, "dc_threshold")
  expect_equal(th$thresholds$threshold, 0.5, tolerance = 1e-6)
  adj <- stats::setNames(res$adjusted$adjusted, res$adjusted$condition)
  w <- min(abs(adj[c("LAM", "MAS", "SCK")]))
  expect_equal(th$range, c(-w, w), tolerance = 1e-12)
  expect_equal(th$label, "LAM;MAS;SCK interaction")
  expect_error(threshold(res, "interaction:LAM", c(-1, 1)), "at least two conditions")
  # Chosen among the inputs that matter, when requested
  th2 <- threshold(res, conclusion = "total", target = target, inputs = "unknown", top = 1,
                   interactions = list(c("LAM", "MAS", "SCK")), n_grid = 5)
  expect_true(inherits(th2, "dc_threshold") || inherits(th2, "dc_threshold_set"))
})
