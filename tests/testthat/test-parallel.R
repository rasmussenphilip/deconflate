# Parallel runs (deconflate(cores = )): the same draws as on one core.
# The workers load the installed deconflate, so these tests are skipped
# when it is not this version (install before testing).

test_that("the number of cores is checked", {
  expect_equal(check_cores(1), 1L)
  expect_gte(check_cores("auto"), 1L)
  expect_lte(check_cores("auto"), max(1L, parallel::detectCores()))
  expect_error(check_cores(0), class = "deconflate_invalid_input")
  expect_error(check_cores(1.5), class = "deconflate_invalid_input")
  expect_error(check_cores("all"), class = "deconflate_invalid_input")
  old <- options(deconflate.cores = 1L)
  on.exit(options(old))
  expect_equal(check_cores(NULL), 1L)
  expect_message(n <- check_cores(100000L), "This computer has")
  expect_equal(n, as.integer(parallel::detectCores()))
  expect_error(deconflate(read_five("impacts_welfare.csv"), n_draws = 0, cores = -1), class = "deconflate_invalid_input")
})

workers_ok <- function() {
  if (parallel::detectCores() < 2L) return(FALSE)
  cl <- suppressMessages(start_cluster(2L))
  on.exit(stop_cluster(cl))
  !is.null(cl)
}

test_that("parallel draws are those of one core", {
  skip_on_cran()
  skip_if_not(workers_ok(), "parallel workers cannot load this version of deconflate (install it first)")
  w <- read_five("impacts_welfare.csv")
  r1 <- deconflate(w, n_draws = 60, seed = 4)
  r2 <- deconflate(w, n_draws = 60, seed = 4, cores = 2)
  expect_equal(r2$draws$values, r1$draws$values, tolerance = 1e-12)
  expect_equal(r2$adjusted, r1$adjusted, tolerance = 1e-12)
  expect_equal(r2$totals, r1$totals, tolerance = 1e-12)
  # Fewer draws than parallel_min_runs: one core, the same results.
  r3 <- deconflate(w, n_draws = 20, seed = 4, cores = 2)
  r4 <- deconflate(w, n_draws = 20, seed = 4)
  expect_equal(r3$draws$values, r4$draws$values, tolerance = 1e-12)
})
