# The package's conditions: classes by kind, the fields they carry, and the
# helpers in R/conditions.R.

catch <- function(expr) tryCatch(expr, condition = function(cond) cond)

test_that("each kind of error has its class and the shared class", {
  for (k in names(error_kinds)) {
    e <- catch(dc_stop(k, "boom"))
    expect_s3_class(e, error_kinds[[k]])
    expect_s3_class(e, "deconflate_error")
    expect_s3_class(e, "error")
    expect_identical(conditionMessage(e), "boom")
    expect_null(conditionCall(e))
  }
  # Problems in input tables are invalid input as well.
  e <- catch(dc_stop("input_problems", "bad tables"))
  expect_identical(class(e)[1:3], c("deconflate_input_problems", "deconflate_invalid_input", "deconflate_error"))
})

test_that("each kind of warning has its class and the shared class", {
  for (k in names(warning_kinds)) {
    w <- catch(dc_warn(k, "careful"))
    expect_s3_class(w, warning_kinds[[k]])
    expect_s3_class(w, "deconflate_warning")
    expect_s3_class(w, "warning")
    expect_false(inherits(w, "deconflate_error"))
  }
  expect_warning(dc_warn("sign_change", "careful"), class = "deconflate_sign_change")
})

test_that("named values become fields of the condition", {
  e <- catch(dc_stop("singular", "x", table = "impacts", rows = c(2L, 5L), terms = "d1"))
  expect_identical(e$table, "impacts")
  expect_identical(e$rows, c(2L, 5L))
  expect_identical(e$terms, "d1")
  w <- catch(dc_warn("nonconvergence", "x", residual = 0.25))
  expect_identical(w$residual, 0.25)
})

test_that("notes are messages with a final newline and their own classes", {
  m <- catch(dc_note("hello"))
  expect_s3_class(m, "deconflate_message")
  expect_s3_class(m, "message")
  expect_false(inherits(m, "deconflate_input_notes"))
  expect_identical(conditionMessage(m), "hello\n")
  m <- catch(dc_note("two notes", problems = data.frame(a = 1:2), kind = "input_notes"))
  expect_identical(class(m)[1:2], c("deconflate_input_notes", "deconflate_message"))
  expect_equal(nrow(m$problems), 2)
  expect_message(dc_note("shown"), "shown")
  expect_silent(suppressMessages(dc_note("hidden")))
})

test_that("failure_kind() labels package errors by kind and others as 'error'", {
  labels <- c(infeasible = "infeasible", singular = "singular", nonconvergence = "nonconvergence",
              unsupported = "unsupported", nonfinite = "nonfinite", input = "invalid_input",
              input_problems = "invalid_input")
  for (k in names(labels)) {
    expect_identical(failure_kind(catch(dc_stop(k, "x"))), labels[[k]], info = k)
  }
  expect_identical(failure_kind(simpleError("plain")), "error")
  expect_identical(failure_kind(catch(stop("plain"))), "error")
})

test_that("arg_choice() matches like match.arg() and fails as invalid input", {
  pick <- function(how = c("random", "fixed", "none")) arg_choice(how)
  expect_identical(pick(), "random")
  expect_identical(pick("fix"), "fixed")
  expect_identical(pick("none"), "none")
  e <- catch(pick("other"))
  expect_s3_class(e, "deconflate_invalid_input")
  expect_identical(conditionMessage(e), "`how` takes one of: 'random', 'fixed', 'none'.")

  # Explicit choices, several values, and a name for the message.
  expect_identical(arg_choice("b", c("a", "b")), "b")
  expect_identical(arg_choice(NULL, c("a", "b")), "a")
  expect_identical(arg_choice(c("a", "c"), c("a", "b", "c"), several_ok = TRUE), c("a", "c"))
  e <- catch(arg_choice("z", c("a", "b"), several_ok = TRUE, name = "types"))
  expect_s3_class(e, "deconflate_invalid_input")
  expect_match(conditionMessage(e), "`types` takes one or more of: 'a', 'b'.", fixed = TRUE)
})

test_that("an invalid choice in an exported function names the argument", {
  e <- catch(deconflate(example_supplement(), n_draws = 10, sampling = "nonsense"))
  expect_s3_class(e, "deconflate_invalid_input")
  expect_match(conditionMessage(e), "`sampling` takes one of", fixed = TRUE)
})

test_that("root_or_stop() returns the root or a classed error with fields", {
  expect_equal(root_or_stop(function(x) x - 0.3, c(0, 1), "infeasible", "none", tol = 1e-12), 0.3,
               tolerance = 1e-10)
  e <- catch(root_or_stop(function(x) x^2 + 1, c(0, 1), "infeasible", "No root here.",
                          table = "associations", row = 4L, tol = 1e-12))
  expect_s3_class(e, "deconflate_infeasible")
  expect_identical(conditionMessage(e), "No root here.")
  expect_identical(e$row, 4L)
})

test_that("solve_square() solves, or stops as singular", {
  A <- matrix(c(2, 0, 0, 4), 2)
  expect_equal(solve_square(A, c(2, 8)), c(1, 2))
  e <- catch(solve_square(matrix(c(1, 2, 2, 4), 2), c(1, 1)))
  expect_s3_class(e, "deconflate_singular")
  expect_match(conditionMessage(e), "no unique solution")
})

test_that("identify_terms() names the terms that the rows leave open", {
  A <- rbind(c(1, 1, 0), c(2, 2, 0), c(0, 0, 1))
  e <- catch(identify_terms(A, c("a", "b", "c")))
  expect_s3_class(e, "deconflate_singular")
  expect_identical(e$terms, c("a", "b"))
  expect_true(identify_terms(diag(3), c("a", "b", "c")))
})

test_that("exact impact rows that disagree name the rows, largest residual first", {
  m <- dc_model(supp_population(), dc_impacts(c("d1", "d1", "d2", "d3"), c(1, 2, 1, 1)))
  e <- catch(deconflate(m, n_draws = 0))
  expect_s3_class(e, "deconflate_infeasible")
  expect_identical(e$table, "impacts")
  expect_setequal(e$rows[1:2], 1:2)
  expect_equal(abs(e$residuals[1:2]), c(0.5, 0.5))
  expect_true(all(diff(abs(e$residuals)) <= 1e-12))
})

test_that("association rows that disagree name the rows", {
  a <- dc_associations(c("d1", "d1", "d2"), c("d2", "d2", "d3"), c(2, 3, 3))
  m <- dc_model(dc_population(dc_conditions(ids3, c(0.10, 0.15, 0.20)), a), dc_impacts(ids3, c(1, 1, 1)))
  e <- catch(deconflate(m, n_draws = 0))
  expect_s3_class(e, "deconflate_infeasible")
  expect_identical(e$table, "associations")
  expect_identical(as.integer(e$rows), 1:2)
})

test_that("crude pair rows that cannot hold together give the triples", {
  pop <- dc_population(dc_conditions(c("x", "y", "z"), c(0.5, 0.5, 0.5)),
                       dc_associations(c("x", "x", "y"), c("y", "z", "z"), c(25, 25, 0.04)))
  e <- catch(deconflate(dc_model(pop, dc_impacts(c("x", "y", "z"), c(2, 2, 2))), n_draws = 0))
  expect_s3_class(e, "deconflate_infeasible")
  expect_s3_class(e$triples, "data.frame")
  expect_identical(unname(unlist(e$triples[1, c("condition1", "condition2", "condition3")])), c("x", "y", "z"))
})

test_that("a Shapley allocation that skips cells warns with the amounts", {
  j <- fit_joint(supp_population())
  w <- catch(shapley_by_cell(j, function(x) sum(x), max_present = 1))
  expect_s3_class(w, "deconflate_incomplete_allocation")
  expect_s3_class(w, "deconflate_warning")
  out <- suppressWarnings(shapley_by_cell(j, function(x) sum(x), max_present = 1))
  expect_equal(w$total, attr(out, "total"))
  expect_equal(w$skipped_mass, attr(out, "skipped_mass"))
  expect_equal(w$skipped_loss, attr(out, "skipped_loss"))
  expect_true(w$skipped_mass > 0 && w$skipped_loss > 0)
})

test_that("dc_read_inputs() errors carry the problems table", {
  f <- function(x) extdata("example_with_errors", x)
  e <- catch(dc_read_inputs(conditions = f("diseases.csv"), associations = f("associations.csv"),
                            impacts = f("impacts_yield.csv")))
  expect_s3_class(e, "deconflate_input_problems")
  expect_s3_class(e, "deconflate_invalid_input")
  pr <- dc_check_inputs(conditions = f("diseases.csv"), associations = f("associations.csv"),
                        impacts = f("impacts_yield.csv"))
  expect_equal(nrow(e$problems), nrow(pr))
  expect_true(all(c("table", "row", "column", "severity", "problem") %in% names(e$problems)))
})

test_that("notes from dc_read_inputs() are input notes carrying the table", {
  d <- data.frame(condition = ids3, value = c(0.10, 0.15, 0.20), label = c("A", "B", "C"))
  a <- data.frame(condition = c("d1", "d1", "d2"), associated_with = c("d2", "d3", "d3"),
                  measure = "OR", value = c(2, 1, 3))
  i <- data.frame(condition = ids3, value = c(1, 2, 3))
  m <- catch(dc_read_inputs(conditions = d, associations = a, impacts = i))
  expect_s3_class(m, "deconflate_input_notes")
  expect_s3_class(m, "deconflate_message")
  expect_true(nrow(m$problems) >= 1)
  expect_true(all(m$problems$severity == "note"))
  expect_s3_class(suppressMessages(dc_read_inputs(conditions = d, associations = a, impacts = i)), "dc_model")
})
