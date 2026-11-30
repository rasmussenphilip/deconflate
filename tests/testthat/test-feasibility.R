# Joint feasibility of pairwise associations. Bob's counterexample: three
# conditions with p = 0.5 and odds ratios 20 (a:b), 20 (a:c) and 0.05 (b:c).
# Each 2x2 table is valid, but no population has all three
# (inst/validation/reference_v020.py).

t2_bad_pop <- function() {
  dc_population(dc_conditions(c("a", "b", "c"), c(0.5, 0.5, 0.5)),
                dc_associations(c("a", "a", "b"), c("b", "c", "c"), c(20, 20, 0.05)))
}
t2_bad_model <- function() dc_model(t2_bad_pop(), dc_impacts(c("a", "b", "c"), c(1, 2, 3)))

test_that("the triple screen detects an infeasible triple", {
  f <- check_feasibility(t2_bad_pop(), method = "triples")
  expect_false(f$feasible)
  expect_equal(f$triples$gap, 0.2258840035526648, tolerance = 1e-9)
  expect_equal(c(f$triples$condition1, f$triples$condition2, f$triples$condition3), c("a", "b", "c"))
  ok <- check_feasibility(example_supplement(), method = "triples")
  expect_equal(nrow(ok$triples), 0)
  expect_true(is.na(ok$feasible))
  expect_output(print(ok), "necessary condition only")
})

test_that("triples with an unknown pair are not screened", {
  # Without the b:c association, the triple is unconstrained: no conflict.
  pop <- t2_bad_pop()
  pop$associations <- pop$associations[1:2, ]
  expect_equal(pair_tables(pop)$status, c("specified", "specified", "unknown"))
  f <- check_feasibility(pop, method = "triples")
  expect_equal(nrow(f$triples), 0)
  expect_true(is.na(f$feasible))
  skip_if_not_installed("lpSolve")
  expect_true(check_feasibility(pop, method = "lp")$feasible)
  # No associations at all: nothing to check.
  none <- dc_population(dc_conditions(c("a", "b", "c"), c(0.5, 0.5, 0.5)))
  expect_true(check_feasibility(none, method = "lp")$feasible)
})

test_that("the LP check agrees and identifies the conflict", {
  skip_if_not_installed("lpSolve")
  f <- check_feasibility(t2_bad_pop(), method = "lp")
  expect_false(f$feasible)
  expect_equal(f$lp$objective, 0.2258840035526648, tolerance = 1e-7)
  expect_equal(f$method, "lp + triples")
  # The five-condition fixture has unknown pairs: only the given pairs are
  # constrained.
  expect_true(check_feasibility(read_five(), method = "lp")$feasible)
  expect_output(print(f), "NOT jointly feasible")
})

test_that("deconflate() checks that the associations can hold together", {
  m <- t2_bad_model()
  expect_error(deconflate(m), class = "deconflate_infeasible")
  res_s <- deconflate(example_supplement())
  expect_match(res_s$diagnostics$feasibility, "^joint distribution fitted")
  expect_error(deconflate(m, feasibility = "lp"), "has been removed", class = "deconflate_unsupported")
})

test_that("the full model stops when the joint distribution does not converge", {
  m <- t2_bad_model()
  m$associations <- rbind(m$associations, dc_associations("a", "b", 2, measure = "OR_ratio", among = "c")[, names(m$associations)])
  m$associations$row <- 1:4
  # Not the shortcut (an OR_ratio row): the joint fit fails.
  expect_error(suppressWarnings(deconflate(m, max_iter = 300)))
  expect_warning(j <- fit_joint(t2_bad_model(), max_iter = 300), class = "deconflate_nonconvergence")
  expect_false(j$converged)
  # So does the event model, which always uses the joint distribution.
  ev <- dc_model(t2_bad_pop(), dc_impacts(c("a", "b", "c"), c(1.5, 2, 1.3), measure = "HR"))
  expect_error(suppressWarnings(deconflate(ev, overall_risk = 0.25, max_iter = 300)),
               class = "deconflate_nonconvergence")
})
