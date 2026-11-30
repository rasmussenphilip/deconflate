# Printing details found in the 2024 rerun (November 2026).

test_that("warnings of several impact tables name their outcome", {
  m <- dc_model(supp_population(), list(milk = dc_impacts(ids3, c(0.1, 5, 7.5)),
                                        fat = dc_impacts(ids3, c(2.5, 5, 7.5))))
  expect_warning(deconflate(m, n_draws = 0), "Outcome 'milk': Adjusted impacts change sign for d1",
                 class = "deconflate_sign_change")
  w <- tryCatch(deconflate(m, n_draws = 0), deconflate_sign_change = function(w) w)
  expect_equal(w$outcome, "milk")
  expect_equal(w$terms, "d1")
})

test_that("wide diagnosis tables are printed in blocks that keep the input column", {
  tab <- data.frame(input = c("CM impact", "CM-SCM OR"), value = c("3.25", "3.05"),
                    CK = "+0.123 (1.5 SD up)", DA = "+0.123 (1.5 SD up)", LAM = "+0.123 (1.5 SD up)",
                    SCK = "+0.123 (1.5 SD up)", SCM = "+0.123 (1.5 SD up)", stringsAsFactors = FALSE)
  out <- utils::capture.output(print_blocks(tab, width = 60))
  heads <- grep("^ ?input", out, value = TRUE)
  expect_gt(length(heads), 1L)
  expect_true(all(grepl("value", heads)))
  expect_true(all(nchar(out) <= 60))
  expect_true(any(grepl("SCM", heads)))
  # A narrow table stays in one block
  expect_equal(length(grep("^ ?input", utils::capture.output(print_blocks(tab[, 1:3], width = 80)))), 1L)
})
