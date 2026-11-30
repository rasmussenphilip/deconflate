#' Worked example from the Supplementary File of Rasmussen et al. (2022)
#'
#' Three hypothetical conditions with prevalences 0.10, 0.15 and 0.20, yield
#' impacts of 2.5%, 5% and 7.5% (entered in percent, so results are in
#' percent), and odds ratios of 2 (d1:d2), 1 (d1:d3) and 3 (d2:d3). The
#' observed mean yield in the example is 10,000 units per animal per year.
#'
#' @return A [dc_model()].
#' @export
#' @examples
#' deconflate(example_supplement())
example_supplement <- function() {
  pop <- dc_population(
    dc_conditions(c("d1", "d2", "d3"), c(0.10, 0.15, 0.20)),
    dc_associations(c("d1", "d1", "d2"), c("d2", "d3", "d3"), c(2, 1, 3), measure = "OR")
  )
  dc_model(pop, dc_impacts(c("d1", "d2", "d3"), c(2.5, 5, 7.5), outcome = "yield", units = "%",
                           note = "Rasmussen et al. 2022, Table S1"))
}
