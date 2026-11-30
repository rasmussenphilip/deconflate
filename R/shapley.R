#' Shapley attribution of a general loss function over condition combinations
#'
#' Computes each condition's expected Shapley value for an arbitrary loss
#' function of the conditions a unit has. The calculation runs cell by cell
#' over the joint distribution ([fit_joint()]): within a combination, only
#' the conditions present are enumerated, so the cost depends on how many
#' conditions co-occur rather than on the total number of conditions. Shapley
#' values are linear in the game, so the expected Shapley value equals the
#' probability-weighted sum over cells.
#'
#' For additive loss functions the result has a closed form: each term is
#' split equally among the conditions it involves. The cell-wise calculation
#' is needed for non-additive losses, such as the attributable risk of
#' event impacts.
#'
#' @param joint A [fit_joint()] result.
#' @param loss A function of a named 0/1 vector (one element per condition)
#'   returning the loss for a unit with those conditions; a loss of zero for
#'   no condition is assumed.
#' @param max_present Cells with more conditions present than this are skipped
#'   (the cost grows as 2^k for a cell with k conditions). The default skips
#'   nothing. Skipped cells are reported: their probability (`skipped_mass`)
#'   and their expected loss (`skipped_loss`), which is the part of the total
#'   that is not allocated. When cells are skipped, a warning of class
#'   `deconflate_incomplete_allocation` is given, and its fields
#'   `total`, `skipped_mass` and `skipped_loss` hold these numbers.
#' @return A data frame with each condition's expected Shapley value and share
#'   (of the allocated amount, which is the total only when no cell is
#'   skipped), with attributes `total` (expected loss over all cells),
#'   `allocated` (the sum of the Shapley values), `skipped_mass` and
#'   `skipped_loss`.
#' @noRd
shapley_by_cell <- function(joint, loss, max_present = Inf) {
  if (!inherits(joint, "dc_joint")) dc_stop("input", "`joint` must come from fit_joint().")
  ids <- joint$conditions
  n <- length(ids)
  phi <- stats::setNames(numeric(n), ids)
  total <- 0
  skipped <- 0
  skipped_loss <- 0
  wcache <- list()
  # Every subset of the conditions present in a combination is itself a
  # combination, so the loss is evaluated at most once per combination
  # (cached by its binary code) rather than once per subset and cell.
  if (n > 52L) dc_stop("unsupported", "Cell-wise Shapley allocation supports at most 52 conditions.")
  bits <- 2^(seq_len(n) - 1)
  # Small n: a vector indexed by code; large n (sampled joints): a hash.
  if (n <= 20L) {
    vcache <- rep(NA_real_, 2^n)
    loss_of <- function(codes) {
      need <- unique(codes[is.na(vcache[codes + 1])])
      for (cd in need) {
        x <- stats::setNames(as.numeric(floor(cd / bits) %% 2 == 1), ids)
        vcache[cd + 1] <<- loss(x)
      }
      vcache[codes + 1]
    }
  } else {
    cache <- new.env(hash = TRUE, parent = emptyenv())
    loss_of <- function(codes) {
      vapply(codes, function(cd) {
        key <- sprintf("%.0f", cd)
        v <- cache[[key]]
        if (is.null(v)) {
          x <- stats::setNames(as.numeric(floor(cd / bits) %% 2 == 1), ids)
          v <- loss(x)
          assign(key, v, envir = cache)
        }
        v
      }, numeric(1))
    }
  }
  for (r in seq_len(nrow(joint$cells))) {
    pr <- joint$prob[r]
    if (pr <= 0) next
    present <- which(joint$cells[r, ] == 1)
    k <- length(present)
    if (k == 0L) next
    if (k > max_present) {
      lv <- loss_of(sum(bits[present]))
      skipped <- skipped + pr
      skipped_loss <- skipped_loss + pr * lv
      total <- total + pr * lv
      next
    }
    masks <- 0:(2^k - 1)
    # Membership of each present condition in each subset (rows = masks).
    member <- vapply(seq_len(k), function(j) bitwAnd(masks, 2^(j - 1)) > 0, logical(2^k))
    member <- matrix(member, nrow = 2^k)
    vals <- loss_of(as.vector(member %*% bits[present]))
    size <- rowSums(member)
    key <- as.character(k)
    if (is.null(wcache[[key]])) {
      wcache[[key]] <- factorial(0:(k - 1)) * factorial(k - 1 - 0:(k - 1)) / factorial(k)
    }
    w <- wcache[[key]]
    for (j in seq_len(k)) {
      bit <- 2^(j - 1)
      without <- masks[!member[, j]]
      contrib <- vals[without + bit + 1] - vals[without + 1]
      phi[present[j]] <- phi[present[j]] + pr * sum(w[size[without + 1] + 1] * contrib)
    }
    total <- total + pr * vals[2^k]
  }
  tot_phi <- sum(phi)
  out <- data.frame(condition = ids, shapley = unname(phi),
                    share = if (abs(tot_phi) > 0) unname(phi) / tot_phi else NA_real_,
                    stringsAsFactors = FALSE)
  attr(out, "total") <- total
  attr(out, "allocated") <- tot_phi
  attr(out, "skipped_mass") <- skipped
  attr(out, "skipped_loss") <- skipped_loss
  if (skipped > 0) {
    msg <- sprintf("Shapley allocation skipped combinations with more than %g conditions (probability %.3g); %.3g of the total %.3g is not allocated.",
                   max_present, skipped, skipped_loss, total)
    dc_warn("incomplete_allocation", msg, total = total, skipped_mass = skipped, skipped_loss = skipped_loss)
  }
  out
}
