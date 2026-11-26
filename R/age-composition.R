#' Transform and score a bounded single-sex age composition in Rust
#' @param observed Positive observed bin counts or proportions.
#' @param true_numbers Nonnegative selected numbers at true age, e.g. native
#'   annual-model catch numbers at age. Must have a positive total.
#' @param age_error Matrix P(reported age | true age), with rows representing
#'   integer reported ages 0 through nrow-1, and columns matching true_numbers.
#'   Each column must sum to one. Matrix construction is an explicit input step.
#' @param bin_starts Strictly increasing integer data-bin lower bounds. Ages
#'   below the second boundary accumulate in the first bin; the last bin is plus.
#' @param input_n Positive input sample size.
#' @param add_to_comp Nonnegative constant added to normalized observed and
#'   predicted bins before renormalization; default zero.
#' @param n_multiplier Positive sample-size adjustment factor; default one.
#' @param min_n Nonnegative sample-size floor applied after multiplication.
#' @param lambda Positive likelihood weight; applied after the unweighted NLL.
#' @return Processed observed/predicted proportions, unweighted per-bin terms,
#'   effective_n, nll, weighted_nll and the binned_error matrix, all computed
#'   by Rust.
#' @details Supports one sex, fixed matrix and explicit bin boundaries. Does not
#'   support zero observed bins, automatic tail compression, sex combination,
#'   length conditioning, super-periods or alternative composition errors.
#'   The existing transformed-vector [multinomial_nll()] kernel is unchanged.
#' @export
age_composition <- function(
  observed,
  true_numbers,
  age_error,
  bin_starts,
  input_n,
  add_to_comp = 0,
  n_multiplier = 1,
  min_n = 1,
  lambda = 1
) {
  vector <- function(x) {
    is.numeric(x) && is.null(dim(x)) && length(x) > 0 && all(is.finite(x))
  }
  scalar <- function(x, positive = FALSE) {
    vector(x) && length(x) == 1 && if (positive) x > 0 else x >= 0
  }
  if (
    !vector(observed) ||
      length(observed) < 2 ||
      any(observed <= 0) ||
      !vector(true_numbers) ||
      any(true_numbers < 0) ||
      sum(true_numbers) <= 0 ||
      !is.matrix(age_error) ||
      !is.numeric(age_error) ||
      any(!is.finite(age_error)) ||
      ncol(age_error) != length(true_numbers) ||
      nrow(age_error) < 2 ||
      any(age_error < 0) ||
      any(abs(colSums(age_error) - 1) > 1e-8) ||
      !vector(bin_starts) ||
      length(bin_starts) != length(observed) ||
      any(bin_starts != floor(bin_starts)) ||
      any(diff(bin_starts) <= 0) ||
      any(bin_starts < 0 | bin_starts >= nrow(age_error)) ||
      length(age_error) > .Machine$integer.max ||
      !scalar(input_n, TRUE) ||
      !scalar(add_to_comp) ||
      !scalar(n_multiplier, TRUE) ||
      !scalar(min_n) ||
      !scalar(lambda, TRUE)
  ) {
    stop("Invalid bounded age-composition inputs or matrix orientation.")
  }
  b <- length(observed)
  out <- .C(
    C_russt_age_comp,
    as.integer(length(true_numbers)),
    as.integer(nrow(age_error)),
    as.integer(b),
    as.double(true_numbers),
    as.double(age_error),
    as.integer(bin_starts),
    as.double(observed),
    as.double(c(add_to_comp, input_n, n_multiplier, min_n, lambda)),
    key = double(b * length(true_numbers)),
    observed = double(b),
    predicted = double(b),
    terms = double(b),
    totals = double(3),
    status = integer(1)
  )
  if (out$status != 0L) {
    stop("Rust age composition rejected inputs or numerical result.")
  }
  list(
    observed = out$observed,
    predicted = out$predicted,
    terms = out$terms,
    effective_n = out$totals[1],
    nll = out$totals[2],
    weighted_nll = out$totals[3],
    binned_error = matrix(out$key, nrow = b)
  )
}
