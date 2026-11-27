#' Solve annual continuous fishing mortality with hybrid catch tuning
#' @param numbers,natural_mortality Nonnegative group-by-age matrices.
#' @param retained_biomass,dead_selectivity Matching group-by-age-by-fleet
#'   nonnegative coefficients: selected retained weight and dead selection.
#' @param observed_catch Nonnegative retained catches, one per fleet.
#' @param recruitment Nonnegative next-year recruitment, one per group.
#' @param spawning_weights Optional matching nonnegative group-by-age matrix
#'   for beginning-of-year spawning output; defaults to zero.
#' @param max_f Positive smooth fishing-mortality cap (SS3 uses 3 here).
#' @param iterations Number of hybrid tuning iterations, from 1 through 100.
#' @return Fleet F, total age-specific mortality, catch numbers, retained catch,
#'   survivors, next-year numbers including the plus group, and spawning output.
#' @details Native Rust implements the annual method-3 initialization and
#'   tuning equations, including the logistic joiners and denominator constants.
#'   Catches need not match exactly after finitely many iterations. All supplied
#'   fleets are tuned; fixed-F mixed fleets, catch multipliers, seasons,
#'   parameter-generated biology and recruitment estimation are not supported.
#' @export
hybrid_step <- function(numbers, natural_mortality, retained_biomass,
                        dead_selectivity, observed_catch, recruitment,
                        max_f = 3, iterations = 5L, spawning_weights = NULL) {
  valid <- function(x) is.numeric(x) && all(is.finite(x)) && all(x >= 0)
  shape <- dim(numbers)
  ds <- dim(retained_biomass)
  if (is.null(spawning_weights) && length(shape) == 2L) {
    spawning_weights <- matrix(0, shape[1], shape[2])
  }
  if (!valid(numbers) || length(shape) != 2L || shape[1] < 1L ||
      shape[2] < 2L || !valid(spawning_weights) ||
      !identical(dim(spawning_weights), shape) || !valid(natural_mortality) ||
      !identical(dim(natural_mortality), shape) ||
      !valid(retained_biomass) || length(ds) != 3L ||
      !identical(ds[1:2], shape) || ds[3] < 1L ||
      length(retained_biomass) > .Machine$integer.max ||
      !valid(dead_selectivity) || !identical(dim(dead_selectivity), ds) ||
      !valid(observed_catch) || !is.null(dim(observed_catch)) ||
      length(observed_catch) != ds[3] || !valid(recruitment) ||
      !is.null(dim(recruitment)) || length(recruitment) != shape[1] ||
      !valid(max_f) || length(max_f) != 1L || max_f <= 0 ||
      !valid(iterations) || length(iterations) != 1L ||
      iterations != as.integer(iterations) || iterations < 1 || iterations > 100) {
    stop('Supply matching nonnegative states, fleet coefficients, catches, recruitment and valid hybrid controls.')
  }
  o <- .C(C_russt_hybrid, as.integer(shape[1]), as.integer(shape[2]),
          as.integer(ds[3]), as.double(numbers), as.double(natural_mortality),
          as.double(retained_biomass), as.double(dead_selectivity),
          as.double(observed_catch), as.double(recruitment),
          as.double(spawning_weights), as.double(c(max_f, iterations)), rates = double(ds[3]),
          z = double(length(numbers)), survivors = double(length(numbers)),
          catches = double(length(retained_biomass)), retained = double(ds[3]),
          next_numbers = double(length(numbers)), spawning = double(1), status = integer(1))
  if (o$status != 0L) stop('Rust hybrid step rejected inputs or numerical result.')
  list(fishing_rates = o$rates, total_mortality = matrix(o$z, shape[1]),
       survivors = matrix(o$survivors, shape[1]),
       catch_numbers = array(o$catches, ds), retained_catch = o$retained,
       next_numbers = matrix(o$next_numbers, shape[1]), spawning_output = o$spawning)
}

#' Project abundance into observed composition bins
#' @param abundance Nonnegative abundance by state (age, sex or length).
#' @param kernel Nonnegative state-by-observed-bin matrix. It may combine
#'   selection, length conditioning, bin aggregation and measurement error.
#' @param observed Nonnegative observed bins, with positive total.
#' @param add_to Nonnegative constant added after the first normalization.
#' @param sample_size Adjusted nonnegative multinomial sample size.
#' @param min_sample_size Nonnegative sample-size floor.
#' @param lambda Positive likelihood multiplier.
#' @return Processed predictions, processed observations and offset multinomial
#'   negative log likelihood. Raw zero observed bins contribute zero.
#' @details Rust multiplies abundance by the supplied kernel, normalizes both
#'   vectors, adds the constant, renormalizes, and evaluates the offset loss.
#'   Tail compression, super-periods, non-multinomial errors and generation of
#'   growth/age-error/selection kernels are not performed by this entry point.
#' @export
composition_projection <- function(abundance, kernel, observed, add_to = 1e-6,
                                   sample_size = 1, min_sample_size = 1,
                                   lambda = 1) {
  valid <- function(x) is.numeric(x) && all(is.finite(x)) && all(x >= 0)
  cfg <- c(add_to, sample_size, min_sample_size, lambda)
  if (!valid(abundance) || !is.null(dim(abundance)) || length(abundance) < 1L ||
      !valid(kernel) || !is.matrix(kernel) || nrow(kernel) != length(abundance) ||
      ncol(kernel) < 2L || length(kernel) > .Machine$integer.max ||
      !valid(observed) || !is.null(dim(observed)) ||
      length(observed) != ncol(kernel) || sum(observed) <= 0 ||
      any(lengths(list(add_to, sample_size, min_sample_size, lambda)) != 1L) ||
      !valid(cfg) || lambda <= 0) {
    stop('Supply nonnegative abundance, a matching state-by-bin kernel, observations and scalar composition controls.')
  }
  o <- .C(C_russt_projection, as.integer(length(abundance)),
          as.integer(ncol(kernel)), as.double(abundance), as.double(kernel),
          as.double(observed), as.double(cfg), prediction = double(ncol(kernel)),
          observed = double(ncol(kernel)), loss = double(1), status = integer(1))
  if (o$status != 0L) stop('Rust composition projection rejected an empty or invalid prediction.')
  list(prediction = o$prediction, observed = o$observed, nll = o$loss)
}

#' Fit conditional catchability and additive survey log standard error
#' @param coefficient Positive pre-q index predictions, one per observation.
#' @param observed Positive observed indices.
#' @param log_sd Positive input log standard errors.
#' @param start Starting log q and nonnegative additional log standard error.
#' @param lower,upper Finite two-element parameter bounds.
#' @return Native parameter estimates, initial/final objective, predicted indices
#'   and effective log standard errors.
#' @details This is a conditional two-parameter fit with fixed coefficients.
#'   The SS3 convention here is SD = input SD + extra SD, not addition in
#'   quadrature. Rust profiles bounded log q analytically at each extra-SD
#'   value and refines local grid brackets using golden-section search, also
#'   evaluating both boundaries. This is a specialized numerical profile, not
#'   a general population optimizer or an automatic-gradient fit. No covariance
#'   or uncertainty calculation is supplied. All observations have lambda one.
#' @export
fit_index_variance <- function(coefficient, observed, log_sd,
                               start = c(0, 0.1), lower = c(-20, 0),
                               upper = c(20, 1)) {
  valid <- function(x) is.numeric(x) && is.null(dim(x)) && all(is.finite(x))
  if (!valid(coefficient) || any(coefficient <= 0) || length(coefficient) < 2L ||
      !valid(observed) || length(observed) != length(coefficient) || any(observed <= 0) ||
      !valid(log_sd) || length(log_sd) != length(coefficient) || any(log_sd <= 0) ||
      !valid(start) || !valid(lower) || !valid(upper) ||
      any(lengths(list(start, lower, upper)) != 2L) ||
      any(lower >= upper) || lower[2] < 0 || any(start < lower | start > upper)) {
    stop('Supply matching positive index vectors, two starting values and finite ordered bounds.')
  }
  o <- .C(C_russt_index_variance, as.integer(length(coefficient)),
          as.double(coefficient), as.double(observed), as.double(log_sd),
          as.double(c(lower[1], upper[1], lower[2], upper[2], start)),
          result = double(4), status = integer(1))
  if (o$status != 0L) stop('Rust conditional index-variance fit rejected inputs.')
  list(par = stats::setNames(o$result[1:2], c('log_q', 'extra_sd')),
       value = o$result[3], initial = o$result[4],
       prediction = coefficient * exp(o$result[1]), log_sd = log_sd + o$result[2])
}
