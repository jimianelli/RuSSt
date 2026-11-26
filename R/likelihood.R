#' Native observation likelihood terms
#' @param observed,predicted Positive finite observed and predicted values.
#' @param log_sd Positive log SD, scalar or one per observation.
#' @param convention Ordinary lognormal, SS3 softened positive retained catch,
#'   or SS3 lognormal index including log SD (`sd_offset=1`).
#' @return A vector of negative log likelihood terms, computed in Rust.
#' @details SS3 catch assumes positive retained catch, multiplier and lambda one.
#'   SS3 index assumes error type zero, no bias/extra error/float or weights.
#'   Neither convention is a general SS3 likelihood implementation.
#' @examples
#' observation_nll(100, 80, 0.2, "ss3_catch") # analytic hand check
#' @export
observation_nll <- function(
  observed,
  predicted,
  log_sd,
  convention = c("lognormal", "ss3_catch", "ss3_index")
) {
  mode <- match(
    match.arg(convention),
    c("lognormal", "ss3_catch", "ss3_index")
  ) -
    1L
  n <- length(observed)
  valid <- function(x) {
    is.numeric(x) && is.null(dim(x)) && all(is.finite(x)) && all(x > 0)
  }
  if (
    n < 1L ||
      !valid(observed) ||
      !valid(predicted) ||
      length(predicted) != n ||
      !valid(log_sd) ||
      !length(log_sd) %in% c(1L, n)
  ) {
    stop("Invalid positive observations, predictions or log SD.")
  }
  out <- .C(
    C_russt_nll,
    as.integer(n),
    as.double(observed),
    as.double(predicted),
    rep_len(as.double(log_sd), n),
    as.integer(mode),
    value = double(n),
    status = integer(1)
  )
  if (out$status != 0L) {
    stop("Rust likelihood rejected inputs or numerical result.")
  }
  out$value
}

#' Offset multinomial likelihood for preprocessed positive bins
#' @param observed,predicted Strictly positive bin proportions summing to one.
#' @param effective_n Positive effective sample size after external adjustments.
#' @return Scalar native Rust negative log likelihood relative to saturated data.
#' @details Includes the observed-data offset: N times sum(o log(o/p)).
#'   This kernel does not perform age error, binning, tail compression, stabilization,
#'   sample-size adjustment, sex combination, super-periods or likelihood weighting.
#'   Supply already transformed proportions and effective N; SS3 pipeline parity
#'   requires a matching executable fixture for those specific transformations.
#' @examples
#' multinomial_nll(c(0.6, 0.4), c(0.5, 0.5), 100) # analytic hand check
#' @export
multinomial_nll <- function(observed, predicted, effective_n) {
  valid <- function(x) {
    is.numeric(x) &&
      is.null(dim(x)) &&
      length(x) > 0L &&
      all(is.finite(x)) &&
      all(x > 0)
  }
  if (
    length(observed) < 2L ||
      !valid(observed) ||
      !valid(predicted) ||
      length(predicted) != length(observed) ||
      !valid(effective_n) ||
      length(effective_n) != 1L ||
      abs(sum(observed) - 1) > 1e-8 ||
      abs(sum(predicted) - 1) > 1e-8
  ) {
    stop("Supply normalized positive bins and positive effective N.")
  }
  out <- .C(
    C_russt_nll,
    as.integer(length(observed)),
    as.double(observed),
    as.double(predicted),
    as.double(effective_n),
    3L,
    value = double(1),
    status = integer(1)
  )
  if (out$status != 0L) {
    stop("Rust likelihood rejected inputs or numerical result.")
  }
  out$value
}
