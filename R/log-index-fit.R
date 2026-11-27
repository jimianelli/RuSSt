#' Fit a bounded log-linear index model entirely in Rust
#' @param start Initial parameter vector.
#' @param design Finite observation-by-parameter matrix. Expected indices are
#'   the base prediction times the exponential of the design's linear predictor.
#' @param base_prediction Positive fixed predictions before the log-linear effect.
#' @param observed Positive index observations.
#' @param log_sd Positive log SD, scalar or one per observation.
#' @param lower,upper Finite parameter bounds, scalar or one per parameter.
#' @param prior_mean Normal-prior means, scalar or one per parameter.
#' @param prior_precision Nonnegative inverse prior variances; zero disables a
#'   prior. Normal penalties omit constants as in SS3 prior type 6.
#' @param weight Nonnegative observation weights, scalar or one per observation.
#' @param likelihood Lognormal loss or SS3 index loss including log SD.
#' @param tolerance Maximum projected-gradient magnitude for convergence.
#' @param max_iterations Positive integer iteration limit.
#' @return Parameters, objective, initial objective/start, gradient, Hessian,
#'   predictions, data/prior terms, projected gradient, iterations, convergence
#'   code (zero for convergence) and native solver description. Hessian is the
#'   objective curvature, not an uncertainty estimate.
#' @details Rust constructs the quadratic objective and solves its box-constrained
#'   optimum using an active-set Newton method with Cholesky solves. R performs
#'   input preparation only; no R optimizer or linear solver is called. A
#'   positive-definite full Hessian is required; unidentified/ill-conditioned
#'   designs are rejected. Finite iteration exhaustion returns nonzero
#'   convergence and the achieved projected gradient. This is conditional
#'   index fitting, not population-parameter estimation or random effects.
#' @export
fit_log_indices <- function(
  start,
  design,
  base_prediction,
  observed,
  log_sd,
  lower = -20,
  upper = 10,
  prior_mean = 0,
  prior_precision = 0,
  weight = 1,
  likelihood = c("lognormal", "ss3"),
  tolerance = 1e-7,
  max_iterations = 1000L
) {
  likelihood <- match.arg(likelihood)
  n <- length(observed)
  k <- length(start)
  valid <- function(x, size) {
    is.numeric(x) && is.null(dim(x)) && length(x) == size && all(is.finite(x))
  }
  expand <- function(x, size) if (length(x) == 1L) rep(x, size) else x
  log_sd <- expand(log_sd, n)
  weight <- expand(weight, n)
  lower <- expand(lower, k)
  upper <- expand(upper, k)
  prior_mean <- expand(prior_mean, k)
  prior_precision <- expand(prior_precision, k)
  if (
    n < 1L ||
      k < 1L ||
      !valid(start, k) ||
      !is.matrix(design) ||
      !is.numeric(design) ||
      !identical(dim(design), c(n, k)) ||
      any(!is.finite(design)) ||
      length(design) > .Machine$integer.max ||
      as.double(k) * k > .Machine$integer.max ||
      !valid(base_prediction, n) ||
      !valid(observed, n) ||
      !valid(log_sd, n) ||
      !valid(weight, n) ||
      any(base_prediction <= 0) ||
      any(observed <= 0) ||
      any(log_sd <= 0) ||
      any(weight < 0) ||
      !valid(lower, k) ||
      !valid(upper, k) ||
      !valid(prior_mean, k) ||
      !valid(prior_precision, k) ||
      any(prior_precision < 0) ||
      any(lower >= upper) ||
      any(start < lower | start > upper) ||
      !valid(tolerance, 1L) ||
      tolerance <= 0 ||
      !valid(max_iterations, 1L) ||
      max_iterations < 1 ||
      max_iterations != floor(max_iterations) ||
      max_iterations > .Machine$integer.max
  ) {
    stop(
      "Supply a finite matching log-index design, positive data, valid priors, starts and bounds."
    )
  }
  out <- .C(
    C_russt_fit_indices,
    as.integer(n),
    as.integer(k),
    as.double(design),
    as.double(base_prediction),
    as.double(observed),
    as.double(log_sd),
    as.double(weight),
    as.double(start),
    as.double(lower),
    as.double(upper),
    as.double(prior_mean),
    as.double(prior_precision),
    as.integer(if (likelihood == "ss3") 2 else 0),
    as.double(tolerance),
    as.integer(max_iterations),
    par = double(k),
    prediction = double(n),
    terms = double(n),
    penalties = double(k),
    gradient = double(k),
    hessian = double(k * k),
    stats = double(5),
    status = integer(1)
  )
  if (out$status != 0L) {
    stop(
      "Rust log-index fit rejected inputs, identification or numerical result."
    )
  }
  list(
    par = out$par,
    value = out$stats[2],
    start = start,
    initial_value = out$stats[1],
    prediction = out$prediction,
    terms = out$terms,
    penalties = out$penalties,
    gradient = out$gradient,
    hessian = matrix(out$hessian, k, k),
    projected_gradient = out$stats[3],
    iterations = as.integer(out$stats[4]),
    convergence = as.integer(out$stats[5]),
    solver = "Rust bounded quadratic active-set Newton/Cholesky"
  )
}
