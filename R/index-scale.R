#' Conditional index objective with group-specific catchability
#' @param log_q One finite log catchability per group.
#' @param base_prediction Positive fixed selected abundance or biomass, including
#'   any upstream epsilon. Prediction is base_prediction * exp(log_q[group]).
#' @param observed Positive index observations.
#' @param log_sd Positive log standard deviations, scalar or one per observation.
#' @param group Integer group IDs from 1 through length(log_q), one per row.
#'   Every fitted group must have positive total observation weight.
#' @param weight Nonnegative observation weights, scalar or one per row.
#' @param likelihood Ordinary lognormal loss or SS3 lognormal-index convention
#'   including log SD. No bias correction or other index error model is implied.
#' @return Native predictions, per-observation loss, total objective and gradient.
#' @details This is conditional estimation with fixed predictions before q;
#'   it does not rerun population dynamics or estimate their parameters. It does
#'   not include priors, time-varying q, correlation, zero/missing observations,
#'   age likelihoods or random effects. R prepares inputs; Rust computes
#'   predictions, losses and derivatives.
#' @export
index_scale <- function(
  log_q,
  base_prediction,
  observed,
  log_sd,
  group = rep(1L, length(observed)),
  weight = 1,
  likelihood = c("lognormal", "ss3")
) {
  likelihood <- match.arg(likelihood)
  n <- length(observed)
  k <- length(log_q)
  valid <- function(x, size, positive = FALSE) {
    is.numeric(x) &&
      is.null(dim(x)) &&
      length(x) == size &&
      all(is.finite(x)) &&
      (!positive || all(x > 0))
  }
  expand <- function(x) if (length(x) == 1L) rep(x, n) else x
  log_sd <- expand(log_sd)
  weight <- expand(weight)
  if (
    n < 1L ||
      k < 1L ||
      n > .Machine$integer.max ||
      !valid(log_q, k) ||
      !valid(base_prediction, n, TRUE) ||
      !valid(observed, n, TRUE) ||
      !valid(log_sd, n, TRUE) ||
      !valid(weight, n) ||
      any(weight < 0) ||
      !valid(group, n) ||
      any(group != floor(group)) ||
      any(group < 1 | group > k) ||
      !identical(sort(unique(as.integer(group))), seq_len(k))
  ) {
    stop(
      "Supply finite log q, positive complete index data, valid group IDs and nonnegative weights."
    )
  }
  if (any(tapply(weight, group, sum) <= 0)) {
    stop("Every catchability group needs positive total weight.")
  }
  out <- .C(
    C_russt_index_scale,
    as.integer(n),
    as.integer(k),
    as.double(log_q),
    as.integer(group - 1L),
    as.double(base_prediction),
    as.double(observed),
    as.double(log_sd),
    as.double(weight),
    as.integer(if (likelihood == "ss3") 2L else 0L),
    prediction = double(n),
    terms = double(n),
    gradient = double(k),
    status = integer(1)
  )
  if (out$status != 0L) {
    stop("Rust index objective rejected inputs or numerical result.")
  }
  list(
    prediction = out$prediction,
    terms = out$terms,
    objective = sum(out$terms),
    gradient = out$gradient
  )
}

#' Fit conditional group-specific index catchability using native gradients
#' @inheritParams index_scale
#' @param start_log_q Initial log catchabilities, with the same group ordering
#'   and scale as the reference model. These are saved in the result.
#' @param lower,upper Bounds on log q, scalar or one per group.
#' @return A native optimizer result with starts, initial/final predictions and
#'   losses, and fitted natural-scale q. This is conditional index estimation,
#'   not a complete stock-assessment fit. The optimizer runs entirely in Rust.
#' @export
fit_index_scale <- function(
  start_log_q,
  base_prediction,
  observed,
  log_sd,
  group = rep(1L, length(observed)),
  weight = 1,
  likelihood = c("lognormal", "ss3"),
  lower = -20,
  upper = 10
) {
  likelihood <- match.arg(likelihood)
  fn <- function(p) {
    index_scale(p, base_prediction, observed, log_sd, group, weight, likelihood)
  }
  initial <- fn(start_log_q)
  k <- length(start_log_q)
  expand <- function(x) if (length(x) == 1L) rep(x, k) else x
  lower <- expand(lower)
  upper <- expand(upper)
  if (
    !is.numeric(lower) ||
      !is.numeric(upper) ||
      length(lower) != k ||
      length(upper) != k ||
      any(!is.finite(c(lower, upper))) ||
      any(lower >= upper) ||
      any(start_log_q < lower | start_log_q > upper)
  ) {
    stop("Log-q starts must lie inside finite matching bounds.")
  }
  design <- matrix(0, length(observed), k)
  design[cbind(seq_along(observed), group)] <- 1
  fit <- fit_log_indices(
    start_log_q,
    design,
    base_prediction,
    observed,
    log_sd,
    lower = lower,
    upper = upper,
    weight = weight,
    likelihood = likelihood
  )
  fit$start_log_q <- start_log_q
  fit$initial <- initial
  fit$prediction <- fn(fit$par)
  fit$q <- exp(fit$par)
  fit
}
