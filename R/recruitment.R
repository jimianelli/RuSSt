#' Native Beverton-Holt and annual-deviation gradient
#' @param log_parameters Log R0 and log q, as in [annual_model()].
#' @param data Beverton-Holt annual model data. Optional supplied deviations and
#'   bias adjustment follow [annual_model()]. All other quantities are fixed.
#' @param likelihood Observation likelihood convention.
#' @return A named vector: derivatives with respect to log R0 and log q,
#'   followed by each independent spawning-year log deviation when enabled.
#' @details A native reverse sensitivity calculation through annual survival,
#'   spawning, the R0-dependent unfished reference and Beverton-Holt recruitment.
#'   Includes the independent-deviation penalty. Does not differentiate sigma_R,
#'   steepness, biology, bias weights or F. No automatic differentiation,
#'   uncertainty estimates or executable SS3 gradient parity is claimed.
#'   [annual_gradient()] retains its original constant-recruitment scope.
#' @export
recruitment_gradient <- function(
  log_parameters,
  data,
  likelihood = c("lognormal", "ss3")
) {
  likelihood <- match.arg(likelihood)
  annual_model(log_parameters, data, likelihood = likelihood)
  if (!identical(data$recruitment_model, "beverton_holt")) {
    stop("recruitment_gradient() requires Beverton-Holt recruitment.")
  }
  y <- length(data$F)
  enabled <- !is.null(data$recruitment_deviations)
  deviations <- if (enabled) data$recruitment_deviations else rep(0, y)
  bias <- if (is.null(data$recruitment_bias)) {
    rep(0, y)
  } else {
    data$recruitment_bias
  }
  sigma <- if (enabled) data$sigma_R else 1
  default <- function(x, value) if (is.null(x)) value else x
  out <- .C(
    C_russt_sr_gradient,
    as.integer(y),
    as.integer(length(data$weight)),
    as.double(data$M),
    exp(log_parameters[1]),
    exp(log_parameters[2]),
    as.double(data$timing),
    as.double(default(data$index_epsilon, 0)),
    as.double(c(
      1,
      default(data$steepness, .75),
      default(data$spawning_epsilon, 0),
      as.integer(enabled),
      sigma
    )),
    as.double(c(deviations, bias)),
    as.double(data$F),
    as.double(data$weight),
    as.double(data$maturity),
    as.double(data$selectivity),
    as.double(default(data$index_timing, data$timing)),
    as.double(default(data$index_selectivity, data$selectivity)),
    as.double(data$catch_obs),
    as.double(data$index_obs),
    as.double(data$log_sd),
    as.integer(likelihood == "ss3"),
    gradient = double(2L + if (enabled) y else 0L),
    status = integer(1L)
  )
  if (out$status != 0L) {
    stop("Rust recruitment gradient rejected inputs or numerical result.")
  }
  names <- c(
    "log_recruitment",
    "log_q",
    if (enabled) paste0("deviation_", seq_len(y))
  )
  stats::setNames(out$gradient, names)
}

#' Fit R0, catchability and zero-sum annual recruitment deviations
#' @param data Beverton-Holt data with supplied `recruitment_deviations`, fixed
#'   positive `sigma_R`, and optional bias weights. At least two years required.
#' @param start Positive R0 and q starting values.
#' @param likelihood Observation likelihood convention.
#' @param control Control list passed to [stats::optim()]. The default objective
#'   scaling is the number of years; reported values remain unscaled.
#' @param gradient Native `analytic` reverse gradient (default), or
#'   `finite_difference` for an independent optimizer diagnostic.
#' @return An optim result, fitted `deviations`, natural-scale `estimates`,
#'   final `prediction`, and the orthonormal zero-sum `basis`. The optimizer
#'   `par` comprises log R0, log q and Y-1 basis coefficients.
#' @details Fits fixed effects with their quadratic recruitment penalty using
#'   native reverse gradients and BFGS. This is penalized joint optimization,
#'   not random-effect integration or an uncertainty calculation. Initial
#'   supplied deviations are centered; each candidate is represented in an
#'   orthonormal Helmert basis, imposing sum zero. Deviations have no box bounds.
#'   Fixed sigma_R and bias weights are essential to this bounded implementation.
#'   [fit_annual()] continues to fit only R0 and q with supplied deviations fixed.
#' @export
fit_recruitment <- function(
  data,
  start = c(500, .8),
  likelihood = c("lognormal", "ss3"),
  control = list(maxit = 1000, reltol = 1e-12),
  gradient = c("analytic", "finite_difference")
) {
  likelihood <- match.arg(likelihood)
  use_gradient <- match.arg(gradient) == "analytic"
  if (
    !is.numeric(start) ||
      length(start) != 2L ||
      any(!is.finite(start)) ||
      any(start <= 0)
  ) {
    stop("Invalid starting values.")
  }
  annual_model(log(start), data, likelihood = likelihood)
  y <- length(data$F)
  if (
    is.null(data$recruitment_deviations) ||
      y < 2L ||
      !identical(data$recruitment_model, "beverton_holt")
  ) {
    stop(
      "fit_recruitment() requires Beverton-Holt with deviations and at least two years."
    )
  }
  basis <- stats::contr.helmert(y)
  basis <- sweep(basis, 2, sqrt(colSums(basis^2)), "/")
  initial <- c(
    log(start),
    as.vector(crossprod(basis, data$recruitment_deviations))
  )
  current <- function(p) {
    d <- data
    d$recruitment_deviations <- as.vector(basis %*% p[-(1:2)])
    d
  }
  objective <- function(p) {
    tryCatch(
      annual_model(p[1:2], current(p), likelihood = likelihood)$objective,
      error = function(e) {
        if (
          conditionMessage(e) %in%
            c(
              "Parameter transform overflow.",
              "Rust model rejected inputs or numerical result."
            )
        ) {
          return(Inf)
        }
        stop(e)
      }
    )
  }
  score <- function(p) {
    g <- recruitment_gradient(p[1:2], current(p), likelihood = likelihood)
    c(g[1:2], as.vector(crossprod(basis, g[-(1:2)])))
  }
  control <- utils::modifyList(list(fnscale = y), control)
  fit <- stats::optim(
    initial,
    objective,
    if (use_gradient) score else NULL,
    method = "BFGS",
    control = control
  )
  fit$deviations <- current(fit$par)$recruitment_deviations
  fit$estimates <- stats::setNames(exp(fit$par[1:2]), c("recruitment", "q"))
  fit$prediction <- annual_model(
    fit$par[1:2],
    current(fit$par),
    likelihood = likelihood
  )
  fit$basis <- basis
  fit
}
