#' Analytic gradient for the fixed-biology annual objective
#' @param log_parameters Log recruitment and log q, as in [annual_model()].
#' @param data Annual model data; biology, F, selectivity, timing, epsilon and
#'   log SD are treated as fixed.
#' @param likelihood The existing ordinary lognormal or limited SS3 convention.
#' @return A named length-two gradient computed in Rust, in log-R/log-q order.
#' @details This differentiates only the catch/index annual objective with
#'   respect to its two existing fitted parameters. It is an explicit analytic
#'   derivative, not automatic differentiation or executable SS3 gradient parity.
#'   It requires constant recruitment and rejects Beverton-Holt. It does not
#'   include age likelihoods, biology derivatives or uncertainty.
#'   The existing optimizer continues to use its original finite differences.
#' @export
annual_gradient <- function(
  log_parameters,
  data,
  likelihood = c("lognormal", "ss3")
) {
  if (
    !is.null(data$recruitment_model) &&
      !identical(data$recruitment_model, "constant")
  ) {
    stop(
      "annual_gradient() supports constant recruitment only; Beverton-Holt derivatives are not implemented."
    )
  }
  likelihood <- match.arg(likelihood)
  prediction <- annual_model(log_parameters, data, likelihood = likelihood)
  epsilon <- if (is.null(data$index_epsilon)) 0 else data$index_epsilon
  out <- .C(
    C_russt_gradient,
    as.integer(length(data$F)),
    as.double(prediction$catch),
    as.double(prediction$index),
    as.double(data$catch_obs),
    as.double(data$index_obs),
    as.double(data$log_sd),
    as.double(exp(log_parameters[2]) * epsilon),
    as.integer(likelihood == "ss3"),
    gradient = double(2),
    status = integer(1)
  )
  if (out$status != 0L) {
    stop("Rust gradient rejected inputs or numerical result.")
  }
  stats::setNames(out$gradient, c("log_recruitment", "log_q"))
}
