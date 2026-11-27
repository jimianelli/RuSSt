#' Run the native Rust annual model
#'
#' @param log_parameters Log recruitment (unfished R0 for Beverton-Holt) and
#'   log index catchability, in that order.
#' @param likelihood Ordinary `lognormal` (default) or limited `ss3` conventions:
#'   softened positive retained catch and lognormal index with log-SD term.
#'   Catch multipliers and likelihood lambdas are fixed at one.
#' @param data List from [synthetic_example()]; see Details for fields.
#' @return A list of numbers at age (including the next year), catch numbers at
#'   age, catch biomass, index, spawning biomass, likelihood components and total.
#'   Also returns `end_numbers` (survivors before ageing and recruitment),
#'   `fishing_mortality` and `total_mortality`, as year-by-age matrices, and
#'   per-year `catch_nll` and `index_nll` vectors. `recruitment` is actual
#'   January age-0 entry, including next year; `recruitment_produced` is generated
#'   by each year's spawning for the next January. `unfished_spawning` is the
#'   timed unfished reference calculated from R0 and fixed biology.
#' @details Ages are 0 through A-1, with the last age a plus group. Initial
#'   numbers are unfished equilibrium. Required data fields are scalar `M`,
#'   `timing` (survey and spawning fraction of year), vectors `F`, `weight`,
#'   `maturity`, `selectivity`, `catch_obs`, `index_obs`, and length-two `log_sd`.
#'   Optional `index_epsilon` (default zero) adds biomass before multiplying by q;
#'   use 1e-6 for SS3's lognormal index convention. `recruitment_model` defaults
#'   to `constant`; optional `beverton_holt` uses fixed `steepness` (default .75,
#'   >.2 and <=1), one-year January settlement lag and interior spawning time.
#'   `spawning_epsilon` defaults to zero; the SS3 fixture explicitly uses .1.
#'   Optional `recruitment_deviations` supplies one log deviation per spawning
#'   year, with required positive `sigma_R`. `recruitment_bias` is a same-length
#'   vector in [0,1] (default zero). These require Beverton-Holt and multiply
#'   expected production by exp(deviation - bias * sigma_R^2 / 2), entering the
#'   next January. No centering, AR1, early/forecast deviations or random effects
#'   are applied. The recruitment penalty is sum(deviation^2 / (2*sigma_R^2))
#'   + sum(bias)*log(sigma_R), with lambda one, regardless of observation mode.
#'   `recruitment_expected` is pre-adjustment production; `recruitment_produced`
#'   includes bias and deviations. `recruitment_nll` is the penalty (zero when
#'   disabled). A recruitment component is added only when deviations are enabled.
#'   Only unfished initial equilibrium and fixed biology are supported.
#'   Optional `index_timing` and `index_selectivity` separate the survey from
#'   spawning time and fishing selectivity; defaults are `timing` and
#'   `selectivity`. Fishing mortality always uses fishing selectivity.
#'   The index measures selected biomass. The objective
#'   defaults to lognormal negative log likelihood with fixed SD and constants
#'   omitted. Explicit `likelihood="ss3"` changes only likelihood conventions.
#'   Data must be complete; positive catch observations require positive catches.
#' @export
annual_model <- function(
  log_parameters,
  data,
  likelihood = c("lognormal", "ss3")
) {
  likelihood <- match.arg(likelihood)
  numeric_vector <- function(x, n, lower, upper = Inf, strict = FALSE) {
    is.numeric(x) &&
      is.null(dim(x)) &&
      length(x) == n &&
      all(is.finite(x)) &&
      all(if (strict) x > lower else x >= lower) &&
      all(x <= upper)
  }
  if (!is.list(data) || !numeric_vector(log_parameters, 2L, -Inf)) {
    stop("Supply two finite log parameters and a data list.")
  }
  recruitment_model <- if (is.null(data$recruitment_model)) {
    "constant"
  } else {
    data$recruitment_model
  }
  if (
    !is.character(recruitment_model) ||
      length(recruitment_model) != 1L ||
      !recruitment_model %in% c("constant", "beverton_holt")
  ) {
    stop("Unknown recruitment model.")
  }
  bh <- recruitment_model == "beverton_holt"
  steepness <- if (!bh || is.null(data$steepness)) .75 else data$steepness
  spawning_epsilon <- if (!bh || is.null(data$spawning_epsilon)) {
    0
  } else {
    data$spawning_epsilon
  }
  if (
    !numeric_vector(steepness, 1L, .2, 1, strict = TRUE) ||
      !numeric_vector(spawning_epsilon, 1L, 0)
  ) {
    stop("Invalid stock-recruit parameters.")
  }
  index_epsilon <- if (is.null(data$index_epsilon)) 0 else data$index_epsilon
  index_timing <- if (is.null(data$index_timing)) {
    data$timing
  } else {
    data$index_timing
  }
  index_selectivity <- if (is.null(data$index_selectivity)) {
    data$selectivity
  } else {
    data$index_selectivity
  }
  y <- length(data$F)
  a <- length(data$weight)
  if (
    a < 2L ||
      y < 1L ||
      (y + 1) * a > .Machine$integer.max ||
      !numeric_vector(data$M, 1L, 0, strict = TRUE) ||
      !numeric_vector(data$timing, 1L, 0, 1) ||
      !numeric_vector(index_timing, 1L, 0, 1) ||
      !numeric_vector(index_selectivity, a, 0, 1) ||
      !numeric_vector(index_epsilon, 1L, 0) ||
      !numeric_vector(data$F, y, 0) ||
      !numeric_vector(data$weight, a, 0, strict = TRUE) ||
      !numeric_vector(data$maturity, a, 0, 1) ||
      !numeric_vector(data$selectivity, a, 0, 1) ||
      !numeric_vector(data$catch_obs, y, 0, strict = TRUE) ||
      !numeric_vector(data$index_obs, y, 0, strict = TRUE) ||
      !numeric_vector(data$log_sd, 2L, 0, strict = TRUE)
  ) {
    stop("Invalid dimensions, bounds, or nonfinite model data.")
  }
  if (
    bh &&
      (!numeric_vector(data$timing, 1L, 0, 1, strict = TRUE) ||
        data$timing == 1 ||
        !any(data$maturity > 0))
  ) {
    stop("Beverton-Holt requires interior spawning time and positive maturity.")
  }
  recdev <- !is.null(data$recruitment_deviations)
  deviations <- if (recdev) data$recruitment_deviations else rep(0, y)
  bias <- if (is.null(data$recruitment_bias)) {
    rep(0, y)
  } else {
    data$recruitment_bias
  }
  sigma <- if (recdev) data$sigma_R else 1
  if (
    (recdev && !bh) ||
      (!recdev && !is.null(data$recruitment_bias)) ||
      !numeric_vector(deviations, y, -Inf) ||
      !numeric_vector(bias, y, 0, 1) ||
      !numeric_vector(sigma, 1L, 0, strict = TRUE)
  ) {
    stop(
      "Recruitment deviations require Beverton-Holt, one finite deviation and bias in [0,1] per spawning year, and positive sigma_R."
    )
  }
  p <- exp(log_parameters)
  if (any(!is.finite(p)) || any(p <= 0)) {
    stop("Parameter transform overflow.")
  }
  out <- .C(
    C_russt_run,
    as.integer(y),
    as.integer(a),
    as.double(data$M),
    p[1],
    p[2],
    as.double(data$timing),
    as.double(index_epsilon),
    as.double(c(
      as.integer(bh),
      steepness,
      spawning_epsilon,
      as.integer(recdev),
      sigma
    )),
    as.double(c(deviations, bias)),
    as.double(data$F),
    as.double(data$weight),
    as.double(data$maturity),
    as.double(data$selectivity),
    as.double(index_timing),
    as.double(index_selectivity),
    as.double(data$catch_obs),
    as.double(data$index_obs),
    as.double(data$log_sd),
    as.integer(likelihood == "ss3"),
    numbers = double((y + 1L) * a),
    catch_age = double(y * a),
    catch = double(y),
    index = double(y),
    spawning = double(y),
    nll = double(2L),
    end_numbers = double(y * a),
    fishing_mortality = double(y * a),
    total_mortality = double(y * a),
    catch_nll = double(y),
    index_nll = double(y),
    recruitment = double(y + 1L),
    recruitment_produced = double(y),
    unfished_spawning = double(1),
    recruitment_expected = double(y),
    recruitment_nll = double(1),
    status = integer(1L)
  )
  if (out$status != 0L) {
    stop("Rust model rejected inputs or numerical result.")
  }
  components <- stats::setNames(out$nll, c("catch", "index"))
  if (recdev) {
    components <- c(components, recruitment = out$recruitment_nll)
  }
  list(
    numbers = matrix(out$numbers, ncol = a, byrow = TRUE),
    catch_age = matrix(out$catch_age, ncol = a, byrow = TRUE),
    end_numbers = matrix(out$end_numbers, ncol = a, byrow = TRUE),
    fishing_mortality = matrix(out$fishing_mortality, ncol = a, byrow = TRUE),
    total_mortality = matrix(out$total_mortality, ncol = a, byrow = TRUE),
    catch = out$catch,
    index = out$index,
    spawning = out$spawning,
    recruitment = out$recruitment,
    recruitment_produced = out$recruitment_produced,
    recruitment_expected = out$recruitment_expected,
    recruitment_nll = out$recruitment_nll,
    unfished_spawning = out$unfished_spawning,
    catch_nll = out$catch_nll,
    index_nll = out$index_nll,
    components = components,
    objective = sum(components)
  )
}

#' Deterministic synthetic annual-model example
#' @return A list with model `data` and natural-scale `truth`.
#' @examples
#' x <- synthetic_example()
#' fit_annual(x$data)$estimates
#' @export
synthetic_example <- function() {
  data <- list(
    M = 0.2,
    timing = 0.5,
    F = c(0.08, 0.12, 0.18, 0.25, 0.32, 0.28, 0.21, 0.15, 0.1, 0.16),
    weight = c(0.2, 0.6, 1.2, 2, 3, 4),
    maturity = c(0, 0, 0.2, 0.7, 1, 1),
    selectivity = c(0.05, 0.2, 0.55, 0.85, 1, 1),
    catch_obs = rep(1, 10),
    index_obs = rep(1, 10),
    log_sd = c(0.1, 0.2)
  )
  truth <- c(recruitment = 1000, q = 0.4)
  prediction <- annual_model(log(truth), data)
  data$catch_obs <- prediction$catch
  data$index_obs <- prediction$index
  list(data = data, truth = truth)
}

#' Fit recruitment and catchability through the Rust objective
#' @param data Annual model data.
#' @param likelihood Annual likelihood convention; default ordinary lognormal.
#' @param start Positive recruitment and catchability starting values.
#' @return An `optim` result plus natural-scale `estimates` and model `prediction`.
#' @details Uses bounded log parameters and finite-difference L-BFGS-B. This
#'   small optimizer demonstration does not provide uncertainty estimates.
#' @export
fit_annual <- function(
  data,
  start = c(500, 0.8),
  likelihood = c("lognormal", "ss3")
) {
  likelihood <- match.arg(likelihood)
  if (
    !is.numeric(start) ||
      length(start) != 2L ||
      any(!is.finite(start)) ||
      any(start <= 0)
  ) {
    stop("Invalid starting values.")
  }
  annual_model(log(start), data, likelihood = likelihood)
  fit <- stats::optim(
    log(start),
    function(p) annual_model(p, data, likelihood = likelihood)$objective,
    method = "L-BFGS-B",
    lower = c(-20, -20),
    upper = c(30, 10),
    control = list(factr = 1e5, pgtol = 1e-9)
  )
  fit$estimates <- stats::setNames(exp(fit$par), c("recruitment", "q"))
  fit$prediction <- annual_model(fit$par, data, likelihood = likelihood)
  fit
}
