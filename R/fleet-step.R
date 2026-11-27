#' Advance an explicit population state with multiple fishing fleets
#' @param numbers Nonnegative group-by-age matrix; groups can be sexes, ages
#'   start at zero and the final age is a plus group. No movement occurs.
#' @param natural_mortality Nonnegative matrix with the same dimensions.
#' @param fishing_rates Nonnegative group-by-age-by-fleet array. For `baranov`,
#'   these are annual instantaneous dead fishing mortalities; for `pope`, they
#'   are midyear dead harvest fractions. Encounter and dead rates differ when
#'   there are live releases; supply dead rates explicitly.
#' @param recruitment Nonnegative numbers entering age zero next January,
#'   one per group. These are supplied, not calculated by this function.
#' @param method `baranov` continuous fishing or `pope` midyear pulse fishing.
#' @return Native Rust results: `total_mortality`, same-age `survivors`,
#'   `next_numbers` after ageing/recruitment, and fleet-specific `catch_numbers`.
#' @details This is a one-year transition from an arbitrary supplied state with
#'   age/group-specific natural mortality and multiple fleet dead rates.
#'   Pope catch is N*exp(-M/2)*H and survival N*exp(-M)*(1-sum(H)).
#'   Pope effective total mortality is M-log(1-sum(H)); total harvest must be
#'   strictly below one. No catch-conditioned rate solving, SS3 harvest caps,
#'   crash penalties, retention calculation, spawning, growth, recruitment
#'   prediction, likelihood or gradients are supplied. Baranov shares total Z
#'   across fleets. Existing [annual_model()] defaults are unchanged.
#' @export
fleet_step <- function(
  numbers,
  natural_mortality,
  fishing_rates,
  recruitment,
  method = c("baranov", "pope")
) {
  method <- match.arg(method)
  valid <- function(x) is.numeric(x) && all(is.finite(x)) && all(x >= 0)
  shape <- dim(numbers)
  rates_shape <- dim(fishing_rates)
  if (
    !valid(numbers) ||
      length(shape) != 2L ||
      shape[1] < 1L ||
      shape[2] < 2L ||
      !valid(natural_mortality) ||
      !identical(dim(natural_mortality), shape) ||
      !valid(fishing_rates) ||
      length(rates_shape) != 3L ||
      !identical(rates_shape[1:2], shape) ||
      rates_shape[3] < 1L ||
      length(fishing_rates) > .Machine$integer.max ||
      !valid(recruitment) ||
      !is.null(dim(recruitment)) ||
      length(recruitment) != shape[1]
  ) {
    stop(
      "Supply finite nonnegative group-by-age states, matching fleet rates and one recruitment per group."
    )
  }
  if (method == "pope" && any(apply(fishing_rates, c(1, 2), sum) >= 1)) {
    stop(
      "Pope dead harvest fractions must sum to less than one in every group and age."
    )
  }
  out <- .C(
    C_russt_fleet_step,
    as.integer(shape[1]),
    as.integer(shape[2]),
    as.integer(rates_shape[3]),
    as.integer(method == "pope"),
    as.double(numbers),
    as.double(natural_mortality),
    as.double(fishing_rates),
    as.double(recruitment),
    z = double(length(numbers)),
    survivors = double(length(numbers)),
    next_numbers = double(length(numbers)),
    catch = double(length(fishing_rates)),
    status = integer(1)
  )
  if (out$status != 0L) {
    stop("Rust fleet step rejected inputs or numerical result.")
  }
  list(
    total_mortality = matrix(out$z, nrow = shape[1]),
    survivors = matrix(out$survivors, nrow = shape[1]),
    next_numbers = matrix(out$next_numbers, nrow = shape[1]),
    catch_numbers = array(out$catch, dim = rates_shape)
  )
}
