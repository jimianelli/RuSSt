#' Run the supported Pacific cod population without SS3-generated states
#' @inheritParams cod_biology
#' @param recruitment Six original-order SR parameters, including the additive
#'   1976 initial-regime block.
#' @param recruitment_deviations Sixty-four supplied deviations for 1963--2026.
#' @param observed_catch Fifty nonnegative annual fishery catches, 1977--2026.
#' @param initial_f Nonnegative initial-equilibrium continuous F.
#' @param bias_ramp Five ordered ramp controls: start/end of increasing ramp,
#'   start/end of decreasing ramp, and maximum bias adjustment.
#' @param bias_active Two logical flags for early and main recruitment bias
#'   adjustment. They follow the configured (not current) SS3 deviation phases.
#' @return January numbers, mortality, catches, spawning output, recruitment,
#'   virgin/fished equilibrium and early-adjusted initial numbers, reference
#'   diagnostics, bias adjustments, and internally generated biology.
#' @details This fixed-parameter configuration-specific model uses no report-
#'   generated population, recruitment, growth or selection kernels. Native
#'   Richards growth and hybrid fishing are coupled causally; an internal
#'   iteration settles that coupling from zero future states, with a checked
#'   51-pass limit. Each evaluation reuses its number-independent biology while
#'   recomputing plus-group biology; cached reverse values retain derivatives.
#'   January spawning precedes same-year age-zero settlement.
#'   BH uses the virgin reference and an explicit 0.1 spawning stabilizer.
#'   Initial fished equilibrium excludes steepness feedback and uses the 1976
#'   regime block, followed by early cohort deviations and bias adjustments.
#'   This does not evaluate the full objective, fit the original parameter set,
#'   supply an AD gradient, estimate uncertainty or generate forecasts.
#' @export
cod_population <- function(growth, selection, deviations, recruitment,
                           recruitment_deviations, observed_catch, initial_f,
                           bias_ramp = c(1967.1, 1983.5, 2024.4, 2025.6, .9449),
                           bias_active = c(TRUE, TRUE)) {
  # Reuse the strict supported-configuration checks, before entering native code.
  invisible(cod_biology(growth, selection, deviations, matrix(0, 50, 15)))
  finite <- function(x) is.numeric(x) && is.null(dim(x)) && all(is.finite(x))
  if (!finite(recruitment) || length(recruitment) != 6L ||
      !finite(recruitment_deviations) || length(recruitment_deviations) != 64L ||
      !finite(observed_catch) || length(observed_catch) != 50L || any(observed_catch < 0) ||
      !finite(initial_f) || length(initial_f) != 1L || initial_f < 0 ||
      !finite(bias_ramp) || length(bias_ramp) != 5L ||
      !is.logical(bias_active) || length(bias_active) != 2L || anyNA(bias_active)) {
    stop('Supply supported SR parameters, 64 deviations, 50 catches, initial F and bias controls.')
  }
  biology_length <- 50 * (4 + 2 * 15 + 2 * 15 + 2 * 15 * 121 +
                           2 * 121 + 2 * 15 + 2 * 15 + 15 + 15)
  nout <- as.integer(7 + 3 * 750 + 4 * 50 + 3 * 15 + 64 + biology_length)
  o <- .C(C_russt_cod_population, as.double(growth), as.double(selection),
          as.double(t(deviations)), as.double(recruitment),
          as.double(recruitment_deviations), as.double(observed_catch),
          as.double(c(initial_f, bias_ramp, bias_active)), nout,
          result = double(nout), status = integer(1))
  if (o$status != 0L) stop('Native cod population rejected parameters or failed the coupled replay.')
  at <- 0L
  take <- function(n) {
    v <- o$result[at + seq_len(n)]
    at <<- at + n
    v
  }
  result <- list(
    diagnostics = stats::setNames(take(7), c('B0', 'R0', 'initial_R', 'initial_spawn',
                                           'initial_catch', 'passes', 'coupling_error')),
    numbers = t(matrix(take(750), 15, 50)),
    total_mortality = t(matrix(take(750), 15, 50)),
    catch_numbers = t(matrix(take(750), 15, 50)),
    fishing_rates = take(50), retained_catch = take(50),
    spawning_output = take(50), recruitment = take(50),
    virgin_numbers = take(15), initial_equilibrium = take(15),
    adjusted_initial = take(15), recruitment_bias = take(64)
  )
  result$biology <- list(
    growth_parameters = t(matrix(take(4 * 50), 4, 50)),
    length_mean = array(take(15 * 2 * 50), c(15, 2, 50)),
    length_sd = array(take(15 * 2 * 50), c(15, 2, 50)),
    age_length_key = array(take(121 * 15 * 2 * 50), c(121, 15, 2, 50)),
    length_selection = array(take(121 * 2 * 50), c(121, 2, 50)),
    age_selection = array(take(15 * 2 * 50), c(15, 2, 50)),
    selected_weight = array(take(15 * 2 * 50), c(15, 2, 50)),
    fecundity = matrix(take(15 * 50), 15, 50),
    beginning_weight = matrix(take(15 * 50), 15, 50)
  )
  stopifnot(at == nout)
  result
}
