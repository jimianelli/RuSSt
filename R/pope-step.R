#' Solve fleet harvest rates from retained catches and advance a Pope population
#' @param numbers,natural_mortality Group-by-age matrices, as in [fleet_step()].
#' @param retained_biomass Group-by-age-by-fleet array of retained selected
#'   weight coefficients. Units times abundance must match `observed_catch`.
#' @param dead_selectivity Matching nonnegative array of dead-removal selection.
#' @param observed_catch Nonnegative retained biomass catches, one per fleet.
#' @param recruitment Nonnegative next-January entrants, one per group.
#' @param max_harvest Maximum harvest fraction, strictly between zero and one.
#' @param cap_epsilon Positive smoothing threshold below max_harvest.
#' @param nil_numbers Positive denominator stabilizer; pinned SS3 uses 1e-7.
#' @return Fleet harvest rates, vulnerable/retained biomasses, dead catches by
#'   fleet, aggregate dead removals after the age cap, effective Z, survivors,
#'   next numbers, and raw/transformed crash penalty (no external lambda).
#' @details All calculations run in Rust. Rates solve retained catch divided
#'   by natural-mortality midyear selected retained biomass, with smooth fleet
#'   caps. Summed dead removals receive a separate group/age cap before survival.
#'   As in SS3, that aggregate cap does not rescale reported fleet removals.
#'   Consequently summed fleet catches can differ from mortality-used removals
#'   when a cap binds. Selection and weights are supplied; this function does
#'   not generate them, predict recruitment or fit population parameters.
#' @export
pope_step <- function(
  numbers,
  natural_mortality,
  retained_biomass,
  dead_selectivity,
  observed_catch,
  recruitment,
  max_harvest = .8,
  cap_epsilon = 1e-6,
  nil_numbers = 1e-7
) {
  valid <- function(x) is.numeric(x) && all(is.finite(x)) && all(x >= 0)
  shape <- dim(numbers)
  ds <- dim(retained_biomass)
  scalar <- function(x) {
    is.numeric(x) && is.null(dim(x)) && length(x) == 1L && is.finite(x) && x > 0
  }
  if (
    !valid(numbers) ||
      length(shape) != 2L ||
      shape[1] < 1L ||
      shape[2] < 2L ||
      !valid(natural_mortality) ||
      !identical(dim(natural_mortality), shape) ||
      !valid(retained_biomass) ||
      length(ds) != 3L ||
      !identical(ds[1:2], shape) ||
      ds[3] < 1L ||
      length(retained_biomass) > .Machine$integer.max ||
      !valid(dead_selectivity) ||
      !identical(dim(dead_selectivity), ds) ||
      !valid(observed_catch) ||
      !is.null(dim(observed_catch)) ||
      length(observed_catch) != ds[3] ||
      !valid(recruitment) ||
      !is.null(dim(recruitment)) ||
      length(recruitment) != shape[1] ||
      !scalar(max_harvest) ||
      max_harvest >= 1 ||
      !scalar(cap_epsilon) ||
      cap_epsilon >= max_harvest ||
      !scalar(nil_numbers)
  ) {
    stop(
      "Supply matching nonnegative states, retained/dead fleet coefficients, catches, recruitment and valid cap settings."
    )
  }
  out <- .C(
    C_russt_pope_step,
    as.integer(shape[1]),
    as.integer(shape[2]),
    as.integer(ds[3]),
    as.double(numbers),
    as.double(natural_mortality),
    as.double(retained_biomass),
    as.double(dead_selectivity),
    as.double(observed_catch),
    as.double(recruitment),
    as.double(c(max_harvest, cap_epsilon, nil_numbers)),
    rates = double(ds[3]),
    vbio = double(ds[3]),
    catch = double(length(retained_biomass)),
    retcatch = double(ds[3]),
    totaldead = double(length(numbers)),
    z = double(length(numbers)),
    survivors = double(length(numbers)),
    next_numbers = double(length(numbers)),
    penalty = double(2),
    status = integer(1)
  )
  if (out$status != 0L) {
    stop(
      "Rust catch-conditioned Pope step rejected inputs or numerical result."
    )
  }
  list(
    harvest_rates = out$rates,
    vulnerable_biomass = out$vbio,
    retained_catch = out$retcatch,
    catch_numbers = array(out$catch, ds),
    mortality_removals = matrix(out$totaldead, nrow = shape[1]),
    total_mortality = matrix(out$z, nrow = shape[1]),
    survivors = matrix(out$survivors, nrow = shape[1]),
    next_numbers = matrix(out$next_numbers, nrow = shape[1]),
    crash_penalty = stats::setNames(out$penalty, c("raw", "transformed"))
  )
}
