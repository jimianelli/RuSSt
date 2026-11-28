#' Generate the supported Pacific cod growth and selection kernels in Rust
#' @param growth Nineteen original-order SS3 MG parameters for the supported
#'   single-sex Richards configuration (including deviation SDs).
#' @param selection Sixteen original-order length-selection parameters,
#'   including fishery replacement blocks and survey deviation SD.
#' @param deviations A 50-by-3 matrix for 1977--2026: standardized L1 growth,
#'   K growth and survey ascending-width deviations. Values outside the input
#'   deviation periods must be zero.
#' @param numbers A 50-by-15 matrix of January numbers for ages 0--14+.
#'   Only the age-13/14 ratio is used, for the numbers-weighted growth of the
#'   plus group. This coupling remains conditional when numbers come from SS3.
#' @return Annual adjusted growth parameters, beginning/midyear lengths and
#'   SDs, age-length keys, length/age selection, selected biomass coefficients,
#'   beginning weights and fecundity. Array dimensions are age/length first,
#'   then subseason/fleet and year, as appropriate.
#' @details This configuration-specific experimental path generates biology
#'   from original parameters in Rust, not report-generated kernels. It uses
#'   age at L1 = 1.5, Linf input, normal length variation with first-year frozen
#'   CVs, legacy -999 plus-size initialization, annual bounded logit growth
#'   deviations from 2000, pattern-24 length selection, 1977--1989 replacement
#'   blocks and additive survey-width deviations from 1982. It does not
#'   initialize population numbers, generate recruitment, evaluate a complete
#'   objective, or expose automatic derivatives. Other SS3 configurations,
#'   multiple seasons/sexes, cohort-growth multipliers and sentinel selection
#'   options below -999 are unsupported.
#' @export
cod_biology <- function(growth, selection, deviations, numbers) {
  finite <- function(x) is.numeric(x) && all(is.finite(x))
  if (!finite(growth) || length(growth) != 19L || !is.null(dim(growth)) ||
      !finite(selection) || length(selection) != 16L || !is.null(dim(selection)) ||
      !finite(deviations) || !identical(dim(deviations), c(50L, 3L)) ||
      any(deviations[1:23, 1:2] != 0) || any(deviations[1:5, 3] != 0) ||
      !finite(numbers) || !identical(dim(numbers), c(50L, 15L)) || any(numbers < 0) ||
      growth[14] != 1 || growth[15] != .5 || growth[17] != 0 || growth[19] != 0 || selection[16] != 0) {
    stop('Supply supported original-order cod parameters, 50-year deviation matrices and nonnegative January numbers.')
  }
  nout <- as.integer(50 * (4 + 2 * 15 + 2 * 15 + 2 * 15 * 121 +
                            2 * 121 + 2 * 15 + 2 * 15 + 15 + 15))
  o <- .C(C_russt_cod_biology, as.double(growth), as.double(selection),
          as.double(t(deviations)), as.double(t(numbers)), nout,
          result = double(nout), status = integer(1))
  if (o$status != 0L) stop('Native cod biology rejected parameters or numerical result.')
  at <- 0L
  take <- function(n) {
    v <- o$result[at + seq_len(n)]
    at <<- at + n
    v
  }
  result <- list(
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
