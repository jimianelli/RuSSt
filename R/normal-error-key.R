#' Generate a supplied normal measurement-error or length key in Rust
#' @param mean Finite means, one per latent state.
#' @param sd Matching positive standard deviations.
#' @param cutpoints Strictly increasing finite upper edges of all bins except
#'   the last. The first and last bins absorb the entire lower/upper tails.
#' @return A latent-state-by-observed-bin matrix of probabilities.
#' @details The native CDF uses the polynomial convention independently
#'   implemented for ADMB/SS3 comparisons. Its error relative to the exact normal
#'   CDF is approximately 7.5e-8. It does not estimate means or SDs, truncate the
#'   distribution, or expose automatic derivatives.
#' @export
normal_error_key <- function(mean, sd, cutpoints) {
  finite <- function(x) is.numeric(x) && is.null(dim(x)) && all(is.finite(x))
  if (!finite(mean) || length(mean) < 1L || !finite(sd) ||
      length(sd) != length(mean) || any(sd <= 0) || !finite(cutpoints) ||
      length(cutpoints) < 1L || any(diff(cutpoints) <= 0) ||
      length(mean) * (length(cutpoints) + 1) > .Machine$integer.max) {
    stop('Supply finite means, matching positive SDs and strictly increasing cutpoints.')
  }
  bins <- length(cutpoints) + 1L
  o <- .C(C_russt_normal_key, as.integer(length(mean)), as.integer(bins),
          as.double(mean), as.double(sd), as.double(cutpoints),
          result = double(length(mean) * bins), status = integer(1))
  if (o$status != 0L) stop('Native normal-error key rejected inputs or numerical result.')
  t(matrix(o$result, bins, length(mean)))
}
