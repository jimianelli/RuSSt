#' Historical Pacific cod Hessian in feasible parameter coordinates
#' @inheritParams cod_objective
#' @param parameters Full 207-slot historical parameter vector, typically the
#'   parameters returned by [fit_pacific_cod()].
#' @param relative_step Positive relative step for centered differences.
#'   The step in each direction is also limited by the parameter bounds.
#' @param threads Requested Rust workers from 1 to 16. The available CPU
#'   count and number of directions can lower the limit.
#' @return A list with the symmetric Hessian, its orthonormal basis in the full
#'   parameter vector, actual step sizes, gradient evaluation count, maximum
#'   scaled asymmetry before symmetrization, and worker limit. When Cholesky
#'   factorization succeeds it also contains the inverse Hessian and local
#'   parameter standard errors. Otherwise these two fields are `NULL`.
#' @details The Rust evaluator differences the native reverse gradients in
#'   physical coordinates. Main recruitment contrasts preserve the zero-sum
#'   constraint. The historical objective excludes ADMB's optimizer boundary
#'   barrier. Use a converged interior fit for local uncertainty calculations.
#'   An active parameter on a bound prevents the corresponding two-sided
#'   difference. This function computes uncertainty for historical parameters.
#' @md
#' @export
cod_hessian <- function(model, parameters, relative_step = 1e-5, threads = 4L) {
  .checked_cod_parameters(model, parameters)
  stopifnot(is.numeric(relative_step), length(relative_step) == 1L,
    is.finite(relative_step), relative_step > 0,
    is.numeric(threads), length(threads) == 1L, is.finite(threads), threads %in% 1:16)

  active <- which(model$phase > 0)
  main <- intersect(active, 59:108)
  ordinary <- setdiff(active, main)
  n <- length(ordinary) + max(0L, length(main) - 1L)
  if (!n) stop('No independent active cod parameters.')
  labels <- names(model$start)
  if (is.null(labels)) labels <- paste0('slot_', seq_along(model$start))
  basis <- matrix(0, length(parameters), n, dimnames = list(labels, NULL))
  basis[cbind(ordinary, seq_along(ordinary))] <- 1
  direction_names <- labels[ordinary]
  if (length(main) > 1L) {
    contrast <- stats::contr.helmert(length(main))
    cols <- length(ordinary) + seq_len(ncol(contrast))
    basis[main, cols] <- sweep(contrast, 2L, sqrt(colSums(contrast^2)), '/')
    direction_names <- c(direction_names, paste0('main_recdev_contrast_', seq_len(ncol(contrast))))
  }
  colnames(basis) <- direction_names
  coordinate_scale <- 1 + abs(drop(crossprod(basis, parameters)))
  margin <- pmin(parameters - model$lower, model$upper - parameters)
  steps <- vapply(seq_len(n), function(j) {
    touched <- which(basis[, j] != 0)
    min(relative_step * coordinate_scale[j],
        0.5 * min(margin[touched] / abs(basis[touched, j])))
  }, numeric(1))
  if (any(!is.finite(steps) | steps < 128 * .Machine$double.eps * coordinate_scale)) {
    stop('Two-sided cod Hessian requires a numerically usable step inside the bounds.')
  }

  result <- .C(C_russt_cod_hessian, as.integer(length(model$packet)), model$packet,
    as.double(parameters), as.double(model$controls), as.integer(n), as.double(basis),
    steps, threads = as.integer(threads), result = double(n * n), status = integer(1))
  if (result$status != 0L) stop('Native cod Hessian rejected a numerical result.')
  raw <- matrix(result$result, n, n, dimnames = rep(list(direction_names), 2))
  hessian <- (raw + t(raw)) / 2
  scale <- sqrt(pmax(1, abs(diag(raw))))
  asymmetry <- max(abs(raw - t(raw)) / tcrossprod(scale))
  factor <- tryCatch(chol(hessian), error = function(e) NULL)
  covariance <- standard_errors <- NULL
  if (!is.null(factor)) {
    covariance <- chol2inv(factor)
    dimnames(covariance) <- dimnames(hessian)
    standard_errors <- stats::setNames(sqrt(rowSums((basis %*% covariance) * basis)), labels)
  }
  list(hessian = hessian, basis = basis, step_sizes = stats::setNames(steps, direction_names),
    gradient_evaluations = 2L * n, max_scaled_asymmetry = asymmetry,
    threads = result$threads, positive_definite = !is.null(factor),
    covariance = covariance, standard_errors = standard_errors)
}
