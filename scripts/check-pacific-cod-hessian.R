# Independent scalar directional checks and sensitivity to finite differences.
library(RuSSt)
args <- commandArgs(TRUE)
base <- '.local/external/ebspcod'
fit <- readRDS(if (length(args)) args[1] else file.path(base, 'native-full-fit.rds'))
model <- read_pacific_cod(file.path(base, 'original'))
stopifnot(fit$converged)
steps <- c(1e-5, 3e-6, 3e-5)
results <- lapply(steps, function(step) cod_hessian(model, fit$parameters, relative_step = step))
hessian <- results[[1]]
stopifnot(nrow(hessian$hessian) == 177L,
  all(vapply(results, function(x) x$positive_definite, logical(1))))
d <- sqrt(pmax(1, abs(diag(hessian$hessian))))
active <- which(model$phase > 0)
independent <- function(k) {
  coordinates <- cos(k * seq_along(d)) / d
  coordinates <- coordinates / sqrt(sum(coordinates^2))
  direction <- drop(hessian$basis %*% coordinates)
  value <- function(t) cod_objective(model, fit$parameters + t * direction)$value
  h <- 3e-4
  f <- value(0)
  f2 <- function(s) (value(s) - 2 * f + value(-s)) / s^2
  # Richardson extrapolation of scalar central second differences.
  scalar <- (4 * f2(h / 2) - f2(h)) / 3
  expected <- drop(crossprod(coordinates, hessian$hessian %*% coordinates))
  abs(scalar - expected) / (1 + abs(expected))
}
direction_errors <- vapply(c(1, 2, 5, 9), independent, numeric(1))
stopifnot(max(direction_errors) < 2e-4)
evidence <- do.call(rbind, lapply(seq_along(steps), function(i) {
  x <- results[[i]]
  e <- eigen(x$hessian, symmetric = TRUE, only.values = TRUE)$values
  data.frame(relative_step = steps[i], directions = nrow(x$hessian),
    gradient_evaluations = x$gradient_evaluations,
    max_scaled_asymmetry = x$max_scaled_asymmetry, min_eigenvalue = min(e),
    max_scaled_hessian_difference = max(abs(x$hessian - hessian$hessian) / tcrossprod(d)),
    max_relative_se_difference = max(abs(x$standard_errors[active] /
      hessian$standard_errors[active] - 1)),
    independent_direction_max_scaled_error = if (i == 1L) max(direction_errors) else NA_real_)
}))
stopifnot(max(evidence$max_scaled_asymmetry) < 1e-4,
  max(evidence$max_scaled_hessian_difference) < 1e-4,
  max(evidence$max_relative_se_difference) < 5e-4)
write.csv(evidence, 'docs/benchmarks/pacific-cod/hessian-step-checks.csv', row.names = FALSE)
print(evidence, row.names = FALSE)
saveRDS(list(model = model, fit = fit, hessian = hessian),
  file.path(base, 'native-hessian-checkpoint.rds'))
