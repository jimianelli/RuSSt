test_that('the cod Hessian recovers analytic survey curvature', {
  model <- objective_input()$model
  model$phase[] <- -1L
  model$phase[27] <- 1L
  out <- cod_hessian(model, model$start)
  # One lognormal observation with input and extra SD both equal to 0.1.
  expect_equal(unname(out$hessian[1, 1]), 1 / 0.2^2, tolerance = 1e-8)
  expect_equal(unname(out$standard_errors[27]), 0.2, tolerance = 1e-8)
  expect_equal(unname(out$standard_errors[-27]), rep(0, 206))
  expect_equal(out$gradient_evaluations, 2L)
})

test_that('the Hessian follows the feasible recruitment direction', {
  model <- objective_input()$model
  model$phase[] <- -1L
  model$phase[c(27, 59, 60)] <- 1L
  p <- model$start
  result <- cod_hessian(model, p, threads = 2L)
  serial <- cod_hessian(model, p, threads = 1L)
  expect_identical(result$hessian, serial$hessian)
  expect_equal(unname(crossprod(result$basis)), diag(2), tolerance = 1e-12)
  expect_equal(unname(colSums(result$basis[59:108, ])), c(0, 0), tolerance = 1e-12)
  direction <- drop(result$basis %*% c(0.3, 0.8))
  value <- function(t) cod_objective(model, p + t * direction)$value
  step <- 1e-3
  scalar <- (value(step) - 2 * value(0) + value(-step)) / step^2
  projected <- drop(crossprod(c(0.3, 0.8), result$hessian %*% c(0.3, 0.8)))
  expect_equal(projected, scalar, tolerance = 1e-5)
})
