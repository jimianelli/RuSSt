test_that('reverse cod derivatives follow independent centered feasible directions', {
  m <- objective_input()$model
  p <- m$start
  g <- cod_gradient(m, p)
  expect_equal(g$value, cod_objective(m, p)$value, tolerance = 1e-11)
  expect_equal(sum(g$gradient[59:108]), 0, tolerance = 1e-10)
  for (j in c(2,4,20,25,26,27,28,31,45,59,110,145,170)) {
    d <- numeric(207); d[j] <- 1
    if (j %in% 59:108) d[59:108] <- d[59:108] - mean(d[59:108])
    h <- 3e-7 * (1 + abs(p[j]))
    centered <- (cod_objective(m,p+h*d)$value-cod_objective(m,p-h*d)$value)/(2*h)
    expected <- sum(g$unconstrained_gradient*d)
    expect_lt(abs(centered-expected)/(1+abs(expected)), 3e-5)
  }
})

test_that('native cod fitting recovers an independently calculated conditional q', {
  m <- objective_input()$model
  m$phase[] <- -1L; m$phase[27] <- 1L
  m$lower[27] <- -5; m$upper[27] <- 5
  pop <- cod_predict(m)
  coefficient <- sum(pop$numbers[1,]*exp(-pop$total_mortality[1,]/2)*
                       pop$biology$age_selection[,2,1])+1e-6
  expected <- log(500/coefficient)
  fit <- fit_pacific_cod(m,max_iterations=30,tolerance=1e-5)
  expect_equal(fit$converged, TRUE)
  expect_equal(fit$parameters[27],expected,tolerance=1e-6)
  expect_equal(fit$value,cod_objective(m,fit$parameters)$value,tolerance=1e-11)
  expect_equal(fit$parameters[-27],m$start[-27])
})


test_that('active recording preserves feasible gradients and excludes fixed slots', {
  m <- objective_input()$model
  m$phase[] <- -1L
  m$phase[c(20,25,27,28,45:108)] <- 1L
  full <- cod_gradient(m)
  active <- cod_gradient(m, active_only=TRUE)
  expect_equal(active$value, full$value, tolerance=1e-13)
  expect_equal(active$gradient, full$gradient, tolerance=1e-10)
  expect_equal(unname(active$unconstrained_gradient[m$phase<=0]),rep(0,sum(m$phase<=0)))
  expect_lt(active$nodes, full$nodes)
})

test_that('parallel curvature preserves the serial fit and probe count', {
  m <- objective_input()$model
  m$phase[] <- -1L
  m$phase[c(20, 25, 27)] <- 1L
  m$phase[28] <- 2L
  m$lower[28] <- 0
  m$upper[28] <- 1
  serial <- fit_pacific_cod(m, max_iterations = 3L, curvature_threads = 1L)
  parallel <- fit_pacific_cod(m, max_iterations = 3L, curvature_threads = 2L)
  expect_equal(serial$curvature_evaluations, 14)
  expect_identical(parallel$curvature_evaluations, serial$curvature_evaluations)
  expect_identical(parallel$parameters, serial$parameters)
  expect_identical(parallel$value, serial$value)
  expect_identical(parallel$phases, serial$phases)
  expect_identical(parallel$value_evaluations, serial$value_evaluations)
})
