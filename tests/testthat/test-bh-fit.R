test_that("shared two-parameter synthetic BH fit matches pinned SS3 fit", {
  d <- ss3_bh_fit_data()
  fit <- fit_annual(d, start = exp(c(6.5, -.5)), likelihood = "ss3")
  expect_equal(fit$convergence, 0L)
  expect_equal(unname(fit$par), c(7, -1), tolerance = 1e-6)
  expected <- utils::read.csv(system.file(
    "extdata",
    "ss3-bh-fit",
    "reference.csv",
    package = "RuSSt"
  ))
  values <- c(fit$par, fit$value, fit$prediction$catch, fit$prediction$index)
  expect_equal(length(values), 25L)
  expect_lte(max(abs(unname(values) - expected$value) / expected$tolerance), 1)
  hessian <- stats::optimHess(fit$par, function(p) {
    annual_model(p, d, likelihood = "ss3")$objective
  })
  expect_gt(min(eigen(hessian, symmetric = TRUE)$values), 0)
  expect_snapshot(annual_gradient(fit$par, d, likelihood = "ss3"), error = TRUE)
})
