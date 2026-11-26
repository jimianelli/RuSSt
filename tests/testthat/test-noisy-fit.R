test_that("noisy shared fit matches SS3 estimates and residual components", {
  file <- system.file("extdata", "ss3-noisy-fit", "data.ss", package = "RuSSt")
  d <- ss3_bh_fit_data(file)
  expected <- read.csv(system.file(
    "extdata",
    "ss3-noisy-fit",
    "reference.csv",
    package = "RuSSt"
  ))
  fits <- lapply(
    list(c(6.5, -.5), c(7.4, -1.3), c(6.8, -1.8)),
    function(start) {
      fit_annual(d, start = exp(start), likelihood = "ss3")
    }
  )
  for (fit in fits) {
    expect_equal(fit$convergence, 0L)
    expect_lte(
      max(
        abs(c(fit$par, fit$value) - expected$value[1:3]) /
          expected$tolerance[1:3]
      ),
      1
    )
  }
  fit <- fits[[1]]
  common <- annual_model(expected$value[1:2], d, likelihood = "ss3")
  actual <- c(
    fit$par,
    fit$value,
    common$catch,
    common$index,
    common$catch_nll,
    common$index_nll,
    common$objective
  )
  expect_length(actual, 48L)
  expect_lte(max(abs(actual - expected$value) / expected$tolerance), 1)
  independent <- reference_bh(d, expected$value[1:2])
  expect_equal(common$catch, independent$catch, tolerance = 1e-12)
  expect_equal(common$index, independent$index, tolerance = 1e-12)
  catch_loss <- .5 *
    ((log(1.1 * d$catch_obs) - log(independent$catch + .1 * d$catch_obs)) /
      .2)^2
  index_loss <- .5 *
    ((log(d$index_obs) - log(independent$index)) / .2)^2 +
    log(.2)
  expect_equal(common$catch_nll, catch_loss, tolerance = 1e-12)
  expect_equal(common$index_nll, index_loss, tolerance = 1e-12)
  expect_gt(sum(catch_loss), 1)
  expect_gt(max(abs(fit$par - c(7, -1))), .01)
  plain <- .5 * ((log(d$catch_obs) - log(common$catch)) / .2)^2
  expect_gt(abs(sum(plain - catch_loss)), .1)
  hessian <- optimHess(fit$par, function(p) {
    annual_model(p, d, likelihood = "ss3")$objective
  })
  expect_gt(min(eigen(hessian, symmetric = TRUE)$values), 0)
})
