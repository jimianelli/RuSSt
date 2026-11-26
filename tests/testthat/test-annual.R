test_that("installed Rust entry point matches independent population and objective", {
  fixture <- synthetic_example()
  for (timing in c(0, 0.5, 1)) {
    d <- fixture$data
    d$timing <- timing
    p <- c(713, 0.63)
    actual <- annual_model(log(p), d)
    reference <- reference_annual(d, p)
    for (field in names(reference)) {
      expect_equal(actual[[field]], reference[[field]], tolerance = 1e-11)
    }
    components <- c(
      catch = sum((log(d$catch_obs / reference$catch) / d$log_sd[1])^2) / 2,
      index = sum((log(d$index_obs / reference$index) / d$log_sd[2])^2) / 2
    )
    expect_equal(actual$components, components, tolerance = 1e-11)
    expect_equal(actual$objective, sum(components), tolerance = 1e-11)
  }
})

test_that("two-age plus group retains both incoming and oldest survivors", {
  d <- synthetic_example()$data
  d$weight <- c(1, 1)
  d$maturity <- c(1, 1)
  d$selectivity <- c(1, 1)
  d$F <- c(0.3, 0.4)
  d$catch_obs <- d$index_obs <- c(1, 1)
  o <- annual_model(log(c(100, 0.5)), d)
  expect_equal(o$numbers[1, 2], 100 * exp(-0.2) / (1 - exp(-0.2)))
  expect_equal(o$numbers[2, 2], sum(o$numbers[1, ]) * exp(-0.5))
  expect_equal(o$catch_age[1, ], o$numbers[1, ] * 0.3 / 0.5 * (1 - exp(-0.5)))
})

test_that("catch anchors recruitment and index identifies q from multiple starts", {
  x <- synthetic_example()
  expect_equal(annual_model(log(x$truth), x$data)$objective, 0)
  for (start in list(c(500, 0.8), c(2000, 0.1), c(100, 2))) {
    fit <- fit_annual(x$data, start)
    expect_equal(fit$convergence, 0L)
    expect_equal(fit$estimates, x$truth, tolerance = 1e-6)
    expect_lt(fit$value, 1e-8)
  }
  # Independent exact log-linear solution also works for perturbed observations.
  d <- x$data
  d$catch_obs <- d$catch_obs * exp(seq(-0.08, 0.1, length.out = 10))
  d$index_obs <- d$index_obs * exp(seq(0.03, -0.06, length.out = 10))
  base <- reference_annual(d, c(1, 1))
  r <- mean(log(d$catch_obs / base$catch))
  q <- mean(log(d$index_obs / base$index)) - r
  fit <- fit_annual(d)
  expect_equal(unname(log(fit$estimates)), c(r, q), tolerance = 1e-6)
  expect_gt(
    min(
      eigen(
        stats::optimHess(fit$par, function(p) annual_model(p, d)$objective),
        symmetric = TRUE
      )$values
    ),
    0
  )
})

test_that("invalid dimensions and numerical values fail before crossing ABI", {
  x <- synthetic_example()
  bad <- x$data
  bad$selectivity <- 1
  expect_snapshot(annual_model(log(x$truth), bad), error = TRUE)
  bad <- x$data
  bad$M <- NA_real_
  expect_snapshot(annual_model(log(x$truth), bad), error = TRUE)
  expect_snapshot(annual_model(c(1000, 0), x$data), error = TRUE)
  bad <- x$data
  bad$F[] <- 0
  expect_snapshot(annual_model(log(x$truth), bad), error = TRUE)
  expect_snapshot(fit_annual(x$data, c(-1, 1)), error = TRUE)
})

test_that("explicit index epsilon matches independent formula and preserves dynamics", {
  x <- synthetic_example()
  baseline <- annual_model(log(x$truth), x$data)
  d <- x$data
  d$index_epsilon <- 0
  expect_equal(annual_model(log(x$truth), d), baseline)
  d$index_epsilon <- 25
  actual <- annual_model(log(x$truth), d)
  reference <- reference_annual(d, x$truth)
  expect_equal(actual$index, reference$index, tolerance = 1e-12)
  expect_equal(actual$index - baseline$index, rep(unname(x$truth[2]) * 25, 10))
  expect_equal(actual$end_numbers, baseline$end_numbers)
  expected <- sum((log(d$index_obs / reference$index) / d$log_sd[2])^2) / 2
  expect_equal(unname(actual$components["index"]), expected, tolerance = 1e-12)
})
