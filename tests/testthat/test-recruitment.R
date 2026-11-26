test_that("recruitment deviations and bias agree with independent R and SS3", {
  d <- ss3_recruitment_data()
  o <- annual_model(c(7, -1), d, likelihood = "ss3")
  r <- reference_recruitment(d, c(7, -1))
  for (field in names(r)) {
    expect_equal(o[[field]], r[[field]], tolerance = 1e-12)
  }
  expected <- read.csv(system.file(
    "extdata",
    "ss3-recruitment",
    "reference.csv",
    package = "RuSSt"
  ))
  diff <- ss3_fished_difference(recruitment_metrics(o), expected)
  expect_equal(nrow(diff), 9001L)
  expect_lte(max(abs(diff$difference) / diff$bound), 1)
  header <- readLines(system.file(
    "extdata",
    "ss3-recruitment",
    "reference-objective.txt",
    package = "RuSSt"
  ))
  objective <- as.numeric(sub(
    ".*Objective function value = ([^ ]+).*",
    "\\1",
    header
  ))
  expect_equal(o$objective, objective, tolerance = 1e-12)
  expect_equal(o$recruitment[1], exp(7))
  expect_equal(o$recruitment[-1], o$recruitment_produced)
  expect_equal(o$numbers[-1, 1], o$recruitment_produced)
  expect_equal(
    o$recruitment_produced / o$recruitment_expected,
    exp(d$recruitment_deviations - .5 * d$recruitment_bias * d$sigma_R^2),
    tolerance = 1e-12
  )
  wrong_bias <- d
  wrong_bias$recruitment_bias[] <- 0
  expect_gt(max(abs(annual_model(c(7, -1), wrong_bias)$catch - o$catch)), 100)
  wrong_lag <- d
  wrong_lag$recruitment_deviations <- c(
    tail(d$recruitment_deviations, 1),
    head(d$recruitment_deviations, -1)
  )
  expect_gt(max(abs(annual_model(c(7, -1), wrong_lag)$catch - o$catch)), 10)
  wrong_offset <- sum(d$recruitment_deviations^2) /
    (2 * d$sigma_R^2) +
    length(d$F) * log(d$sigma_R)
  expect_gt(abs(wrong_offset - o$recruitment_nll), 5)
  d$recruitment_deviations[] <- 0
  d$recruitment_bias[] <- 0
  zero <- annual_model(c(7, -1), d)
  d$recruitment_deviations <- d$recruitment_bias <- d$sigma_R <- NULL
  disabled <- annual_model(c(7, -1), d)
  expect_equal(zero$numbers, disabled$numbers, tolerance = 0)
  expect_equal(zero$objective, disabled$objective, tolerance = 0)
  expect_named(disabled$components, c("catch", "index"))
})

test_that("recruitment inputs reject unsupported dimensions and configurations", {
  d <- ss3_recruitment_data()
  expect_snapshot(error = TRUE, annual_model(c(7, -1), within(d, sigma_R <- 0)))
  expect_snapshot(
    error = TRUE,
    annual_model(c(7, -1), within(d, recruitment_deviations <- 0))
  )
  expect_snapshot(
    error = TRUE,
    annual_model(c(7, -1), within(d, recruitment_bias <- rep(1.1, 100)))
  )
  expect_snapshot(
    error = TRUE,
    annual_model(c(7, -1), within(d, recruitment_deviations <- NULL))
  )
  expect_snapshot(
    error = TRUE,
    annual_model(c(7, -1), within(d, recruitment_model <- "constant"))
  )
  expect_snapshot(
    error = TRUE,
    recruitment_gradient(c(7, -1), synthetic_example()$data)
  )
  expect_snapshot(error = TRUE, fit_recruitment(ss3_bh_data()))
})

test_that("reverse BH sensitivities agree with independent R centered differences", {
  centered <- function(p, fn, step = 1e-5) {
    vapply(
      seq_along(p),
      function(k) {
        up <- down <- p
        up[k] <- up[k] + step
        down[k] <- down[k] - step
        (fn(up) - fn(down)) / (2 * step)
      },
      numeric(1)
    )
  }
  d <- ss3_recruitment_data()
  for (mode in c("lognormal", "ss3")) {
    for (p in list(c(6.8, -.8), c(7.1, -1.2))) {
      g <- recruitment_gradient(p, d, likelihood = mode)
      parameters <- c(p, d$recruitment_deviations)
      native <- function(p) {
        d$recruitment_deviations <- p[-(1:2)]
        annual_model(p[1:2], d, likelihood = mode)$objective
      }
      reference <- function(p) {
        d$recruitment_deviations <- p[-(1:2)]
        r <- reference_recruitment(d, p[1:2])
        cr <- if (mode == "ss3") {
          log(1.1 * d$catch_obs) - log(r$catch + .1 * d$catch_obs)
        } else {
          log(d$catch_obs / r$catch)
        }
        sum(.5 * (cr / d$log_sd[1])^2) +
          sum(
            .5 *
              (log(d$index_obs / r$index) / d$log_sd[2])^2 +
              if (mode == "ss3") log(d$log_sd[2]) else 0
          ) +
          r$recruitment_nll
      }
      expect_equal(native(parameters), reference(parameters), tolerance = 1e-12)
      expect_lt(max(abs(g - centered(parameters, native)) / (1 + abs(g))), 2e-6)
      expect_lt(
        max(abs(g - centered(parameters, reference)) / (1 + abs(g))),
        2e-6
      )
      expect_equal(
        unname(tail(g, 1)),
        tail(d$recruitment_deviations, 1) / d$sigma_R^2,
        tolerance = 1e-12
      )
    }
  }
  d$recruitment_deviations <- d$recruitment_bias <- d$sigma_R <- NULL
  d$steepness <- 1
  d$index_epsilon <- 100
  expect_equal(
    unname(recruitment_gradient(c(7, -1), d)),
    centered(c(7, -1), function(p) annual_model(p, d)$objective),
    tolerance = 1e-7
  )
})

test_that("joint zero-sum recruitment fit agrees with the pinned SS3 fit", {
  d <- ss3_recruitment_fit_data()
  expected <- read.csv(system.file(
    "extdata",
    "ss3-recruitment-fit",
    "reference.csv",
    package = "RuSSt"
  ))
  for (start in list(c(6.5, -.5), c(7.3, -1.2))) {
    f <- fit_recruitment(d, start = exp(start), likelihood = "ss3")
    expect_equal(f$convergence, 0L)
    expect_length(f$par, 101L)
    expect_lt(abs(sum(f$deviations)), 1e-12)
    expect_lte(
      max(
        abs(c(f$par[1:2], f$deviations, f$value) - expected$value[1:103]) /
          expected$tolerance[1:103]
      ),
      1
    )
    d$recruitment_deviations <- f$deviations
    g <- recruitment_gradient(f$par[1:2], d, likelihood = "ss3")
    expect_lt(max(abs(c(g[1:2], crossprod(f$basis, g[-(1:2)])))), 1e-4)
    d$recruitment_deviations[] <- 0
  }
  d$recruitment_deviations <- expected$value[3:102]
  o <- annual_model(expected$value[1:2], d, likelihood = "ss3")
  actual <- c(
    o$catch,
    o$index,
    o$catch_nll,
    o$index_nll,
    o$recruitment_nll,
    o$objective
  )
  expect_length(actual, 402L)
  expect_lte(
    max(abs(actual - expected$value[-(1:103)]) / expected$tolerance[-(1:103)]),
    1
  )
})
