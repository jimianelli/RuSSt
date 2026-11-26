test_that("catch and multinomial hand checks are not confused with executable evidence", {
  expect_equal(
    observation_nll(100, 80, .2, "ss3_catch"),
    0.5033591002157931,
    tolerance = 1e-12
  )
  expect_equal(
    observation_nll(100, 80, .2),
    0.622413056163967,
    tolerance = 1e-12
  )
  expect_equal(
    multinomial_nll(c(.6, .4), c(.5, .5), 100),
    2.0135513550688864,
    tolerance = 1e-12
  )
  # Omitting the observed-data offset gives cross entropy, a different value.
  cross_entropy <- -100 * sum(c(.6, .4) * log(c(.5, .5)))
  expect_gt(abs(cross_entropy - multinomial_nll(c(.6, .4), c(.5, .5), 100)), 60)
  expect_equal(multinomial_nll(c(.6, .4), c(.6, .4), 100), 0)
  expect_equal(observation_nll(100, 100, .2, "ss3_index"), log(.2))
})

test_that("explicit likelihood modes preserve defaults and match independent formulas", {
  x <- synthetic_example()
  p <- log(c(800, .5))
  plain <- annual_model(p, x$data)
  expect_equal(plain, annual_model(p, x$data, likelihood = "lognormal"))
  d <- ss3_tenyear_data()
  o <- annual_model(c(7, -1), d, likelihood = "ss3")
  expected_c <- .5 *
    (log(1.1 * d$catch_obs / (o$catch + .1 * d$catch_obs)) / d$log_sd[1])^2
  expected_i <- .5 *
    (log(d$index_obs / o$index) / d$log_sd[2])^2 +
    log(d$log_sd[2])
  expect_equal(o$catch_nll, expected_c, tolerance = 1e-11)
  expect_equal(o$index_nll, expected_i, tolerance = 1e-11)
  expect_equal(
    o$catch_nll,
    observation_nll(d$catch_obs, o$catch, .2, "ss3_catch")
  )
  expect_equal(
    o$index_nll,
    observation_nll(d$index_obs, o$index, .2, "ss3_index")
  )
  expect_equal(unname(o$components), c(sum(o$catch_nll), sum(o$index_nll)))
  expect_equal(
    observation_nll(c(100, 200), c(80, 210), c(.2, .3)),
    .5 * (log(c(100, 200) / c(80, 210)) / c(.2, .3))^2,
    tolerance = 1e-12
  )
})

test_that("SS3 catch and index terms and totals match executable reference", {
  expected <- utils::read.csv(system.file(
    "extdata",
    "ss3-tenyear",
    "reference-likelihood.csv",
    package = "RuSSt"
  ))
  d <- ss3_tenyear_data()
  o <- annual_model(c(7, -1), d, likelihood = "ss3")
  values <- c(o$catch_nll, o$index_nll, o$components, o$objective)
  expect_equal(length(values), 25L)
  expect_lte(
    max(abs(unname(values) - expected$value) / ss3_print_bound(expected$value)),
    1
  )
  plain <- annual_model(c(7, -1), d)
  expect_gt(
    sum(
      abs(c(plain$catch_nll, plain$index_nll) - expected$value[1:22]) >
        ss3_print_bound(expected$value[1:22])
    ),
    20
  )
})

test_that("narrow transformed age bins and offset likelihood match executable", {
  expected <- utils::read.csv(system.file(
    "extdata",
    "ss3-age",
    "reference.csv",
    package = "RuSSt"
  ))
  o <- annual_model(c(7, -1), ss3_tenyear_data(), likelihood = "ss3")
  p <- c(sum(o$catch_age[1, 1:3]), sum(o$catch_age[1, 4:41]))
  p <- p / sum(p)
  observed <- c(.6, .4)
  value <- multinomial_nll(observed, p, 100)
  actual <- c(observed, p, 100 * observed * log(observed / p), value)
  expect_lte(
    max(abs(actual - expected$value) / ss3_print_bound(expected$value)),
    1
  )
  expect_gt(abs(-100 * sum(observed * log(p)) - tail(expected$value, 1)), 60)
  expect_gt(
    abs(multinomial_nll(observed, rev(p), 100) - tail(expected$value, 1)),
    10
  )
  expect_equal(multinomial_nll(observed, p, 200), 2 * value)
})

test_that("unsupported composition and observation inputs fail explicitly", {
  expect_snapshot(multinomial_nll(c(0, 1), c(.5, .5), 100), error = TRUE)
  expect_snapshot(multinomial_nll(c(.6, .4), c(.5, .6), 100), error = TRUE)
  expect_snapshot(observation_nll(0, 80, .2, "ss3_catch"), error = TRUE)
})
