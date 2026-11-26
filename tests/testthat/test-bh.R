test_that("constant default is unchanged and BH matches independent transitions and SS3", {
  x <- synthetic_example()
  default <- annual_model(log(x$truth), x$data)
  d <- x$data
  d$recruitment_model <- "constant"
  expect_equal(annual_model(log(x$truth), d), default)
  d$steepness <- -1
  d$spawning_epsilon <- -1
  expect_equal(annual_model(log(x$truth), d), default)
  expect_equal(default$recruitment, rep(1000, 11))
  d <- ss3_bh_data()
  o <- annual_model(c(7, -1), d, likelihood = "ss3")
  reference <- reference_bh(d, c(7, -1))
  for (field in names(reference)) {
    expect_equal(o[[field]], reference[[field]], tolerance = 1e-11)
  }
  expected <- utils::read.csv(system.file(
    "extdata",
    "ss3-bh",
    "reference.csv",
    package = "RuSSt"
  ))
  diff <- ss3_fished_difference(ss3_bh_metrics(o, d), expected)
  expect_equal(nrow(diff), 2524L)
  expect_lte(max(abs(diff$difference) / diff$bound), 1)
  expect_equal(o$recruitment[-1], o$recruitment_produced)
  expect_equal(o$numbers[, 1], o$recruitment)
  expect_lt(tail(o$recruitment, 2)[1] / o$recruitment[1], .65)
  expect_lt(tail(o$spawning, 1) / o$unfished_spawning, .15)
})

test_that("lag and spawning-reference controls detect incorrect recruitment", {
  d <- ss3_bh_data()
  o <- annual_model(c(7, -1), d)
  wrong_lag <- reference_bh(d, c(7, -1), lag = 2)
  wrong_scale <- reference_bh(
    d,
    c(7, -1),
    reference_scale = exp(d$M * d$timing)
  )
  expect_gt(max(abs(wrong_lag$recruitment - o$recruitment)), 20)
  expect_gt(max(abs(wrong_scale$recruitment - o$recruitment)), 1)
  no_offset <- d
  no_offset$spawning_epsilon <- 0
  expect_gt(
    abs(
      tail(annual_model(c(7, -1), no_offset)$recruitment_produced, 1) -
        tail(o$recruitment_produced, 1)
    ),
    .001
  )
})

test_that("BH steepness hand check and unsupported gradient are explicit", {
  d <- ss3_bh_data()
  d$F <- -log(.2) / d$timing
  d$selectivity[] <- 1
  d$catch_obs <- d$index_obs <- 1
  d$spawning_epsilon <- 0
  o <- annual_model(c(7, -1), d)
  expect_equal(o$spawning / o$unfished_spawning, .2)
  expect_equal(o$recruitment_produced / exp(7), d$steepness)
  d$steepness <- 1
  expect_equal(annual_model(c(7, -1), d)$recruitment_produced, exp(7))
  expect_snapshot(annual_gradient(c(7, -1), ss3_bh_data()), error = TRUE)
  d <- ss3_bh_data()
  d$timing <- 0
  expect_snapshot(annual_model(c(7, -1), d), error = TRUE)
})
