test_that("fixed-F fishing year agrees with SS3 at its printed precision", {
  expected <- utils::read.csv(system.file(
    "extdata",
    "ss3-fished",
    "reference.csv",
    package = "RuSSt"
  ))
  d <- ss3_fished_data()
  o <- annual_model(c(7, -1), d)
  diff <- ss3_fished_difference(ss3_fished_metrics(o, d), expected)
  expect_equal(nrow(diff), 250L)
  for (metric in unique(diff$metric)) {
    x <- diff[diff$metric == metric, ]
    expect_lte(max(abs(x$difference) / x$bound), 1, label = metric)
  }
  expect_equal(o$fishing_mortality[1, ], c(0, 0, rep(0.3, 39)))
  expect_equal(o$total_mortality[1, ], c(0.1, 0.1, rep(0.4, 39)))
  # 2001 B is after ageing, plus-group accumulation and fresh recruitment.
  expect_equal(o$numbers[2, 1], exp(7))
  expect_equal(o$numbers[2, 2:40], o$end_numbers[1, 1:39])
  expect_equal(o$numbers[2, 41], sum(o$end_numbers[1, 40:41]))
  expect_gt(max(abs(o$numbers[2, ] - o$end_numbers[1, ])), 100)
})

test_that("comparison detects F, survey timing and year-label mismatches", {
  expected <- utils::read.csv(system.file(
    "extdata",
    "ss3-fished",
    "reference.csv",
    package = "RuSSt"
  ))
  d <- ss3_fished_data()
  wrong_f <- d
  wrong_f$F[] <- 0.31
  diff <- ss3_fished_difference(
    ss3_fished_metrics(annual_model(c(7, -1), wrong_f), wrong_f),
    expected
  )
  expect_gt(sum(!diff$within_print_bound[diff$metric == "catch_age"]), 30)
  wrong_time <- d
  wrong_time$timing <- 0
  diff <- ss3_fished_difference(
    ss3_fished_metrics(annual_model(c(7, -1), wrong_time), wrong_time),
    expected
  )
  expect_gt(
    abs(diff$difference[diff$metric == "index"]),
    diff$bound[diff$metric == "index"]
  )
  o <- annual_model(c(7, -1), d)
  actual <- ss3_fished_metrics(o, d)
  actual$value[actual$metric == "next_start_numbers"] <- o$end_numbers[1, ]
  diff <- ss3_fished_difference(actual, expected)
  expect_gt(
    sum(!diff$within_print_bound[diff$metric == "next_start_numbers"]),
    30
  )
})
