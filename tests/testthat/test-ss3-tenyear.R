test_that("ten changing-F years match pinned SS3 and independent R", {
  d <- ss3_tenyear_data()
  o <- annual_model(c(7, -1), d)
  expected <- utils::read.csv(system.file(
    "extdata",
    "ss3-tenyear",
    "reference.csv",
    package = "RuSSt"
  ))
  diff <- ss3_fished_difference(ss3_tenyear_metrics(o, d), expected)
  expect_equal(nrow(diff), 2500L)
  expect_equal(sort(unique(diff$year)), 2000:2010)
  for (metric in unique(diff$metric)) {
    x <- diff[diff$metric == metric, ]
    expect_lte(max(abs(x$difference) / x$bound), 1, label = metric)
  }
  reference <- reference_annual(d, exp(c(7, -1)))
  for (field in names(reference)) {
    expect_equal(o[[field]], reference[[field]], tolerance = 1e-11)
  }
  expect_equal(o$numbers[2:11, 41], rowSums(o$end_numbers[1:10, 40:41]))
})

test_that("ten-year controls detect year, age, units and constant-F mistakes", {
  d <- ss3_tenyear_data()
  o <- annual_model(c(7, -1), d)
  expected <- utils::read.csv(system.file(
    "extdata",
    "ss3-tenyear",
    "reference.csv",
    package = "RuSSt"
  ))
  metrics <- ss3_tenyear_metrics(o, d)
  wrong_year <- metrics
  for (metric in c("catch_age", "start_numbers")) {
    ids <- which(metrics$metric == metric)
    wrong_year$value[ids] <- c(
      tail(metrics$value[ids], 41),
      head(metrics$value[ids], -41)
    )
  }
  diff <- ss3_fished_difference(wrong_year, expected)
  expect_gt(sum(!diff$within_print_bound), 500)
  wrong_age <- metrics
  ids <- which(metrics$metric == "catch_age")
  wrong_age$value[ids] <- as.vector(apply(
    matrix(metrics$value[ids], nrow = 41),
    2,
    rev
  ))
  expect_gt(
    sum(!ss3_fished_difference(wrong_age, expected)$within_print_bound),
    350
  )
  wrong_units <- metrics
  wrong_units$value[wrong_units$metric == "catch_biomass"] <- wrong_units$value[
    wrong_units$metric == "catch_biomass"
  ] *
    1000
  expect_equal(
    sum(!ss3_fished_difference(wrong_units, expected)$within_print_bound),
    10L
  )
  d$F[] <- 0.3
  expect_gt(
    sum(
      !ss3_fished_difference(
        ss3_tenyear_metrics(annual_model(c(7, -1), d), d),
        expected
      )$within_print_bound
    ),
    1000
  )
})
