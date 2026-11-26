test_that("virgin numbers match pinned SS3 fixed-parameter report", {
  expected <- utils::read.csv(system.file(
    "extdata",
    "ss3-virgin.csv",
    package = "RuSSt"
  ))
  d <- list(
    M = 0.1,
    timing = 0,
    F = 0.1,
    weight = rep(1, 41),
    maturity = rep(1, 41),
    selectivity = rep(1, 41),
    catch_obs = 1,
    index_obs = 1,
    log_sd = c(0.1, 0.2)
  )
  # SS3 Simple: total log R0 8.81206; female proportion 0.5.
  actual <- annual_model(c(8.81206 + log(0.5), 0), d)$numbers[1, ]
  expect_equal(expected$age, 0:40)
  expect_lt(max(abs(actual / expected$numbers - 1)), 5e-6)
})
