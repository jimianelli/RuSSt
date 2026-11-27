test_that("multi-group multi-fleet transitions agree with independent R", {
  n <- matrix(c(100, 80, 70, 60, 40, 30, 20, 10), 2, 4)
  m <- matrix(c(.1, .2, .15, .25, .2, .3, .25, .35), 2, 4)
  rates <- array(seq_len(24) / 250, c(2, 4, 3))
  recruits <- c(10, 12)
  total <- apply(rates, c(1, 2), sum)
  for (method in c("baranov", "pope")) {
    z <- if (method == "pope") m - log1p(-total) else m + total
    catch <- if (method == "pope") {
      sweep(rates, c(1, 2), n * exp(-m / 2), "*")
    } else {
      sweep(rates, c(1, 2), n * (1 - exp(-z)) / z, "*")
    }
    survivors <- if (method == "pope") {
      n * exp(-m) * (1 - total)
    } else {
      n * exp(-z)
    }
    nextn <- cbind(recruits, survivors[, 1:3])
    nextn[, 4] <- nextn[, 4] + survivors[, 4]
    o <- fleet_step(n, m, rates, recruits, method)
    expect_equal(o$total_mortality, z, tolerance = 1e-13)
    expect_equal(o$survivors, survivors, tolerance = 1e-13)
    expect_equal(o$catch_numbers, catch, tolerance = 1e-13)
    expect_equal(o$next_numbers, unname(nextn), tolerance = 1e-13)
    permuted <- fleet_step(n, m, rates[,, 3:1], recruits, method)
    expect_equal(permuted$next_numbers, o$next_numbers, tolerance = 1e-13)
    expect_equal(
      permuted$catch_numbers,
      o$catch_numbers[,, 3:1],
      tolerance = 1e-13
    )
  }
  o <- fleet_step(n, m, array(0, c(2, 4, 2)), recruits)
  expect_equal(o$survivors, n * exp(-m), tolerance = 1e-13)
  expect_equal(o$catch_numbers, array(0, c(2, 4, 2)))
})

test_that("the original one-fleet annual slice agrees with the explicit-state step", {
  x <- synthetic_example()
  annual <- annual_model(log(x$truth), x$data)
  h <- array(x$data$F[1] * x$data$selectivity, c(1, 6, 1))
  o <- fleet_step(
    matrix(annual$numbers[1, ], 1),
    matrix(x$data$M, 1, 6),
    h,
    x$truth[1]
  )
  expect_equal(
    unname(o$next_numbers[1, ]),
    annual$numbers[2, ],
    tolerance = 1e-12
  )
  expect_equal(
    unname(o$catch_numbers[1, , 1]),
    annual$catch_age[1, ],
    tolerance = 1e-12
  )
  expect_equal(
    unname(o$survivors[1, ]),
    annual$end_numbers[1, ],
    tolerance = 1e-12
  )
})

test_that("invalid states and Pope rate semantics are rejected", {
  n <- matrix(c(100, 50), 1)
  m <- matrix(.1, 1, 2)
  h <- array(.2, c(1, 2, 2))
  expect_snapshot(error = TRUE, fleet_step(n, m, h, 1, method = "invalid"))
  expect_snapshot(
    error = TRUE,
    fleet_step(n, m, array(.6, c(1, 2, 2)), 1, method = "pope")
  )
  expect_snapshot(error = TRUE, fleet_step(n, m, array(.1, c(2, 2, 1)), 1))
  expect_snapshot(error = TRUE, fleet_step(n, m, h, c(1, 2)))
  expect_snapshot(
    error = TRUE,
    fleet_step(n, m, array(NA_real_, c(1, 2, 2)), 1)
  )
  expect_snapshot(error = TRUE, fleet_step(n, matrix(-.1, 1, 2), h, 1))
})
