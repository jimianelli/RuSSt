test_that('native zero-fishing population agrees with an independent life table', {
  x <- biology_input()
  out <- cod_population(x$growth, x$selection, x$deviations,
    c(log(1000), 1, .5, 0, 0, 0), rep(0, 64), rep(0, 50), 0,
    bias_active = c(FALSE, FALSE))
  expected <- 1000 * exp(-.3 * 0:14)
  expected[15] <- expected[15] / (1 - exp(-.3))
  expect_equal(out$virgin_numbers, expected, tolerance = 1e-12)
  expect_equal(out$initial_equilibrium, expected, tolerance = 1e-12)
  expect_equal(out$numbers, matrix(rep(expected, each = 50), 50, 15), tolerance = 1e-12)
  expect_equal(out$recruitment, rep(1000, 50), tolerance = 1e-12)
  expect_equal(out$fishing_rates, rep(0, 50))
  expect_equal(out$catch_numbers, matrix(0, 50, 15))
  expect_lt(out$diagnostics[['coupling_error']], 1e-13)
})

test_that('fished equilibrium, early cohorts and recruitment timing are explicit', {
  x <- biology_input()
  rd <- rep(0, 64)
  rd[1:14] <- seq(-.2, .2, length.out = 14)
  rd[14 + 34] <- .7 # settlement year 2010, not spawning year 2009
  r0 <- 1000
  sr <- c(log(r0), 1, .5, 0, 0, -.4)
  out <- cod_population(x$growth, x$selection, x$deviations, sr, rd,
    rep(0, 50), .1, bias_active = c(FALSE, FALSE))
  s <- out$biology$age_selection[, 1, 1]
  z <- .3 + .1 * s
  expected <- r0 * exp(-.4) * exp(-c(0, cumsum(z[1:14])))
  expected[15] <- expected[15] / (1 - exp(-z[15]))
  expect_equal(out$initial_equilibrium, expected, tolerance = 1e-12)
  adjusted <- expected
  adjusted[2:15] <- adjusted[2:15] * exp(rev(rd[1:14]))
  expect_equal(out$adjusted_initial, adjusted, tolerance = 1e-12)
  expect_equal(out$recruitment[34], r0 * exp(.7), tolerance = 1e-12)
  expect_equal(out$recruitment[33], r0, tolerance = 1e-12)
  expect_equal(out$numbers[35, 2], r0 * exp(.7) * exp(-.3), tolerance = 1e-12)
  biased <- cod_population(x$growth, x$selection, x$deviations, sr, rd,
    rep(0, 50), .1, bias_active = c(TRUE, TRUE))
  years <- 1963:2026
  ramp <- pmax(0, pmin(1, (years - 1967.1) / (1983.5 - 1967.1),
                        (2025.6 - years) / (2025.6 - 2024.4))) * .9449
  expect_equal(biased$recruitment_bias, ramp, tolerance = 1e-13)
  expect_equal(biased$recruitment, r0 * exp(rd[15:64] - .5 * .5^2 * ramp[15:64]), tolerance = 1e-12)
})

test_that('the population guard rejects unsupported recruitment autocorrelation', {
  x <- biology_input()
  expect_snapshot(error = TRUE, cod_population(x$growth, x$selection, x$deviations,
    c(log(1000), .75, .5, 0, .1, 0), rep(0, 64), rep(0, 50), 0))
})

test_that('growth uses the correct January plus-group age weights', {
  x <- biology_input()
  x$deviations[24:50, 1] <- sin(seq_len(27))
  x$deviations[24:50, 2] <- cos(seq_len(27))
  out <- cod_population(x$growth, x$selection, x$deviations,
    c(log(1000), .75, .5, 0, 0, -.4), rep(0, 64), seq(1, 4, length.out=50), .1)
  january <- cod_biology(x$growth, x$selection, x$deviations, out$numbers)
  swapped <- out$numbers
  swapped[, 14:15] <- swapped[, 15:14]
  wrong_plus <- cod_biology(x$growth, x$selection, x$deviations, swapped)
  expect_identical(out$biology$length_mean, january$length_mean)
  expect_identical(out$biology$age_length_key, january$age_length_key)
  expect_gt(max(abs(out$biology$length_mean[15,,] - wrong_plus$length_mean[15,,])), 1e-5)
  expect_equal(unname(out$diagnostics[c('passes','coupling_error')]), c(1,0))
})
