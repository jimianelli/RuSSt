test_that('native Richards initialization agrees with an independent R curve', {
  x <- biology_input()
  o <- do.call(cod_biology, x)
  curve <- function(a) 100 - 90 * exp(-.2 * (a - 1.5))
  initial_plus <- weighted.mean(curve(14) + 0:14 / 14 * (100 - curve(14)), exp(-.2 * 0:14))
  expected <- c(.001, .001 + (10 - .001) / 1.5, curve(2:13), initial_plus)
  expect_equal(o$length_mean[, 1, 1], expected, tolerance = 1e-12)
  expected_mid <- c(.001 + .5 / 1.5 * (10 - .001), 10,
                    curve(2.5:13.5), 100 - (100 - initial_plus) * exp(-.1))
  expect_equal(o$length_mean[, 2, 1], expected_mid, tolerance = 1e-12)
  expect_equal(o$length_mean[, , 1], o$length_mean[, , 23])
  expect_equal(apply(o$age_length_key, 2:4, sum), array(1, c(15, 2, 50)), tolerance = 1e-14)
  expect_gte(min(o$age_length_key), 0)
  expect_equal(o$fecundity[1, ], rep(0, 50))
})

test_that('annual bounded deviations, frozen CV and plus numbers are explicit', {
  x <- biology_input()
  x$deviations[24:50, 1] <- .8
  x$deviations[24:50, 2] <- -.6
  x$deviations[6:50, 3] <- .4
  o <- do.call(cod_biology, x)
  expect_equal(o$growth_parameters[24, 1],
    1 + 19 * plogis(log((10 - 1 + 1e-7) / (20 - 10 + 1e-7)) + .8 * .3), tolerance = 1e-13)
  expect_equal(o$growth_parameters[24, 3],
    plogis(log((.2 + 1e-7) / (1 - .2 + 1e-7)) - .6 * .08), tolerance = 1e-13)
  cv <- o$length_sd / o$length_mean
  expect_equal(cv[, , 1], cv[, , 50], tolerance = 1e-14)
  expect_gt(max(abs(o$length_mean[, , 24] - o$length_mean[, , 23])), .01)
  other <- x
  other$numbers[24, 14:15] <- c(1000, 1)
  p <- do.call(cod_biology, other)
  expect_gt(abs(p$length_mean[15, 1, 25] - o$length_mean[15, 1, 25]), .01)
  expect_equal(p$length_mean[1:14, , ], o$length_mean[1:14, , ])
  # Native returned coefficients are independently reconstructed from its key.
  lengths <- c(.2505, 1:120)
  k <- t(o$age_length_key[, , 2, 30])
  expect_equal(o$age_selection[, 1, 30], as.vector(k %*% o$length_selection[, 1, 30]), tolerance = 1e-13)
  expect_equal(o$selected_weight[, 1, 30],
    as.vector(k %*% (o$length_selection[, 1, 30] * 1e-5 * lengths^3)), tolerance = 1e-13)
})

test_that('unsupported cod growth options fail before fitting', {
  x <- biology_input()
  x$growth[14] <- 2
  expect_snapshot(error = TRUE, do.call(cod_biology, x))
  x <- biology_input()
  x$deviations[1, 1] <- 1
  expect_snapshot(error = TRUE, do.call(cod_biology, x))
})
