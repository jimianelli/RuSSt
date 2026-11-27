test_that('hybrid F reproduces an independent continuous-catch solution', {
  n <- matrix(c(100, 80, 60, 40, 30, 20), 2, 3)
  m <- matrix(.2, 2, 3)
  s <- array(1, c(2, 3, 1))
  observed <- 45
  exact_f <- uniroot(function(f) sum(n) * f / (.2 + f) *
                        (1 - exp(-.2 - f)) - observed, c(0, 2), tol = 1e-13)$root
  o <- hybrid_step(n, m, s, s, observed, c(5, 7), iterations = 30L,
                   spawning_weights = matrix(c(0, 0, .2, .3, 1, 1), 2, 3))
  expect_equal(o$spawning_output, sum(n * matrix(c(0, 0, .2, .3, 1, 1), 2, 3)), tolerance = 1e-13)
  expect_equal(o$fishing_rates, exact_f, tolerance = 2e-6)
  expect_equal(o$retained_catch, observed, tolerance = 2e-6)
  expect_equal(o$survivors, n * exp(-.2 - o$fishing_rates), tolerance = 1e-13)
  expect_equal(o$next_numbers[, 3], rowSums(o$survivors[, 2:3]), tolerance = 1e-13)
  expect_equal(o$next_numbers[, 1], c(5, 7))
  zero <- hybrid_step(n, m * 0, s, s, 0, c(5, 7))
  expect_equal(zero$total_mortality, m * 0)
  expect_equal(zero$survivors, n)
})

test_that('hybrid fleets share mortality and retain fleet ordering', {
  n <- matrix(c(100, 80, 60, 40, 30, 20), 2, 3)
  m <- matrix(seq(.1, .3, length.out = 6), 2, 3)
  s <- array(seq(.2, 1, length.out = 12), c(2, 3, 2))
  w <- sweep(s, 2, c(1, 2, 4), '*')
  o <- hybrid_step(n, m, w, s, c(12, 18), c(5, 7))
  z <- m + s[, , 1] * o$fishing_rates[1] + s[, , 2] * o$fishing_rates[2]
  expect_equal(o$total_mortality, z, tolerance = 1e-13)
  expected <- sweep(s, c(1, 2), n * (1 - exp(-z)) / z, '*')
  expected <- sweep(expected, 3, o$fishing_rates, '*')
  expect_equal(o$catch_numbers, expected, tolerance = 1e-13)
  p <- hybrid_step(n, m, w[, , 2:1], s[, , 2:1], c(18, 12), c(5, 7))
  expect_equal(p$fishing_rates, rev(o$fishing_rates), tolerance = 1e-13)
  expect_equal(p$next_numbers, o$next_numbers, tolerance = 1e-13)
  one <- hybrid_step(n, m, w, s, c(12, 18), c(5, 7), iterations = 1L)
  expect_gt(max(abs(one$fishing_rates - o$fishing_rates)), 1e-5)
})

test_that('projection handles sparse bins and adjusted sample sizes', {
  x <- c(4, 3, 2)
  k <- matrix(c(1, 0, .5, 0, 1, .5, 0, 0, 0), 3, 3)
  obs <- c(3, 2, 0)
  o <- composition_projection(x, k, obs, add_to = 1e-4,
                              sample_size = 20, min_sample_size = 50, lambda = .7)
  p <- as.vector(x %*% k)
  p <- p / sum(p) + 1e-4
  p <- p / sum(p)
  ob <- obs / sum(obs) + 1e-4
  ob <- ob / sum(ob)
  expect_equal(o$prediction, p, tolerance = 1e-14)
  expect_equal(o$observed, ob, tolerance = 1e-14)
  expect_equal(o$nll, 35 * sum(ob * log(ob / p)), tolerance = 1e-13)
  a <- composition_projection(c(1, 1), diag(2), c(.6, .4),
                              add_to = 0, sample_size = 100)
  expect_equal(a$nll, 2.0135513550688864, tolerance = 1e-13)
  b <- composition_projection(c(1, 1), diag(2), c(1, 0), add_to = 0)
  expect_equal(b$nll, log(2), tolerance = 1e-13)
  p2 <- composition_projection(x, k[, 3:1], rev(obs), add_to = 1e-4,
                               sample_size = 20, min_sample_size = 50, lambda = .7)
  expect_equal(p2$prediction, rev(o$prediction), tolerance = 1e-14)
  expect_equal(p2$nll, o$nll, tolerance = 1e-13)
})

test_that('native conditional index fit agrees with a closed form and R profile', {
  coefficient <- c(10, 15, 20, 25, 30, 35)
  residual <- c(-.5, -.2, -.1, .1, .2, .5)
  obs <- coefficient * exp(.3 + residual)
  sd <- rep(.1, 6)
  o <- fit_index_variance(coefficient, obs, sd)
  expected_sd <- sqrt(mean(residual^2)) - .1
  expect_equal(unname(o$par), c(.3, expected_sd), tolerance = 1e-7)
  expect_lt(o$value, o$initial)
  sd <- seq(.08, .18, length.out = 6)
  prof <- function(extra) {
    q <- weighted.mean(log(obs / coefficient), 1 / (sd + extra)^2)
    sum(.5 * ((log(obs / coefficient) - q) / (sd + extra))^2 + log(sd + extra))
  }
  oracle <- optimize(prof, c(0, 1), tol = 1e-11)
  o <- fit_index_variance(coefficient, obs, sd)
  expect_equal(unname(o$par[2]), oracle$minimum, tolerance = 1e-7)
  expect_equal(o$value, oracle$objective, tolerance = 1e-12)
  # The variance-in-quadrature convention is explicitly a different model.
  expect_gt(abs(o$par[2] - sqrt(mean(residual^2) - mean(sd)^2)), .03)
  bound <- fit_index_variance(coefficient, coefficient * 2, sd,
                              start = c(0, .1), upper = c(.1, 1))
  expect_equal(unname(bound$par[1]), .1)
  noextra <- fit_index_variance(coefficient, coefficient * exp(.3), sd)
  expect_equal(unname(noextra$par), c(.3, 0), tolerance = 1e-10)
})

test_that('new native paths reject unsupported dimensions and controls', {
  expect_snapshot(error = TRUE, hybrid_step(matrix(1, 1, 2), matrix(.1, 1, 2),
    array(1, c(1, 2, 1)), array(1, c(1, 2, 1)), 1, 1, iterations = 0))
  expect_snapshot(error = TRUE, composition_projection(c(1, 1), matrix(0, 2, 2), c(1, 0)))
  expect_snapshot(error = TRUE, fit_index_variance(c(1, 0), c(1, 2), c(.1, .1)))
})

test_that('hybrid smooth cap stays finite for infeasible catch', {
  o <- hybrid_step(matrix(c(10, 5), 1), matrix(.2, 1, 2),
                   array(1, c(1, 2, 1)), array(1, c(1, 2, 1)),
                   1e6, 1)
  expect_gt(o$fishing_rates, 2.9)
  expect_lt(o$retained_catch, 15)
  expect_gt(min(o$survivors), 0)
})
