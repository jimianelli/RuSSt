test_that("catch-conditioned Pope transition agrees with independent arithmetic", {
  n <- matrix(c(100, 80, 60, 50, 30, 20), 2)
  m <- matrix(c(.16, .11), 2, 3)
  s <- array(c(.1, .2, .6, .7, 1, 1, .2, .1, .3, .4, .5, .6), c(2, 3, 2))
  wt <- array(seq(.5, 1.6, length.out = 12), dim(s))
  ret <- s * wt
  obs <- c(5, 8)
  fit <- pope_step(n, m, ret, s, obs, c(11, 12))
  mid <- n * exp(-m / 2)
  vb <- vapply(1:2, function(f) sum(mid * ret[,, f]), numeric(1))
  h <- obs / (vb + 1e-7)
  ca <- s
  for (f in 1:2) {
    ca[,, f] <- h[f] * mid * s[,, f]
  }
  d <- apply(ca, 1:2, sum)
  # SS3 stabilizes the aggregate dead fraction separately.
  d <- d / (mid + 1e-7) * mid
  sv <- n * exp(-m) - d * exp(-m / 2)
  nn <- cbind(c(11, 12), sv[, 1], sv[, 2] + sv[, 3])
  expect_equal(fit$harvest_rates, h, tolerance = 1e-12)
  expect_equal(fit$vulnerable_biomass, vb)
  expect_equal(fit$retained_catch, h * vb)
  expect_equal(fit$catch_numbers, ca)
  expect_equal(fit$mortality_removals, d)
  expect_equal(fit$survivors, sv)
  expect_equal(fit$total_mortality, -log(sv / n))
  expect_equal(fit$next_numbers, unname(nn))
  expect_equal(unname(fit$crash_penalty), c(0, 0))
  zero <- pope_step(n, m, ret, s, c(0, 0), c(11, 12))
  expect_equal(zero$survivors, n * exp(-m))
  expect_equal(zero$catch_numbers, array(0, dim(s)))
  expect_error(pope_step(n, m, ret, s, -obs, c(11, 12)), "matching")
  expect_error(pope_step(n, m, ret, s, obs, 1), "matching")
})

test_that("fleet and aggregate caps preserve their distinct SS3 meanings", {
  n <- matrix(100, 1, 2)
  s <- array(1, c(1, 2, 2))
  fit <- pope_step(n, n * 0, s, s, c(1e4, 1e4), 10)
  eps <- 1e-6
  raw <- 0
  pos <- function(x) {
    if (x >= eps) {
      return(x)
    }
    raw <<- raw + .01 * (x - eps)^2
    eps / (2 - x / eps)
  }
  h <- .8 - pos(.8 - 1e4 / (200 + 1e-7))
  # Both fleets independently hit the cap, then combined mortality is capped.
  raw <- raw * 2
  fraction <- .8 - pos(.8 - 2 * h * 100 / (100 + 1e-7))
  raw <- raw + .01 * (.8 - 2 * h * 100 / (100 + 1e-7) - eps)^2
  expect_equal(fit$harvest_rates, rep(h, 2))
  expect_equal(fit$mortality_removals, n * fraction)
  expect_gt(sum(fit$catch_numbers), sum(fit$mortality_removals))
  expect_equal(
    unname(fit$crash_penalty),
    c(raw, (1 + 1000 * raw / (1000 + raw))^2 - 1)
  )
  empty <- pope_step(n * 0, n * 0, s, s, c(0, 0), 10)
  expect_equal(empty$next_numbers, matrix(c(10, 0), 1))
  expect_true(all(is.finite(empty$total_mortality)))
})
