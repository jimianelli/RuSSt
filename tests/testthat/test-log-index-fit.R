test_that("Rust fitting matches independent penalized normal equations", {
  x <- cbind(1, sin(1:12), cos(1:12), (1:12) / 12)
  b <- seq(5, 16)
  obs <- b * exp(as.vector(x %*% c(.1, -.3, .2, .15)) + .03 * sin((1:12) * 1.7))
  sd <- seq(.1, .3, length.out = 12)
  w <- seq(.5, 1.6, length.out = 12)
  mean <- c(.1, 0, 0, .2)
  precision <- c(0, 2, 3, 1)
  h <- crossprod(x, x * (w / sd^2)) + diag(precision)
  target <- solve(
    h,
    as.vector(crossprod(x, (w / sd^2) * log(obs / b))) + precision * mean
  )
  for (mode in c("lognormal", "ss3")) {
    fit <- fit_log_indices(
      c(0, 0, 0, 0),
      x,
      b,
      obs,
      sd,
      lower = -2,
      upper = 2,
      prior_mean = mean,
      prior_precision = precision,
      weight = w,
      likelihood = mode
    )
    expect_equal(fit$convergence, 0L)
    expect_equal(fit$par, as.vector(target), tolerance = 1e-10)
    expect_equal(fit$hessian, unname(h), tolerance = 1e-12)
    residual <- log(b) + as.vector(x %*% fit$par) - log(obs)
    terms <- w * (.5 * (residual / sd)^2 + if (mode == "ss3") log(sd) else 0)
    penalties <- .5 * precision * (fit$par - mean)^2
    expect_equal(fit$terms, terms, tolerance = 1e-12)
    expect_equal(fit$penalties, penalties, tolerance = 1e-12)
    expect_equal(fit$value, sum(terms) + sum(penalties), tolerance = 1e-12)
    expect_lt(fit$projected_gradient, 1e-7)
    expect_equal(fit$start, rep(0, 4))
    expect_gt(fit$initial_value, fit$value)
    expect_match(fit$solver, "Rust")
  }
})

test_that("native active set handles coupled bounds and different starts", {
  x <- matrix(c(1, 1, 0, 1), 2, 2)
  for (start in list(c(0, 0), c(-1, -1), c(1, 1), c(-1, 1))) {
    fit <- fit_log_indices(
      start,
      x,
      c(1, 1),
      exp(c(0, 2)),
      1,
      lower = -1,
      upper = 1
    )
    expect_equal(fit$convergence, 0L)
    expect_equal(fit$par, c(.5, 1), tolerance = 1e-10)
    expect_lt(fit$projected_gradient, 1e-7)
    expect_equal(fit$gradient, c(0, -.5), tolerance = 1e-10)
  }
  x <- cbind(1, sin(1:12), cos(1:12), (1:12) / 12)
  obs <- exp(as.vector(x %*% c(1, -2, 3, .1)))
  fn <- function(p) {
    sum(.5 * (as.vector(x %*% p) - log(obs))^2) + sum(.5 * (p - .1)^2)
  }
  gr <- function(p) {
    as.vector(crossprod(x, as.vector(x %*% p) - log(obs))) + p - .1
  }
  oracle <- stats::optim(
    rep(0, 4),
    fn,
    gr,
    method = "L-BFGS-B",
    lower = -.5,
    upper = .5,
    control = list(factr = 1e3, pgtol = 1e-10)
  )
  for (start in list(rep(0, 4), rep(-.5, 4), rep(.5, 4), c(-.5, .5, -.5, .5))) {
    f <- fit_log_indices(
      start,
      x,
      rep(1, 12),
      obs,
      1,
      lower = -.5,
      upper = .5,
      prior_mean = .1,
      prior_precision = 1
    )
    expect_equal(f$convergence, 0L)
    expect_equal(f$par, oracle$par, tolerance = 1e-6)
    expect_equal(f$value, oracle$value, tolerance = 1e-10)
  }
})

test_that("gradient, limit status and identification are explicit", {
  x <- matrix(c(1, 1, 0, 1), 2, 2)
  f <- fit_log_indices(
    c(-1, -1),
    x,
    c(1, 1),
    exp(c(0, 2)),
    1,
    lower = -1,
    upper = 1,
    max_iterations = 1
  )
  expect_equal(f$convergence, 1L)
  expect_equal(f$par, c(-1, -1))
  expect_gt(f$projected_gradient, 1)
  fn <- function(p) sum(.5 * (as.vector(x %*% p) - c(0, 2))^2)
  fd <- vapply(
    1:2,
    function(j) {
      u <- v <- f$par
      u[j] <- u[j] + 1e-5
      v[j] <- v[j] - 1e-5
      (fn(u) - fn(v)) / 2e-5
    },
    numeric(1)
  )
  expect_equal(f$gradient, fd, tolerance = 1e-8)
  expect_snapshot(
    error = TRUE,
    fit_log_indices(c(0, 0), matrix(1, 2, 2), c(1, 1), c(1, 2), 1)
  )
  expect_snapshot(
    error = TRUE,
    fit_log_indices(0, matrix(1, 2, 1), c(1, 1), c(1, 2), 0)
  )
  expect_snapshot(
    error = TRUE,
    fit_log_indices(
      -5,
      matrix(1, 2, 1),
      c(1, 1),
      c(1, 2),
      1,
      lower = -1,
      upper = 1
    )
  )
})
