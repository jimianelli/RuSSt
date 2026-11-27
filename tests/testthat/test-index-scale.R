test_that("conditional q objective and gradient agree with independent R", {
  b <- c(10, 20, 15, 30, 8, 16)
  o <- c(4, 5, 8, 9, 2, 7)
  g <- c(1L, 2L, 1L, 2L, 1L, 2L)
  sd <- c(.1, .2, .3, .15, .25, .2)
  w <- c(1, 2, .5, 1, .7, 1.3)
  p <- c(-1, -.7)
  for (mode in c("lognormal", "ss3")) {
    x <- index_scale(p, b, o, sd, g, w, mode)
    pred <- b * exp(p[g])
    res <- log(o) - log(pred)
    terms <- w * (.5 * (res / sd)^2 + if (mode == "ss3") log(sd) else 0)
    grad <- as.numeric(tapply(-w * res / sd^2, g, sum))
    expect_equal(x$prediction, pred, tolerance = 1e-13)
    expect_equal(x$terms, terms, tolerance = 1e-13)
    expect_equal(x$gradient, grad, tolerance = 1e-13)
    expect_equal(x$objective, sum(terms), tolerance = 1e-13)
    fd <- vapply(
      1:2,
      function(k) {
        a <- z <- p
        a[k] <- a[k] + 1e-5
        z[k] <- z[k] - 1e-5
        (index_scale(a, b, o, sd, g, w, mode)$objective -
          index_scale(z, b, o, sd, g, w, mode)$objective) /
          2e-5
      },
      numeric(1)
    )
    expect_equal(x$gradient, fd, tolerance = 1e-8)
    fit <- fit_index_scale(p, b, o, sd, g, w, mode, lower = -3, upper = 1)
    closed <- vapply(
      1:2,
      function(k) {
        weighted.mean(log(o[g == k] / b[g == k]), w[g == k] / sd[g == k]^2)
      },
      numeric(1)
    )
    expect_equal(fit$convergence, 0L)
    expect_equal(fit$start_log_q, p)
    expect_equal(fit$par, closed, tolerance = 1e-8)
    expect_equal(fit$initial, x, tolerance = 0)
    expect_lt(fit$value, x$objective)
  }
})

test_that("conditional fitting honors bounds and scalar observation settings", {
  fit <- fit_index_scale(-.2, c(10, 20), c(1, 2), .2, lower = -.5, upper = 0)
  expect_equal(fit$par, -.5, tolerance = 1e-10)
  expect_equal(fit$initial$prediction, c(10, 20) * exp(-.2), tolerance = 1e-13)
  expect_equal(
    index_scale(-1, c(10, 20), c(3, 6), .2)$terms,
    index_scale(-1, c(10, 20), c(3, 6), rep(.2, 2))$terms
  )
})

test_that("index estimation rejects incomplete or unidentified inputs", {
  expect_snapshot(error = TRUE, index_scale(c(-1, -2), c(10, 20), c(1, 2), .2))
  expect_snapshot(error = TRUE, index_scale(-1, c(10, 20), c(0, 2), .2))
  expect_snapshot(
    error = TRUE,
    index_scale(-1, c(10, 20), c(1, 2), .2, weight = 0)
  )
  expect_snapshot(
    error = TRUE,
    index_scale(-1, c(10, 20), c(1, 2), .2, group = c(1, 1.5))
  )
  expect_snapshot(
    error = TRUE,
    fit_index_scale(-3, c(10, 20), c(1, 2), .2, lower = -2, upper = 0)
  )
})
