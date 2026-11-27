test_that("integrated native halibut dynamics and observations match independent R", {
  x <- halibut_synthetic()
  o <- halibut_objective(x$model)
  for (field in c(
    "numbers",
    "catch_numbers",
    "spawning_biomass",
    "recruitment",
    "index",
    "age_prediction",
    "age_observed",
    "age_nll"
  )) {
    expect_equal(
      o[[field]],
      x$reference[[field]],
      tolerance = 1e-10,
      info = field
    )
  }
  for (y in c(1, 62, 132)) {
    expect_equal(
      o$selectivity[,,, y],
      x$reference$selectivity,
      tolerance = 1e-12
    )
  }
  expect_equal(unname(o$components['B0']), x$reference$B0)
  expect_equal(unname(o$components['index']), x$reference$index_nll)
  expect_equal(rowSums(o$age_prediction), rep(1, 3), tolerance = 1e-12)
  # A real current-year recruitment effect changes fishing and age predictions.
  p <- x$p
  p[441 + 29 + 63] <- .25
  p[596] <- -.25
  perturbed <- halibut_objective(x$model, p)
  expect_equal(perturbed$recruitment[63] / o$recruitment[63], exp(.25))
  older <- x$p
  older[441 + 29 + 58] <- .25
  older[596] <- -.25
  older_cohort <- halibut_objective(x$model, older)
  expect_gt(
    max(abs(older_cohort$age_prediction[2, ] - o$age_prediction[2, ])),
    1e-4
  )
  expect_gt(max(abs(perturbed$numbers[,, 64] - o$numbers[,, 64])), 1)
  expect_snapshot(
    error = TRUE,
    halibut_objective(x$model, replace(x$p, 508, .1))
  )
})

test_that("native year maps apply selection and Q changes only in assigned years", {
  x <- halibut_synthetic()
  base <- halibut_objective(x$model)
  at <- 4 + 132 * 62 * 6 + 132 * 31 + 132 * 5 + 132 + 165
  insert <- function(model, map) {
    model$packet <- append(model$packet, map, after = at)
    model$packet[4] <- 1
    model
  }
  m <- insert(x$model, c(9, 142, 187))
  p <- x$p
  p[188] <- .3
  o <- halibut_objective(m, p)
  expect_equal(o$selectivity[,,, 9], base$selectivity[,,, 9])
  expect_equal(o$selectivity[,,, 11], base$selectivity[,,, 11])
  expect_gt(max(abs(o$selectivity[,, 1, 10] - base$selectivity[,, 1, 10])), .01)
  expect_gt(max(abs(o$numbers[,, 11] - base$numbers[,, 11])), 1e-4)
  m <- insert(x$model, c(0, 28, 30))
  p <- x$p
  p[31] <- .1
  o <- halibut_objective(m, p)
  expect_equal(o$index[1], base$index[1] * exp(.1))
  expect_equal(o$index[-1], base$index[-1])
  expect_equal(o$numbers, base$numbers)
})

test_that("native bounded nonlinear fitting recovers an identifiable population parameter", {
  x <- halibut_synthetic()
  m <- x$model
  m$phase[23] <- 1L
  initial <- x$p
  initial[23] <- log(900)
  f <- fit_halibut(m, initial, maxit = 100, tolerance = 1e-5, threads = 1)
  expect_s3_class(f, "russt_halibut_fit")
  expect_identical(f$n_estimated, 1L)
  expect_identical(f$n_fixed, 605L)
  expect_equal(f$estimates$slot, 23L)
  expect_equal(f$estimates$start, log(900))
  expect_equal(f$estimates$estimate, f$par[23])
  expect_equal(nrow(f$parameter_table), 606L)
  expect_match(
    paste(capture.output(print(f)), collapse = "\n"),
    "Estimated entries: 1"
  )
  expect_identical(f$convergence, 0L)
  expect_lt(f$projected_gradient, 1e-5)
  expect_equal(f$par[23], log(1000), tolerance = 1e-6)
  expect_equal(f$par[-23], initial[-23])
  parallel <- fit_halibut(
    m,
    initial,
    maxit = 100,
    tolerance = 1e-5,
    threads = 2
  )
  expect_equal(parallel$par, f$par, tolerance = 1e-12)
  limited <- fit_halibut(m, initial, maxit = 1, tolerance = 1e-10, threads = 1)
  expect_identical(limited$convergence, 1L)
  m$lower[23] <- log(1100)
  initial[23] <- log(1200)
  bounded <- fit_halibut(m, initial, maxit = 100, threads = 1)
  expect_identical(bounded$convergence, 0L)
  expect_equal(bounded$par[23], log(1100))
  expect_snapshot(error = TRUE, fit_halibut(m, initial, threads = 0))
})

test_that("reverse-mode halibut derivatives agree with independent centered differences", {
  x <- halibut_synthetic()
  p <- x$p
  p[23] <- log(900)
  g <- halibut_gradient(x$model, p)
  expect_equal(g$value, halibut_objective(x$model, p)$value, tolerance = 1e-12)
  expect_gt(g$tape_nodes, 606)
  for (j in c(1, 13, 23, 29, 143, 145, 188, 470, 520)) {
    direction <- numeric(606)
    direction[j] <- 1
    if (j %in% 508:596) {
      direction[596] <- -1
    }
    ad <- sum(g$gradient * direction)
    for (h in c(1e-4, 1e-5)) {
      numeric <- (halibut_objective(x$model, p + h * direction)$value -
        halibut_objective(x$model, p - h * direction)$value) /
        (2 * h)
      expect_equal(ad, numeric, tolerance = 2e-5, info = paste(j, h))
    }
  }
  args <- x$reference_args
  wronglag <- do.call(halibut_reference, c(args, list(recruitment_lag = TRUE)))
  wrongscale <- do.call(halibut_reference, c(args, list(reference_scale = 1.1)))
  expect_gt(max(abs(wronglag$recruitment - x$reference$recruitment)), .01)
  expect_gt(max(abs(wrongscale$recruitment - x$reference$recruitment)), 1)
})
