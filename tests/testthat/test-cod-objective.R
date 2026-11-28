objective_input <- function() {
  x <- biology_input()
  sr <- c(log(1000), 1, .5, 0, 0, -.4)
  dev <- rep(0, 99)
  dev[1] <- .4
  p <- c(x$growth, sr, .1, 0, .1, x$selection, rep(0, 64), dev)
  error <- matrix(0, 15, 13)
  error[cbind(1:15, pmin(1:15, 13))] <- 1
  soft <- cbind(c(10, -10, -10, -10, -10, -10, 10, -10,
                   -10, -10, -10, -10, 10, -10, 1e-6, -.99),
                c(80, 10, 10, 10, 10, 10, 80, 10, 10, 10, 10, 10, 80, 10, 10, .99), 0)
  soft[c(1, 3, 7, 9, 13, 14), 3] <- 1
  packet <- c(1, 1, 1, rep(1, 50), rep(.2, 50), 20, .2,
    0, 500, .1, 0, 0, 10, rep(1 / 24, 24),
    0, 1, 20, 0, 2, 120, rep(1 / 13, 13), t(error), t(error), t(soft))
  m <- structure(list(start = p, phase = rep(1, 207), lower = rep(-1000, 207),
    upper = rep(1000, 207), packet = packet, counts = c(1, 1, 1),
    controls = c(.1, 1967.1, 1983.5, 2024.4, 2025.6, .9449, 0, 0, 0)), class = 'russt_cod')
  list(model = m, error = error, soft = soft)
}

test_that('the integrated native objective agrees with independent R component equations', {
  x <- objective_input()
  m <- x$model
  out <- cod_objective(m)
  pop <- cod_predict(m)
  expected_catch <- sum(.5 * ((log(1.1) - log(pop$retained_catch + .1)) / .2)^2)
  expected_eq <- .5 * ((log(1.1 * 20) - log(pop$diagnostics['initial_catch'] + 2)) / .2)^2
  coefficient <- sum(pop$numbers[1, ] * exp(-pop$total_mortality[1, ] / 2) *
                       pop$biology$age_selection[, 2, 1]) + 1e-6
  expected_index <- .5 * ((log(500) - log(coefficient)) / .2)^2 + log(.2)
  expect_equal(unname(out$components[c('catch', 'equilibrium_catch', 'index')]),
               unname(c(expected_catch, expected_eq, expected_index)), tolerance = 1e-11)
  projection <- function(raw) {
    p <- (raw / sum(raw) + 1e-6) / (1 + length(raw) * 1e-6)
    p
  }
  alk <- t(pop$biology$age_length_key[, , 2, 1])
  sel <- pop$biology$length_selection[, 1, 1]
  z <- pop$total_mortality[1, ]
  abundance <- pop$numbers[1, ] * (1 - exp(-z)) / z
  selected <- as.vector(abundance %*% alk) * sel
  group <- pmax(1, findInterval(c(.001, seq(.5, 119.5, 1)), seq(4.5, 119.5, 5)))
  length_pred <- projection(vapply(1:24, function(j) sum(selected[group == j]), numeric(1)))
  age_abundance <- pop$numbers[1, ] * exp(-z / 2)
  age_sel <- rowSums(sweep(alk[, 3:121], 2, pop$biology$length_selection[3:121, 2, 1], '*'))
  age_pred <- projection(as.vector((age_abundance * age_sel) %*% x$error))
  expected_length <- 10 * sum((1 / 24) * log((1 / 24) / length_pred))
  expected_age <- 20 * sum((1 / 13) * log((1 / 13) / age_pred))
  expect_equal(out$length_prediction[1, ], length_pred, tolerance = 1e-13)
  expect_equal(out$age_prediction[1, ], age_pred, tolerance = 1e-13)
  expect_equal(unname(out$components[c('length', 'age')]),
               c(expected_length, expected_age), tolerance = 1e-12)
  expect_equal(unname(out$components['parameter_deviations']), .5 * .4^2)
  expect_equal(unname(out$components['initial_regime']), .5 * (-.4 * (1 / .3 - .5) / .5)^2)
  expect_equal(out$value, sum(out$components[1:11]), tolerance = 1e-12)
  m$controls[9] <- 1
  softened <- cod_objective(m)
  j <- which(x$soft[, 3] > 0)
  s <- m$start[29:44]
  expected <- -.001 * sum(log(4 * (s[j] - x$soft[j, 1] + .0001) *
                              (x$soft[j, 2] - s[j] + .0001) / (x$soft[j, 2] - x$soft[j, 1])^2))
  expect_equal(unname(softened$components['soft_bounds']), expected, tolerance = 1e-13)
  expect_equal(softened$value - out$value, expected, tolerance = 1e-10)
})

test_that('the original main recruitment constraint is guarded', {
  m <- objective_input()$model
  p <- m$start
  p[59] <- .1
  expect_snapshot(error = TRUE, cod_objective(m, p))
})
