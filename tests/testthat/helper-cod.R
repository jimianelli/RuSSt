biology_input <- function() {
  list(growth = c(.3, 10, 100, .2, 1, .2, .06, 1e-5, 3, 50, -.2,
                  1, 0, 1, .5, .3, 0, .08, 0),
       selection = c(60, 5, 4, 6, -999, 5, 20, 5, 3, 6, -10, 5,
                     55, 4.5, .3, 0),
       deviations = matrix(0, 50, 3), numbers = matrix(100, 50, 15))
}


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

