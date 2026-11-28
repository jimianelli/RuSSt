biology_input <- function() {
  list(growth = c(.3, 10, 100, .2, 1, .2, .06, 1e-5, 3, 50, -.2,
                  1, 0, 1, .5, .3, 0, .08, 0),
       selection = c(60, 5, 4, 6, -999, 5, 20, 5, 3, 6, -10, 5,
                     55, 4.5, .3, 0),
       deviations = matrix(0, 50, 3), numbers = matrix(100, 50, 15))
}

