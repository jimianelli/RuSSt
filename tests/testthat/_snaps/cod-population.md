# the population guard rejects unsupported recruitment autocorrelation

    Code
      cod_population(x$growth, x$selection, x$deviations, c(log(1000), 0.75, 0.5, 0,
      0.1, 0), rep(0, 64), rep(0, 50), 0)
    Condition
      Error in `cod_population()`:
      ! Native cod population rejected parameters or failed the annual calculation.
