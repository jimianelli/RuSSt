test_that("analytic native log-R/log-q gradients match independent R and centered differences", {
  d <- synthetic_example()$data
  for (epsilon in c(0, 25, 1e5)) {
    for (mode in c("lognormal", "ss3")) {
      d$index_epsilon <- epsilon
      for (parameters in list(
        log(c(1000, .4)),
        log(c(713, .63)),
        log(c(1400, .2))
      )) {
        native <- annual_gradient(parameters, d, mode)
        ref <- reference_annual(d, exp(parameters))
        rc <- log(d$catch_obs / ref$catch)
        slope <- rep(1, length(rc))
        if (mode == "ss3") {
          rc <- log(1.1 * d$catch_obs / (ref$catch + .1 * d$catch_obs))
          slope <- ref$catch / (ref$catch + .1 * d$catch_obs)
        }
        ci <- -rc / d$log_sd[1]^2 * slope
        ii <- -log(d$index_obs / ref$index) / d$log_sd[2]^2
        expected <- c(
          sum(ci + ii * (1 - exp(parameters[2]) * epsilon / ref$index)),
          sum(ii)
        )
        expect_equal(unname(native), expected, tolerance = 1e-11)
        for (h in c(1e-4, 3e-5, 1e-5, 1e-6)) {
          centered <- vapply(
            1:2,
            function(k) {
              offset <- rep(0, 2)
              offset[k] <- h
              (annual_model(parameters + offset, d, mode)$objective -
                annual_model(parameters - offset, d, mode)$objective) /
                (2 * h)
            },
            numeric(1)
          )
          expect_lt(max(abs(centered - native) / (1 + abs(native))), 2e-6)
        }
      }
    }
  }
})
