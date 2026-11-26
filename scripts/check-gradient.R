library(RuSSt)
x <- synthetic_example()
rows <- list()
k <- 0L
for (epsilon in c(0, 25, 1e5)) {
  for (mode in c("lognormal", "ss3")) {
    d <- x$data
    d$index_epsilon <- epsilon
    for (parameters in list(
      log(c(1000, .4)),
      log(c(713, .63)),
      log(c(1400, .2))
    )) {
      analytic <- annual_gradient(parameters, d, mode)
      for (h in c(1e-3, 1e-4, 3e-5, 1e-5, 1e-6)) {
        centered <- vapply(
          1:2,
          function(j) {
            v <- numeric(2)
            v[j] <- h
            (annual_model(parameters + v, d, mode)$objective -
              annual_model(parameters - v, d, mode)$objective) /
              (2 * h)
          },
          numeric(1)
        )
        k <- k + 1L
        rows[[k]] <- data.frame(
          mode = mode,
          epsilon = epsilon,
          log_r = parameters[1],
          log_q = parameters[2],
          h = h,
          native_r = analytic[1],
          native_q = analytic[2],
          centered_r = centered[1],
          centered_q = centered[2],
          scaled_error = max(abs(centered - analytic) / (1 + abs(analytic)))
        )
      }
    }
  }
}
result <- do.call(rbind, rows)
utils::write.csv(result, ".local/gradient-difference.csv", row.names = FALSE)
summary <- aggregate(scaled_error ~ h, result, max)
print(summary, row.names = FALSE, digits = 10)
# 1e-3 is retained as a coarse-step diagnostic; checked steps are <=1e-4.
stopifnot(all(result$scaled_error[result$h <= 1e-4] < 2e-6))
cat(
  "Analytic Rust/R and centered differences only; no executable SS3 gradient parity.\n"
)
