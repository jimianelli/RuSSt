ss3_tenyear_data <- function() {
  d <- ss3_fished_data()
  # Eleven actual years provide next-start N for ten replay years; no forecast.
  d$F <- c(0.05, 0.15, 0.3, 0.12, 0.45, 0.08, 0.25, 0.35, 0.18, 0.4, 0.11)
  d$catch_obs <- d$index_obs <- rep(1000, 11)
  d$log_sd <- c(0.2, 0.2)
  d
}

ss3_tenyear_metrics <- function(o, d) {
  do.call(
    rbind,
    lapply(seq_len(10), function(k) {
      # Reuse the same explicitly-labelled metrics for every actual fishing year.
      slice <- lapply(o, function(x) {
        if (is.matrix(x)) {
          x[k:min(k + 1, nrow(x)), , drop = FALSE]
        } else if (length(x) == length(d$F)) {
          x[k]
        } else {
          x
        }
      })
      out <- ss3_fished_metrics(slice, d)
      out$year <- out$year + k - 1L
      out
    })
  )
}
