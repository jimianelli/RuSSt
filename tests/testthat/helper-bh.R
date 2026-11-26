ss3_bh_data <- function() {
  d <- ss3_tenyear_data()
  d$recruitment_model <- "beverton_holt"
  d$steepness <- .65
  d$spawning_epsilon <- .1
  d
}

# Independent vectorized transition, with test-only wrong lag/scaling controls.
reference_bh <- function(d, parameters, lag = 1L, reference_scale = 1) {
  r0 <- exp(parameters[1])
  q <- exp(parameters[2])
  a <- length(d$weight)
  y <- length(d$F)
  n <- matrix(0, y + 1, a)
  n[1, ] <- r0 * exp(-d$M * (0:(a - 1)))
  n[1, a] <- n[1, a] / (1 - exp(-d$M))
  b0 <- sum(n[1, ] * exp(-d$timing * d$M) * d$weight * d$maturity)
  spawning <- index <- catch <- produced <- numeric(y)
  ca <- matrix(0, y, a)
  for (k in seq_len(y)) {
    z <- d$M + d$F[k] * d$selectivity
    ca[k, ] <- n[k, ] * d$F[k] * d$selectivity / z * (1 - exp(-z))
    catch[k] <- sum(ca[k, ] * d$weight)
    timed <- n[k, ] * exp(-d$timing * z) * d$weight
    index[k] <- q * (sum(timed * d$selectivity) + d$index_epsilon)
    spawning[k] <- sum(timed * d$maturity)
    # Standard alpha/beta BH parameterization, independent of native expression.
    alpha <- 4 * d$steepness * r0 / (b0 * reference_scale * (1 - d$steepness))
    beta <- (5 * d$steepness - 1) / (b0 * reference_scale * (1 - d$steepness))
    source <- if (k - lag + 1 >= 1) spawning[k - lag + 1] else b0
    s <- source + d$spawning_epsilon
    produced[k] <- alpha * s / (1 + beta * s)
    survivors <- n[k, ] * exp(-z)
    n[k + 1, ] <- c(produced[k], survivors[-a])
    n[k + 1, a] <- n[k + 1, a] + survivors[a]
  }
  list(
    numbers = n,
    catch_age = ca,
    catch = catch,
    index = index,
    spawning = spawning,
    recruitment = n[, 1],
    recruitment_produced = produced,
    unfished_spawning = b0
  )
}

ss3_bh_metrics <- function(o, d) {
  row <- function(metric, year, value, age = NA_integer_) {
    data.frame(metric = metric, year = year, age = age, value = value)
  }
  rbind(
    ss3_tenyear_metrics(o, d),
    row("realized_recruitment", 2000:2010, o$recruitment[1:11], 0L),
    row("produced_recruitment", 2000:2010, o$recruitment_produced, 0L),
    row("unfished_spawning", 1998, o$unfished_spawning),
    row("spawning", 2010, o$spawning[11])
  )
}

ss3_bh_fit_data <- function(
  file = system.file("extdata", "ss3-bh-fit", "data.ss", package = "RuSSt")
) {
  d <- ss3_bh_data()
  text <- readLines(file)
  table <- function(header) {
    i <- which(startsWith(text, header))
    stopifnot(length(i) == 1L)
    j <- which(startsWith(text, "-9999") & seq_along(text) > i)[1]
    x <- utils::read.table(
      text = paste(text[seq.int(i + 1, j - 1)], collapse = "\n")
    )
    stopifnot(nrow(x) == 11L, all(x[[1]] == 2000:2010), all(x[[5]] == .2))
    x[[4]]
  }
  d$catch_obs <- table("#_year\tseason\tfleet\tcatch\tcatch_se")
  d$index_obs <- table("#_year\tseas\tindex\tobs\tse_log")
  d
}
