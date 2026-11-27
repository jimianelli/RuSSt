ss3_recruitment_data <- function() {
  d <- ss3_bh_data()
  d$F <- .5 * rep(c(.05, .15, .30, .12, .45, .08, .25, .35, .18, .40), 10)
  d$catch_obs <- d$index_obs <- rep(1000, 100)
  d$recruitment_deviations <- rep(c(-.4, .2, .6, -.1, -.3), 20)
  years <- 2000:2099
  d$recruitment_bias <- pmax(
    0,
    pmin(1, (years - 2000) / 10, (2099 - years) / 10)
  ) *
    .8
  d$sigma_R <- .6
  d
}

reference_recruitment <- function(d, parameters) {
  r0 <- exp(parameters[1])
  q <- exp(parameters[2])
  a <- length(d$weight)
  y <- length(d$F)
  n <- matrix(0, y + 1, a)
  n[1, ] <- r0 * exp(-d$M * (0:(a - 1)))
  n[1, a] <- n[1, a] / (1 - exp(-d$M))
  b0 <- sum(n[1, ] * exp(-d$timing * d$M) * d$weight * d$maturity)
  spawning <- index <- catch <- expected <- produced <- numeric(y)
  ca <- end <- matrix(0, y, a)
  alpha <- 4 * d$steepness * r0 / (b0 * (1 - d$steepness))
  beta <- (5 * d$steepness - 1) / (b0 * (1 - d$steepness))
  for (k in seq_len(y)) {
    z <- d$M + d$F[k] * d$selectivity
    ca[k, ] <- n[k, ] * d$F[k] * d$selectivity / z * (1 - exp(-z))
    catch[k] <- sum(ca[k, ] * d$weight)
    timed <- n[k, ] * exp(-d$timing * z) * d$weight
    survey_timing <- if (is.null(d$index_timing)) d$timing else d$index_timing
    survey_selectivity <- if (is.null(d$index_selectivity)) {
      d$selectivity
    } else {
      d$index_selectivity
    }
    survey <- n[k, ] * exp(-survey_timing * z) * d$weight
    index[k] <- q * (sum(survey * survey_selectivity) + d$index_epsilon)
    spawning[k] <- sum(timed * d$maturity)
    s <- spawning[k] + d$spawning_epsilon
    expected[k] <- alpha * s / (1 + beta * s)
    produced[k] <- expected[k] *
      exp(d$recruitment_deviations[k]) /
      exp(d$recruitment_bias[k] * d$sigma_R^2 / 2)
    end[k, ] <- n[k, ] * exp(-z)
    n[k + 1, ] <- c(produced[k], end[k, -a])
    n[k + 1, a] <- n[k + 1, a] + end[k, a]
  }
  list(
    numbers = n,
    catch_age = ca,
    end_numbers = end,
    catch = catch,
    index = index,
    spawning = spawning,
    recruitment = n[, 1],
    recruitment_expected = expected,
    recruitment_produced = produced,
    unfished_spawning = b0,
    recruitment_nll = sum(d$recruitment_deviations^2) /
      (2 * d$sigma_R^2) +
      sum(d$recruitment_bias) * log(d$sigma_R)
  )
}

recruitment_metrics <- function(o) {
  row <- function(metric, value, age = NA_integer_, year = 2000:2099) {
    data.frame(metric = metric, year = year, age = age, value = value)
  }
  rbind(
    row(
      "start_numbers",
      as.vector(t(o$numbers[1:100, ])),
      rep(0:40, 100),
      rep(2000:2099, each = 41)
    ),
    row(
      "catch_age",
      as.vector(t(o$catch_age)),
      rep(0:40, 100),
      rep(2000:2099, each = 41)
    ),
    row("catch", o$catch),
    row("index", o$index),
    row("spawning", o$spawning),
    row("settled", o$recruitment[1:100]),
    row("expected", o$recruitment_expected),
    row("produced", o$recruitment_produced),
    row("catch_loss", o$catch_nll),
    row("index_loss", o$index_nll),
    row("recruitment_loss", o$recruitment_nll, year = 0L)
  )
}

ss3_recruitment_fit_data <- function(
  file = system.file(
    "extdata",
    "ss3-recruitment-fit",
    "data.ss",
    package = "RuSSt"
  )
) {
  d <- ss3_recruitment_data()
  text <- readLines(file)
  table <- function(header) {
    i <- which(startsWith(text, header))
    stopifnot(length(i) == 1L)
    j <- which(startsWith(text, "-9999") & seq_along(text) > i)[1]
    x <- read.table(
      text = paste(text[seq.int(i + 1L, j - 1L)], collapse = "\n")
    )
    stopifnot(nrow(x) == 100L, all(x[[1]] == 2000:2099), all(x[[5]] == .2))
    x[[4]]
  }
  d$catch_obs <- table("#_year\tseason\tfleet\tcatch\tcatch_se")
  d$index_obs <- table("#_year\tseas\tindex\tobs\tse_log")
  d$recruitment_deviations[] <- 0
  d
}
