ss3_age_pipeline_specs <- function() {
  base <- list(bias = 0, sd = .001, add = 0, mult = 1, min_n = 1, lambda = 1)
  error <- modifyList(base, list(bias = .25, sd = 1.2))
  add <- modifyList(error, list(add = .02))
  scale <- modifyList(add, list(mult = .6))
  floor <- modifyList(scale, list(min_n = 75))
  list(
    bins = base,
    error = error,
    add = add,
    n_scale = scale,
    n_floor = floor,
    lambda = modifyList(floor, list(lambda = 2.5))
  )
}

age_pipeline_input <- function(spec) {
  means <- (0:40) + .5 + spec$bias
  # Independent evaluation of the normal-CDF approximation used by ADMB 13.2.
  # Numerical coefficients/source convention, not an ADMB runtime dependency.
  z <- outer(1:40, means, "-") / spec$sd
  t <- 1 / (1 + .2316419 * abs(z))
  polynomial <- Reduce(
    `+`,
    lapply(seq_len(5), function(k) {
      c(.319381530, -.356563782, 1.781477937, -1.821255978, 1.330274429)[k] *
        t^k
    })
  )
  tail <- .3989422804 * exp(-z^2 / 2) * polynomial
  cumulative <- ifelse(z >= 0, 1 - tail, tail)
  error <- rbind(
    cumulative[1, ],
    cumulative[-1, , drop = FALSE] - cumulative[-40, , drop = FALSE],
    1 - cumulative[40, ]
  )
  list(
    observed = c(.1, .2, .4, .3),
    age_error = error,
    bin_starts = c(1, 3, 6, 10),
    input_n = 100,
    add_to_comp = spec$add,
    n_multiplier = spec$mult,
    min_n = spec$min_n,
    lambda = spec$lambda
  )
}

reference_age_pipeline <- function(
  observed,
  true_numbers,
  age_error,
  bin_starts,
  input_n,
  add_to_comp = 0,
  n_multiplier = 1,
  min_n = 1,
  lambda = 1
) {
  groups <- pmax(1, findInterval(0:(nrow(age_error) - 1), bin_starts))
  p <- as.vector(rowsum(age_error %*% true_numbers, groups))
  p <- p / (sum(p) + 1e-15)
  p <- p + add_to_comp
  p <- p / (sum(p) + 1e-15)
  o <- observed / sum(observed) + add_to_comp
  o <- o / sum(o)
  n <- max(input_n * n_multiplier, min_n)
  terms <- n * o * log(o / p)
  list(
    observed = o,
    predicted = p,
    terms = terms,
    effective_n = n,
    nll = sum(terms),
    weighted_nll = lambda * sum(terms),
    binned_error = rowsum(age_error, groups)
  )
}

age_pipeline_metrics <- function(x, bin_starts, objective) {
  row <- function(metric, value, age = NA_integer_) {
    data.frame(metric = metric, year = 2000L, age = age, value = value)
  }
  key <- do.call(
    rbind,
    lapply(seq_len(ncol(x$binned_error)), function(k) {
      row(paste0("key_true_age_", k - 1L), x$binned_error[, k], bin_starts)
    })
  )
  rbind(
    key,
    row("observed", x$observed, bin_starts),
    row("predicted", x$predicted, bin_starts),
    row("terms", x$terms, bin_starts),
    row("adjusted_n", x$effective_n),
    row("unweighted", x$nll),
    row("weighted", x$weighted_nll),
    row("objective", objective + x$weighted_nll)
  )
}
