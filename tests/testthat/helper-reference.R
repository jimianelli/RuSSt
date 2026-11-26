# Deliberately independent, vectorized R oracle; never used by package functions.
reference_annual <- function(d, truth) {
  A <- length(d$weight)
  Y <- length(d$F)
  n <- matrix(0, Y + 1, A)
  n[1, ] <- truth[1] * exp(-d$M * (seq_len(A) - 1))
  n[1, A] <- truth[1] * exp(-d$M * (A - 1)) / (1 - exp(-d$M))
  ca <- end_numbers <- fishing <- total <- matrix(0, Y, A)
  index <- spawn <- numeric(Y)
  for (y in seq_len(Y)) {
    fishing[y, ] <- d$F[y] * d$selectivity
    z <- d$M + fishing[y, ]
    total[y, ] <- z
    ca[y, ] <- n[y, ] * (1 - exp(-z)) * (z - d$M) / z
    survivors <- n[y, ] * exp(-z)
    end_numbers[y, ] <- survivors
    n[y + 1, ] <- c(truth[1], survivors[seq_len(A - 1)])
    n[y + 1, A] <- n[y + 1, A] + survivors[A]
    b <- n[y, ] * exp(-d$timing * z) * d$weight
    epsilon <- if (is.null(d$index_epsilon)) 0 else d$index_epsilon
    index[y] <- truth[2] * (sum(b * d$selectivity) + epsilon)
    spawn[y] <- sum(b * d$maturity)
  }
  list(
    numbers = n,
    catch_age = ca,
    end_numbers = end_numbers,
    fishing_mortality = fishing,
    total_mortality = total,
    catch = as.vector(ca %*% d$weight),
    index = index,
    spawning = spawn
  )
}
