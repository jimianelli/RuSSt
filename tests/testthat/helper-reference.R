# Deliberately independent, vectorized R oracle; never used by package functions.
reference_annual <- function(d, truth) {
  A <- length(d$weight)
  Y <- length(d$F)
  n <- matrix(0, Y + 1, A)
  n[1, ] <- truth[1] * exp(-d$M * (seq_len(A) - 1))
  n[1, A] <- truth[1] * exp(-d$M * (A - 1)) / (1 - exp(-d$M))
  ca <- matrix(0, Y, A)
  index <- spawn <- numeric(Y)
  for (y in seq_len(Y)) {
    z <- d$M + d$F[y] * d$selectivity
    ca[y, ] <- n[y, ] * (1 - exp(-z)) * (z - d$M) / z
    survivors <- n[y, ] * exp(-z)
    n[y + 1, ] <- c(truth[1], survivors[seq_len(A - 1)])
    n[y + 1, A] <- n[y + 1, A] + survivors[A]
    b <- n[y, ] * exp(-d$timing * z) * d$weight
    index[y] <- truth[2] * sum(b * d$selectivity)
    spawn[y] <- sum(b * d$maturity)
  }
  list(
    numbers = n,
    catch_age = ca,
    catch = as.vector(ca %*% d$weight),
    index = index,
    spawning = spawn
  )
}
