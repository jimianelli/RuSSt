library(RuSSt)
lines <- readLines(".local/ss3/Simple/Report.sso", warn = FALSE)
pos <- match("NUMBERS_AT_AGE report:35", lines)
stopifnot(!is.na(pos))
row <- strsplit(trimws(lines[pos + 2L]), "[[:space:]]+")[[1]]
stopifnot(row[3] == "1", row[11] == "B", row[12] == "VIRG")
n <- as.numeric(row[-seq_len(12)])
expected <- read.csv("inst/extdata/ss3-virgin.csv")
stopifnot(length(n) == 41L, identical(n, expected$numbers))
d <- list(
  M = 0.1,
  timing = 0,
  F = 0.1,
  weight = rep(1, 41),
  maturity = rep(1, 41),
  selectivity = rep(1, 41),
  catch_obs = 1,
  index_obs = 1,
  log_sd = c(0.1, 0.2)
)
actual <- annual_model(c(8.81206 + log(0.5), 0), d)$numbers[1, ]
error <- max(abs(actual / n - 1))
stopifnot(error < 5e-6)
cat("SS3 virgin equilibrium: 41 ages; max relative difference =", error, "\n")
cat(
  "Initialization comparison only; annual SS3 dynamics/objective parity untested.\n"
)
