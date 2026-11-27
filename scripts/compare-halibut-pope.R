library(RuSSt)
source("scripts/ss3-report.R")
source("tests/testthat/helper-ss3-fished.R")
root <- ".local/external/iphc-2019-cw-long"
r <- readLines(file.path(root, "run-v3.30.26/Report.sso"), warn = FALSE)
stopifnot(grepl("#V3.30.26.00;", r[1], fixed = TRUE))
section <- function(marker, header) ss3_section(r, marker, header)
n <- section("NUMBERS_AT_AGE report:35", "Area Bio_Pattern Sex")
z <- section(
  "Report_Z_by_area_morph_platoon_2 With_fishery",
  "Area Bio_Pattern Sex"
)
a <- section("AGE_SELEX report:32", "Factor Fleet Yr")
c <- section("CATCH_AT_AGE report:40", "Area Fleet Sex")
d <- readRDS(file.path(root, "parsed.rds"))$data
w <- r4ss::SS_readwtatage(
  file.path(root, "original/wtatage.ss"),
  verbose = FALSE
)
ages <- as.character(0:30)
state <- function(t, y, begin = FALSE) {
  x <- t[t$Yr == y & t$Era == "TIME", ]
  if (begin) {
    x <- x[x[["Beg/Mid"]] == "B", ]
  }
  x <- x[order(x$Sex), ]
  stopifnot(nrow(x) == 2, all(x$Sex == 1:2))
  unname(as.matrix(x[, ages]))
}
# Negative years are fill-forward defaults; explicit positive years override.
weight <- function(y, f) {
  ans <- matrix(NA_real_, 2, 31)
  for (sex in 1:2) {
    x <- w[w$Fleet == f & w$Sex == sex, ]
    exact <- which(x$Yr == y)
    if (length(exact)) {
      j <- exact
    } else {
      eligible <- which(x$Yr < 0 & -x$Yr <= y)
      stopifnot(length(eligible) > 0)
      j <- eligible[which.max(-x$Yr[eligible])]
    }
    stopifnot(length(j) == 1)
    ans[sex, ] <- as.numeric(x[j, ages])
  }
  ans
}
cap <- function(x) {
  .8 - ifelse(.8 - x >= 1e-6, .8 - x, 1e-6 / (2 - (.8 - x) / 1e-6))
}
rows <- list()
controls <- c(wrong_units = 0, wrong_sex = 0)
for (y in 1888:2018) {
  N <- state(n, y, TRUE)
  M <- matrix(c(.16, .11), 2, 31)
  S <- W <- array(0, c(2, 31, 5))
  for (f in 1:5) {
    x <- a[a$Factor == "Asel2" & a$Yr == y & a$Fleet == f, ]
    x <- x[order(x$Sex), ]
    stopifnot(nrow(x) == 2, all(x$Sex == 1:2))
    S[,, f] <- unname(as.matrix(x[, ages]))
    W[,, f] <- weight(y, f)
  }
  catch <- vapply(
    1:5,
    function(f) sum(d$catch$catch[d$catch$year == y & d$catch$fleet == f]),
    numeric(1)
  )
  nextref <- state(n, y + 1, TRUE)
  recruits <- nextref[, 1]
  o <- pope_step(N, M, S * W, S, catch, recruits)
  # Independent interval propagation for this one year, from printed N/selection.
  nl <- pmax(N - ss3_print_bound(N), 0)
  nu <- N + ss3_print_bound(N)
  sl <- pmax(S - ss3_print_bound(S), 0)
  su <- S + ss3_print_bound(S)
  midlo <- nl * exp(-M / 2)
  midhi <- nu * exp(-M / 2)
  vl <- vapply(1:5, function(f) sum(midlo * sl[,, f] * W[,, f]), numeric(1))
  vu <- vapply(1:5, function(f) sum(midhi * su[,, f] * W[,, f]), numeric(1))
  hl <- cap(catch / (vu + 1e-7))
  hu <- cap(catch / (vl + 1e-7))
  cl <- cu <- S
  for (f in 1:5) {
    cl[,, f] <- midlo * sl[,, f] * hl[f]
    cu[,, f] <- midhi * su[,, f] * hu[f]
  }
  dl <- apply(cl, 1:2, sum)
  du <- apply(cu, 1:2, sum)
  dlcap <- midlo * cap(dl / (midhi + 1e-7))
  ducap <- midhi * cap(du / (midlo + 1e-7))
  svl <- nl * exp(-M) - ducap * exp(-M / 2)
  svu <- nu * exp(-M) - dlcap * exp(-M / 2)
  expected <- array(0, dim(S))
  for (f in 1:5) {
    x <- c[c$Yr == y & c$Fleet == f & c$Era == "TIME", ]
    x <- x[order(x$Sex), ]
    expected[,, f] <- unname(as.matrix(x[, ages]))
  }
  add <- function(metric, pred, ref, lo, hi) {
    bound <- pmax(abs(pred - lo), abs(hi - pred)) + ss3_print_bound(ref)
    rows[[length(rows) + 1]] <<- data.frame(
      year = y,
      metric,
      n = length(pred),
      max_absolute = max(abs(pred - ref)),
      max_bound_fraction = max(abs(pred - ref) / pmax(bound, 1e-14)),
      failures = sum(abs(pred - ref) > bound + 1e-12)
    )
  }
  add("dead_catch_numbers", o$catch_numbers, expected, cl, cu)
  add(
    "effective_Z",
    o$total_mortality,
    state(z, y),
    -log(svu / nl),
    -log(svl / nu)
  )
  nnl <- cbind(recruits, svl[, -31])
  nnu <- cbind(recruits, svu[, -31])
  nnl[, 31] <- nnl[, 31] + svl[, 31]
  nnu[, 31] <- nnu[, 31] + svu[, 31]
  add(
    "next_numbers_ages_1_to_30",
    o$next_numbers[, -1],
    nextref[, -1],
    nnl[, -1],
    nnu[, -1]
  )
  wrong <- pope_step(N, M, S * W, S, catch * 1000, recruits)
  controls[1] <- max(controls[1], max(abs(wrong$catch_numbers - expected)))
  wrong <- pope_step(N, M, (S * W)[2:1, , , drop = FALSE], S, catch, recruits)
  controls[2] <- max(controls[2], max(abs(wrong$catch_numbers - expected)))
}
x <- do.call(rbind, rows)
write.csv(x, file.path(root, "pope-checks.csv"), row.names = FALSE)
print(aggregate(cbind(n, failures) ~ metric, x, sum))
print(aggregate(cbind(max_absolute, max_bound_fraction) ~ metric, x, max))
print(controls)
stopifnot(sum(x$failures) == 0, all(controls > 1))
cat(
  "Catch-conditioned one-year checks; each year resets to printed SS3 N. Recruitment and selection imposed, empirical weights and catches from original files. Not a native full fit.\n"
)
