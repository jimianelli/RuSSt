library(RuSSt)
source("scripts/ss3-report.R")
source("tests/testthat/helper-ss3-fished.R")
root <- ".local/external/iphc-2019-cw-long"
run <- file.path(root, "run-v3.30.26")
stopifnot(any(grepl(
  "Run has completed",
  readLines(file.path(run, "run.log")),
  fixed = TRUE
)))
r <- readLines(file.path(run, "Report.sso"), warn = FALSE)
stopifnot(grepl("#V3.30.26.00;", r[1], fixed = TRUE))
section <- function(marker, header) ss3_section(r, marker, header)
n <- section("NUMBERS_AT_AGE report:35", "Area Bio_Pattern Sex")
m <- section("Natural_Mortality report:43", "Area Bio_Pattern Sex")
z <- section(
  "Report_Z_by_area_morph_platoon_2 With_fishery",
  "Area Bio_Pattern Sex"
)
a <- section("AGE_SELEX report:32", "Factor Fleet Yr")
c <- section("CATCH_AT_AGE report:40", "Area Fleet Sex")
stopifnot(
  all(n$Area == 1),
  all(n$Sex %in% 1:2),
  all(n$Seas == 1),
  all(n$Platoon == 1),
  all(c$Type == "dead"),
  identical(sort(unique(c$Fleet)), 1:5)
)
ages <- as.character(0:30)
state <- function(table, year, begin = FALSE) {
  x <- table[table$Yr == year & table$Sex %in% 1:2 & table$Era == "TIME", ]
  if (begin) {
    x <- x[x[["Beg/Mid"]] == "B", ]
  }
  x <- x[order(x$Sex), ]
  stopifnot(nrow(x) == 2L, all(x$Sex == 1:2))
  unname(as.matrix(x[, ages]))
}
initial <- state(n, 1888, TRUE)
current <- initial
lower <- pmax(initial - ss3_print_bound(initial), 0)
upper <- initial + ss3_print_bound(initial)
rows <- list()
trajectory <- data.frame(
  year = 1888L,
  sex = 1:2,
  rust = rowSums(initial),
  ss3 = rowSums(initial)
)
add <- function(metric, year, pred, expected, lo, hi) {
  bound <- pmax(abs(pred - lo), abs(hi - pred)) + ss3_print_bound(expected)
  delta <- pred - expected
  rows[[length(rows) + 1L]] <<- data.frame(
    metric,
    year,
    n = length(pred),
    max_absolute = max(abs(delta)),
    max_bound_fraction = max(abs(delta) / bound),
    failures = sum(abs(delta) > bound)
  )
}
reference_step <- function(n, m, h, recruits) {
  total <- apply(h, c(1, 2), sum)
  survivors <- n * exp(-m) * (1 - total)
  nextn <- cbind(recruits, survivors[, -ncol(n), drop = FALSE])
  nextn[, ncol(n)] <- nextn[, ncol(n)] + survivors[, ncol(n)]
  list(
    total_mortality = m - log1p(-total),
    survivors = survivors,
    next_numbers = nextn,
    catch_numbers = sweep(h, c(1, 2), n * exp(-m / 2), "*")
  )
}
last <- NULL
for (year in 1888:2018) {
  natural <- state(m, year)
  h <- array(0, c(2, 31, 5))
  for (fleet in 1:5) {
    x <- a[a$Factor == "Fdead" & a$Yr == year & a$Fleet == fleet, ]
    x <- x[order(x$Sex), ]
    stopifnot(nrow(x) == 2L, all(x$Sex == 1:2))
    h[,, fleet] <- unname(as.matrix(x[, ages]))
  }
  # These are Pope dead harvest fractions, NOT instantaneous F or encounter H.
  hl <- pmax(h - ss3_print_bound(h), 0)
  hu <- h + ss3_print_bound(h)
  total_low <- apply(hl, c(1, 2), sum)
  total_high <- apply(hu, c(1, 2), sum)
  stopifnot(max(total_high) < .8 - 1e-6) # Source's harvest cap/posfun is inactive.
  next_ref <- state(n, year + 1L, TRUE)
  recruits <- next_ref[, 1]
  o <- fleet_step(current, natural, h, recruits, method = "pope")
  independent <- reference_step(current, natural, h, recruits)
  for (field in names(independent)) {
    stopifnot(isTRUE(all.equal(
      o[[field]],
      unname(independent[[field]]),
      tolerance = 1e-12
    )))
  }
  ml <- pmax(natural - ss3_print_bound(natural), 0)
  mu <- natural + ss3_print_bound(natural)
  cl <- sweep(hl, c(1, 2), lower * exp(-mu / 2), "*")
  cu <- sweep(hu, c(1, 2), upper * exp(-ml / 2), "*")
  expected_c <- array(0, c(2, 31, 5))
  for (fleet in 1:5) {
    x <- c[c$Yr == year & c$Fleet == fleet & c$Era == "TIME", ]
    x <- x[order(x$Sex), ]
    stopifnot(nrow(x) == 2L, all(x$Sex == 1:2))
    expected_c[,, fleet] <- unname(as.matrix(x[, ages]))
  }
  add("dead_catch_numbers", year, o$catch_numbers, expected_c, cl, cu)
  add(
    "effective_Z",
    year,
    o$total_mortality,
    state(z, year),
    ml - log1p(-total_low),
    mu - log1p(-total_high)
  )
  sl <- lower * exp(-mu) * (1 - total_high)
  su <- upper * exp(-ml) * (1 - total_low)
  nl <- cbind(
    pmax(0, recruits - ss3_print_bound(recruits)),
    sl[, -31, drop = FALSE]
  )
  nu <- cbind(recruits + ss3_print_bound(recruits), su[, -31, drop = FALSE])
  nl[, 31] <- nl[, 31] + sl[, 31]
  nu[, 31] <- nu[, 31] + su[, 31]
  # Incoming age-0 values are imposed inputs, so exclude them from parity counts.
  add(
    "next_numbers_ages_1_to_30",
    year + 1L,
    o$next_numbers[, -1],
    next_ref[, -1],
    nl[, -1],
    nu[, -1]
  )
  trajectory <- rbind(
    trajectory,
    data.frame(
      year = year + 1L,
      sex = 1:2,
      rust = rowSums(o$next_numbers),
      ss3 = rowSums(next_ref)
    )
  )
  current <- o$next_numbers
  lower <- nl
  upper <- nu
  last <- list(
    numbers = current,
    natural = natural,
    h = h,
    recruits = recruits,
    expected = expected_c,
    catch_bound = pmax(abs(o$catch_numbers - cl), abs(cu - o$catch_numbers)) +
      ss3_print_bound(expected_c)
  )
}
write.csv(trajectory, file.path(root, "trajectory.csv"), row.names = FALSE)
summary <- do.call(rbind, rows)
write.csv(
  summary,
  file.path(root, "component-comparison.csv"),
  row.names = FALSE
)
stopifnot(sum(summary$n) == 56592L, sum(summary$failures) == 0L)
# Isolated 2018 transition controls: wrong method, missing fleet, sex, units, age.
year <- 2018L
base <- state(n, year, TRUE)
h <- last$h
natural <- last$natural
correct <- fleet_step(
  base,
  natural,
  h,
  last$recruits,
  method = "pope"
)$catch_numbers
controls <- list(
  baranov = fleet_step(
    base,
    natural,
    h,
    last$recruits,
    method = "baranov"
  )$catch_numbers
)
wrong <- h
wrong[,, 1] <- 0
controls$missing_fleet <- fleet_step(
  base,
  natural,
  wrong,
  last$recruits,
  method = "pope"
)$catch_numbers
controls$sex_swap <- fleet_step(
  base[2:1, ],
  natural,
  h,
  last$recruits,
  method = "pope"
)$catch_numbers
controls$units_1000 <- fleet_step(
  base * 1000,
  natural,
  h,
  last$recruits,
  method = "pope"
)$catch_numbers
wrong <- h
wrong[, 2:31, ] <- h[, 1:30, ]
wrong[, 1, ] <- 0
controls$age_shift <- fleet_step(
  base,
  natural,
  wrong,
  last$recruits,
  method = "pope"
)$catch_numbers
control_difference <- vapply(
  controls,
  function(x) max(abs(x - correct)),
  numeric(1)
)
control_fraction <- vapply(
  controls,
  function(x) max(abs(x - last$expected) / last$catch_bound),
  numeric(1)
)
stopifnot(all(control_fraction > 1))
write.csv(
  data.frame(
    control = names(control_difference),
    max_absolute_difference = control_difference,
    max_bound_fraction = control_fraction
  ),
  file.path(root, "negative-controls.csv"),
  row.names = FALSE
)
cat(
  "PASS: 56,592 component comparisons over a chained 131-year, two-sex, five-fleet Pope replay.\n"
)
cat(
  "Max propagated print-bound fraction:",
  max(summary$max_bound_fraction),
  "\n"
)
cat(
  "Five mismatch controls pass. Recruitment/rates/biology are imposed; no full assessment-fit parity.\n"
)
