# Catch-conditioned historical replay with published assessments as references.
# Run from the RuSSt root after preparing the hake SS3 initial and fit reports.
library(RuSSt)
source("scripts/ss3-report.R")
source("tests/testthat/helper-ss3-fished.R")

root <- ".local/external/pacific-hake-2025"
years <- 1966:2024
ages <- as.character(0:20)
n_ages <- length(ages)
original <- file.path(root, "original")
# Catch targets and empirical weights come from the original input files.
read_numeric <- function(lines, ...) {
  read.table(text = paste(lines, collapse = "\n"), comment.char = "#", ...)
}
control <- readLines(file.path(original, "hake_control.ss"))
number_before_comment <- function(line) as.numeric(sub("#.*", "", line))
f_method <- grep("# F_Method:", control, fixed = TRUE)
stopifnot(length(f_method) == 1L)
f_config <- number_before_comment(control[f_method + 0:2])
stopifnot(identical(f_config, c(3, 1.5, 5)))

data <- readLines(file.path(original, "hake_data.ss"))
# Nsexes=-1 encodes one combined population and a 0.5 female fraction.
config <- c("#_nseas", "#_spawn_month", "#_Nsexes", "#_Nages", "#_N_areas")
stopifnot(identical(
  vapply(
    config,
    function(key) {
      value <- data[grepl(paste0(key, "$"), trimws(data))]
      stopifnot(length(value) == 1L)
      number_before_comment(value)
    },
    numeric(1),
    USE.NAMES = FALSE
  ),
  c(1, 1, -1, 20, 1)
))
catch_start <- match("#_Catch data", data)
catch_end <- which(
  seq_along(data) > catch_start & grepl("^[[:space:]]*-9999[[:space:]]", data)
)[1]
stopifnot(is.finite(catch_start), is.finite(catch_end))
catch_input <- read_numeric(data[seq.int(catch_start, catch_end - 1L)])
catch_input <- catch_input[catch_input[, 1] %in% years, ]
stopifnot(identical(catch_input[, 1], years), all(catch_input[, 2:3] == 1))
observed_catch <- catch_input[, 4]

weights <- readLines(file.path(original, "wtatage.ss"))
stopifnot(number_before_comment(weights[1]) == max(as.integer(ages)))
weights <- read_numeric(weights[-1])
stopifnot(ncol(weights) == 6L + n_ages, all(weights[, 2:5] == 1))
weights <- weights[weights[, 1] != -9999, ]
weight_rows <- function(fleet) {
  rows <- weights[weights[, 6] == fleet, ]
  baseline <- which(rows[, 1] == -1940)
  ix <- match(years, rows[, 1])
  stopifnot(
    length(baseline) == 1L,
    all(years[is.na(ix)] < min(rows[rows[, 1] > 0, 1]))
  )
  ix[is.na(ix)] <- baseline
  unname(as.matrix(rows[ix, 6L + seq_len(n_ages)]))
}
body_weight <- weight_rows(1)
acoustic_weight <- weight_rows(2)
fecundity <- weight_rows(-2)

year_rows <- function(table, select) {
  x <- table[which(select & table$Yr %in% years), ]
  stopifnot(nrow(x) == length(years), !anyDuplicated(x$Yr))
  x <- x[match(years, x$Yr), ]
  stopifnot(all(x$Yr == years), all(x$Seas == 1))
  for (name in intersect(c("Sex", "Area", "Morph", "Platoon"), names(x))) {
    stopifnot(all(x[[name]] == 1))
  }
  x
}
at_age <- function(x) unname(as.matrix(x[, ages]))

read_reference <- function(point) {
  lines <- readLines(file.path(root, point, "Report.sso"), warn = FALSE)
  stopifnot(grepl("#V3.30.26.00;", lines[1], fixed = TRUE))
  section <- function(marker, header) ss3_section(lines, marker, header)
  n <- section("NUMBERS_AT_AGE report:35", "Area Bio_Pattern Sex")
  m <- section("Natural_Mortality report:43", "Area Bio_Pattern Sex")
  z <- section(
    "Report_Z_by_area_morph_platoon_2 With_fishery",
    "Area Bio_Pattern Sex"
  )
  sel <- section("AGE_SELEX report:32", "Factor Fleet Yr")
  f <- section("F_AT_AGE report:39", "Area Fleet Sex")
  ca <- section("CATCH_AT_AGE report:40", "Area Fleet Sex")
  c <- section("CATCH report:15", "Fleet Fleet_Name")
  s <- section("TIME_SERIES report:16  BioSmry_age:_2  Continuous_F", "Area Yr")
  surveys <- section("INDEX_2 report:22 annual", "Fleet Fleet_name")
  acoustic <- surveys[surveys$Fleet == 2L & surveys$Use == 1L, ]
  stopifnot(
    nrow(acoustic) == 15L,
    !anyDuplicated(acoustic$Yr),
    all(acoustic$Yr %in% years),
    all(acoustic$Area == 1L),
    all(acoustic$Seas == 1L),
    all(acoustic$Month == 7L),
    all(acoustic$Time == acoustic$Yr + 0.5)
  )
  beginning <- n[["Beg/Mid"]] == "B"
  historical <- n$Era == "TIME"
  init_age0 <- n[n$Era == "INIT" & beginning, "0"]
  stopifnot(length(init_age0) == 1L, is.finite(init_age0), init_age0 > 0)
  beginning_numbers <- at_age(year_rows(n, beginning & historical))
  mid_numbers <- at_age(year_rows(n, n[["Beg/Mid"]] == "M" & historical))
  catch_row <- year_rows(c, c$Fleet == 1L)
  weights_printed <- at_age(year_rows(
    sel,
    sel$Factor == "bodywt" & sel$Fleet == 1L
  ))
  acoustic_weights_printed <- at_age(year_rows(
    sel,
    sel$Factor == "bodywt" & sel$Fleet == 2L
  ))
  fecundity_printed <- at_age(year_rows(sel, sel$Factor == "Fecund"))
  stopifnot(
    all(catch_row$Mult == 1),
    all(catch_row$dead_bio == catch_row$ret_bio),
    all(abs(catch_row$Obs - observed_catch) <= ss3_print_bound(catch_row$Obs)),
    all(abs(body_weight - weights_printed) <= ss3_print_bound(weights_printed)),
    all(
      abs(acoustic_weight - acoustic_weights_printed) <=
        ss3_print_bound(acoustic_weights_printed)
    ),
    all(
      abs(fecundity - fecundity_printed) <= ss3_print_bound(fecundity_printed)
    )
  )
  list(
    initial_age0 = init_age0,
    numbers = beginning_numbers,
    mid_numbers = mid_numbers,
    m = at_age(year_rows(m, m$Era == "TIME")),
    sel = at_age(year_rows(sel, sel$Factor == "Asel2" & sel$Fleet == 1L)),
    z = at_age(year_rows(z, z$Era == "TIME")),
    f_age = at_age(year_rows(f, f$Era == "TIME" & f$Fleet == 1L)),
    f = catch_row$F,
    catch_numbers = at_age(year_rows(
      ca,
      ca$Era == "TIME" & ca$Fleet == 1L & ca$Type == "dead"
    )),
    catch_biomass = catch_row$ret_bio,
    spawning = year_rows(s, s$Era == "TIME")$SpawnBio,
    acoustic_selectivity = at_age(year_rows(
      sel,
      sel$Factor == "Asel2" & sel$Fleet == 2L
    )),
    acoustic_rows = match(acoustic$Yr, years),
    acoustic_biomass = acoustic$Vuln_bio
  )
}

# Native F and survivor calculation. Reported selectivity, M and recruitment
# are inputs. Only the 1966 beginning state is seeded from SS3.
replay <- function(
  ref,
  max_f = f_config[2],
  iterations = f_config[3],
  spawn_before_settlement = TRUE
) {
  by_age <- matrix(0, length(years), n_ages)
  native <- list(
    mid_numbers = by_age,
    z = by_age,
    f_age = by_age,
    f = numeric(length(years)),
    catch_numbers = by_age,
    catch_biomass = numeric(length(years)),
    spawning = numeric(length(years)),
    next_numbers = by_age
  )
  state <- ref$numbers[1, ]
  for (i in seq_along(years)) {
    # At January spawning, age-0 recruits have not settled yet. In the
    # first model year only, the initialized age-0 cohort is still present
    # before it is replaced by 1966 recruitment. Encode that one substitution
    # as a coefficient because hybrid_step accepts one numbers matrix.
    spawn_weight <- 0.5 * fecundity[i, ]
    if (spawn_before_settlement) {
      spawn_weight[1] <- if (i == 1L) {
        spawn_weight[1] * ref$initial_age0 / state[1]
      } else {
        0
      }
    }
    number_next <- if (i < length(years)) ref$numbers[i + 1L, 1] else 0
    mortality <- ref$m[i, ]
    selection <- ref$sel[i, ]
    output <- hybrid_step(
      matrix(state, 1L),
      matrix(mortality, 1L),
      array(selection * body_weight[i, ], c(1L, n_ages, 1L)),
      array(selection, c(1L, n_ages, 1L)),
      observed_catch[i],
      number_next,
      max_f = max_f,
      iterations = iterations,
      spawning_weights = matrix(spawn_weight, 1L)
    )
    f_age <- output$fishing_rates * selection
    z <- mortality + f_age
    survivors <- state * exp(-z)
    next_numbers <- c(number_next, head(survivors, -1L))
    next_numbers[n_ages] <- next_numbers[n_ages] + survivors[n_ages]
    catch_numbers <- state * f_age * (-expm1(-z)) / z
    close <- function(x, y) max(abs(x - y) / pmax(1, abs(y))) < 1e-12
    stopifnot(
      close(output$total_mortality, z),
      close(output$survivors, survivors),
      close(output$catch_numbers, catch_numbers),
      close(output$next_numbers, next_numbers),
      close(output$retained_catch, sum(catch_numbers * body_weight[i, ])),
      close(output$spawning_output, sum(state * spawn_weight))
    )

    native$mid_numbers[i, ] <- state * exp(-output$total_mortality / 2)
    native$z[i, ] <- output$total_mortality
    native$f_age[i, ] <- f_age
    native$f[i] <- output$fishing_rates
    native$catch_numbers[i, ] <- output$catch_numbers
    native$catch_biomass[i] <- output$retained_catch
    native$spawning[i] <- output$spawning_output
    native$next_numbers[i, ] <- output$next_numbers
    state <- as.numeric(output$next_numbers)
  }
  native
}

summary_row <- function(point, metric, actual, expected, tolerance = 3e-5) {
  stopifnot(
    length(actual) == length(expected),
    all(is.finite(actual)),
    all(is.finite(expected))
  )
  error <- abs(actual - expected)
  scaled <- error / pmax(1, abs(expected))
  data.frame(
    point,
    metric,
    values = length(actual),
    max_absolute = max(error),
    max_scaled = max(scaled),
    scaled_tolerance = tolerance,
    failures = sum(scaled > tolerance)
  )
}

compare <- function(point) {
  ref <- read_reference(point)
  native <- replay(ref)
  metrics <- c(
    "mid_numbers",
    "z",
    "f_age",
    "f",
    "catch_numbers",
    "catch_biomass",
    "spawning"
  )
  rows <- lapply(metrics, function(metric) {
    summary_row(point, metric, native[[metric]], ref[[metric]])
  })
  # Age zero is supplied recruitment. Only compare model-predicted age 1–20+
  # in the 58 transitions with historical next-year reference states.
  rows[[length(rows) + 1L]] <- summary_row(
    point,
    "next_numbers_ages_1_20",
    native$next_numbers[-length(years), -1],
    ref$numbers[-1, -1]
  )
  # Project the native midyear state through the fixed acoustic
  # selectivity and empirical survey weights in R before multiplying by q.
  i <- ref$acoustic_rows
  acoustic_biomass <- rowSums(
    native$mid_numbers[i, ] *
      ref$acoustic_selectivity[i, ] *
      acoustic_weight[i, ]
  )
  rows[[length(rows) + 1L]] <- summary_row(
    point,
    "acoustic_pre_q_biomass",
    acoustic_biomass,
    ref$acoustic_biomass
  )
  checks <- do.call(rbind, rows)
  stopifnot(all(checks$failures == 0L))

  wrong <- list(
    missing_tuning = replay(ref, iterations = 1L)$f,
    wrong_f_cap = replay(ref, max_f = 0.05)$f,
    spawning_after_age0_settlement = replay(
      ref,
      spawn_before_settlement = FALSE
    )$spawning
  )
  targets <- list(ref$f, ref$f, ref$spawning)
  controls <- do.call(
    rbind,
    Map(
      function(metric, pred, target) {
        summary_row(point, metric, pred, target)
      },
      names(wrong),
      wrong,
      targets
    )
  )
  stopifnot(all(controls$failures > 0L))
  trajectory <- data.frame(
    point,
    year = years,
    native_f = native$f,
    ss3_f = ref$f,
    observed_catch,
    native_catch = native$catch_biomass,
    ss3_catch = ref$catch_biomass,
    native_spawning = native$spawning,
    ss3_spawning = ref$spawning
  )
  list(checks = checks, controls = controls, trajectory = trajectory)
}

reports <- lapply(c("initial", "fit"), compare)
for (part in names(reports[[1]])) {
  table <- do.call(rbind, lapply(reports, `[[`, part))
  write.csv(
    table,
    file.path(root, paste0("hybrid-", part, ".csv")),
    row.names = FALSE
  )
}
print(do.call(rbind, lapply(reports, `[[`, "checks")), row.names = FALSE)
cat(
  "PASS: conditional native hybrid-F replay, including independent R algebra and mismatch controls.\n"
)
