# Replay the historical period from a pinned Pacific hake SS3 report.
library(RuSSt)
source("scripts/ss3-report.R")
source("tests/testthat/helper-ss3-fished.R")

years <- 1966:2024
ages <- as.character(0:20)
case <- Sys.getenv("RUSST_HAKE_DIR", ".local/external/pacific-hake-2025")

read_replay <- function(directory) {
  lines <- readLines(file.path(directory, "Report.sso"), warn = FALSE)
  stopifnot(grepl("#V3.30.26.00;", lines[1], fixed = TRUE))
  section <- function(marker, header) ss3_section(lines, marker, header)
  historical <- function(table) table[table$Era == "TIME", , drop = FALSE]
  extract <- function(table) {
    table <- table[order(table$Yr), , drop = FALSE]
    stopifnot(
      identical(as.integer(table$Yr), years),
      all(table$Area == 1L),
      all(table$Sex == 1L),
      all(table$Seas == 1L)
    )
    data <- unname(as.matrix(table[, ages]))
    stopifnot(all(is.finite(data)), all(data >= 0))
    data
  }

  n <- historical(section("NUMBERS_AT_AGE report:35", "Area Bio_Pattern Sex"))
  m <- historical(section(
    "Natural_Mortality report:43",
    "Area Bio_Pattern Sex"
  ))
  z <- historical(section(
    "Report_Z_by_area_morph_platoon_2 With_fishery",
    "Area Bio_Pattern Sex"
  ))
  f <- historical(section("F_AT_AGE report:39", "Area Fleet Sex"))
  c <- historical(section("CATCH_AT_AGE report:40", "Area Fleet Sex"))
  catch <- section("CATCH report:15", "Fleet Fleet_Name")
  catch <- catch[match(as.character(years), catch$Yr), , drop = FALSE]
  age <- section("AGE_SELEX report:32", "Factor Fleet Yr")
  weight <- age[
    age$Factor == "bodywt" & age$Fleet %in% 1L & age$Yr %in% years,
  ]
  weight <- weight[order(weight$Yr), , drop = FALSE]
  stopifnot(
    all(n$Morph == 1L),
    all(n$Time == n$Yr + ifelse(n[["Beg/Mid"]] == "B", 0, 0.5)),
    all(f$Fleet == 1L),
    all(c$Fleet == 1L),
    all(c$Type == "dead"),
    all(catch$Fleet == 1L),
    all(catch$Exp == catch$ret_bio),
    identical(as.integer(weight$Yr), years)
  )
  list(
    start = extract(n[n[["Beg/Mid"]] == "B", ]),
    mid = extract(n[n[["Beg/Mid"]] == "M", ]),
    M = extract(m),
    F = extract(f),
    Z = extract(z),
    dead_age = extract(c),
    dead_numbers = catch$dead_num,
    retained_biomass = catch$ret_bio,
    weight = unname(as.matrix(weight[, ages]))
  )
}

advance_rust <- function(numbers, mortality, fishing, recruitment) {
  step <- RuSSt::fleet_step(
    matrix(numbers, nrow = 1L),
    matrix(mortality, nrow = 1L),
    array(fishing, dim = c(1L, length(ages), 1L)),
    recruitment
  )
  list(
    next_numbers = as.numeric(step$next_numbers),
    catch = as.numeric(step$catch_numbers),
    Z = as.numeric(step$total_mortality)
  )
}

advance_r <- function(numbers, mortality, fishing, recruitment) {
  z <- mortality + fishing
  survivors <- numbers * exp(-z)
  plus <- length(survivors)
  next_numbers <- c(recruitment, survivors[-plus])
  next_numbers[plus] <- next_numbers[plus] + survivors[plus]
  list(
    next_numbers = next_numbers,
    catch = numbers * fishing * (-expm1(-z) / z),
    Z = z
  )
}

replay <- function(data, advance) {
  count <- length(years)
  start <- mid <- catch <- z <- matrix(NA_real_, count, length(ages))
  numbers <- data$start[1, ]
  for (i in seq_len(count)) {
    recruitment <- if (i < count) data$start[i + 1L, 1L] else 0
    step <- advance(numbers, data$M[i, ], data$F[i, ], recruitment)
    start[i, ] <- numbers
    mid[i, ] <- numbers * exp(-step$Z / 2)
    catch[i, ] <- step$catch
    z[i, ] <- step$Z
    numbers <- step$next_numbers
  }
  list(
    start = start,
    mid = mid,
    dead_age = catch,
    Z = z,
    dead_numbers = rowSums(catch),
    retained_biomass = rowSums(catch * data$weight)
  )
}

bounds <- function(data) {
  bound <- function(x, direction) pmax(x + direction * ss3_print_bound(x), 0)
  z_lower <- bound(data$M, -1) + bound(data$F, -1)
  z_upper <- bound(data$M, 1) + bound(data$F, 1)
  one_side <- function(direction, z) {
    # N and F increase removals, while the integrated exposure decreases with Z.
    start <- mid <- catch <- matrix(NA_real_, length(years), length(ages))
    numbers <- bound(data$start[1L, ], direction)
    fishing <- bound(data$F, direction)
    for (i in seq_along(years)) {
      start[i, ] <- numbers
      mid[i, ] <- numbers * exp(-z[i, ] / 2)
      catch[i, ] <- numbers * fishing[i, ] * (-expm1(-z[i, ]) / z[i, ])
      if (i < length(years)) {
        survivors <- numbers * exp(-z[i, ])
        numbers <- c(
          bound(data$start[i + 1L, 1L], direction),
          head(survivors, -1L)
        )
        numbers[length(ages)] <- numbers[length(ages)] + tail(survivors, 1L)
      }
    }
    list(
      start = start,
      mid = mid,
      dead_age = catch,
      dead_numbers = rowSums(catch),
      retained_biomass = rowSums(catch * bound(data$weight, direction))
    )
  }
  lower <- one_side(-1, z_upper)
  upper <- one_side(1, z_lower)
  lower$Z <- z_lower
  upper$Z <- z_upper
  # First-year and age-zero starting numbers are inputs, so omit them.
  lower$start <- lower$start[-1L, -1L, drop = FALSE]
  upper$start <- upper$start[-1L, -1L, drop = FALSE]
  list(lower = lower, upper = upper)
}

compare_replay <- function(data, fit, print_bounds, nominal = fit) {
  force(nominal)
  data$start <- data$start[-1L, -1L, drop = FALSE]
  fit$start <- fit$start[-1L, -1L, drop = FALSE]
  nominal$start <- nominal$start[-1L, -1L, drop = FALSE]
  do.call(
    rbind,
    lapply(names(fit), function(metric) {
      predicted <- fit[[metric]]
      expected <- data[[metric]]
      lo <- print_bounds$lower[[metric]]
      hi <- print_bounds$upper[[metric]]
      error <- abs(predicted - expected)
      center <- nominal[[metric]]
      tolerance <- pmax(center - lo, hi - center) + ss3_print_bound(expected)
      data.frame(
        metric = metric,
        checked = length(error),
        failures = sum(error > tolerance),
        max_absolute = max(error),
        max_scaled = max(error / pmax(1, abs(expected))),
        max_print_fraction = max(error / tolerance)
      )
    })
  )
}

time_replay <- function(data, repeats = 50L, batches = 5L) {
  median(replicate(batches, {
    before <- proc.time()[["elapsed"]]
    for (i in seq_len(repeats)) {
      replay(data, advance_rust)
    }
    1000 * (proc.time()[["elapsed"]] - before) / repeats
  }))
}

points <- c("initial", "fit")
evidence <- lapply(points, function(point) {
  input <- read_replay(file.path(case, point))
  rust <- replay(input, advance_rust)
  oracle <- replay(input, advance_r)
  oracle_error <- max(vapply(
    names(rust),
    function(name) {
      max(abs(rust[[name]] - oracle[[name]]) / pmax(1, abs(oracle[[name]])))
    },
    numeric(1)
  ))
  stopifnot(oracle_error < 1e-12)
  interval <- bounds(input)
  checks <- compare_replay(input, rust, interval)
  print(data.frame(point, checks), row.names = FALSE, digits = 7)
  stopifnot(all(checks$failures == 0L))

  wrong <- input
  wrong$F <- input$F[c(2:length(years), 1L), ]
  wrong <- compare_replay(input, replay(wrong, advance_rust), interval, rust)
  stopifnot(sum(wrong$failures) > length(years))
  list(
    summary = data.frame(point, checks, oracle_error),
    timing = data.frame(
      point,
      replay_ms = time_replay(input),
      years = length(years)
    ),
    control = data.frame(point, wrong_F_year_failures = sum(wrong$failures)),
    series = data.frame(
      point,
      year = years,
      apical_F = apply(input$F, 1L, max),
      abundance_ss3 = rowSums(input$start[, 3:length(ages)]),
      abundance_rust = rowSums(rust$start[, 3:length(ages)]),
      catch_ss3 = input$retained_biomass,
      catch_rust = rust$retained_biomass
    )
  )
})

for (name in names(evidence[[1L]])) {
  table <- do.call(rbind, lapply(evidence, "[[", name))
  utils::write.csv(
    table,
    file.path(case, paste0("replay-", name, ".csv")),
    row.names = FALSE
  )
}
cat(
  "PASS: both historical, reference-conditioned Rust replays agree at report precision.\n"
)
