ss3_fished_data <- function() {
  age <- 0:40
  list(
    M = 0.1,
    index_epsilon = 1e-6,
    timing = 0.5,
    F = c(0.3, 0.3),
    weight = 0.2 + 0.1 * age,
    maturity = as.numeric(age >= 3),
    selectivity = as.numeric(age >= 2),
    catch_obs = c(1000, 1000),
    index_obs = c(1000, 1000),
    log_sd = c(0.1, 0.2)
  )
}

ss3_fished_metrics <- function(o, d) {
  age_row <- function(metric, year, value) {
    data.frame(metric = metric, year = year, age = 0:40, value = value)
  }
  scalar <- function(metric, value) {
    data.frame(metric = metric, year = 2000L, age = NA_integer_, value = value)
  }
  rbind(
    age_row("start_numbers", 2000, o$numbers[1, ]),
    age_row("next_start_numbers", 2001, o$numbers[2, ]),
    age_row(
      "mid_numbers",
      2000,
      o$numbers[1, ] * exp(-0.5 * o$total_mortality[1, ])
    ),
    age_row("fishing_mortality", 2000, o$fishing_mortality[1, ]),
    age_row("total_mortality", 2000, o$total_mortality[1, ]),
    age_row("catch_age", 2000, o$catch_age[1, ]),
    scalar("catch_biomass", o$catch[1]),
    scalar("catch_numbers", sum(o$catch_age[1, ])),
    scalar("index", o$index[1]),
    scalar("spawning", o$spawning[1])
  )
}

# SS3's default output is six significant digits. Half one last-place unit,
# plus a tiny floating-point allowance; zero must agree to absolute 1e-12.
ss3_print_bound <- function(value) {
  ifelse(
    value == 0,
    1e-12,
    0.5 * 10^(floor(log10(abs(value))) - 5) + 1e-10 * abs(value)
  )
}

ss3_fished_difference <- function(actual, expected) {
  stopifnot(
    identical(actual$metric, expected$metric),
    all(actual$year == expected$year),
    identical(as.integer(actual$age), as.integer(expected$age))
  )
  delta <- actual$value - expected$value
  data.frame(
    expected[1:3],
    reference = expected$value,
    rust = actual$value,
    difference = delta,
    bound = ss3_print_bound(expected$value),
    relative_error = ifelse(
      expected$value == 0,
      abs(delta),
      abs(delta / expected$value)
    ),
    within_print_bound = abs(delta) <= ss3_print_bound(expected$value)
  )
}
