test_that("separate survey timing and selectivity match pinned SS3 and R", {
  d <- ss3_survey_data()
  o <- annual_model(c(7, -1), d, likelihood = "ss3")
  r <- reference_recruitment(d, c(7, -1))
  for (field in names(r)) {
    expect_equal(o[[field]], r[[field]], tolerance = 1e-12)
  }
  expected <- read.csv(system.file(
    "extdata",
    "ss3-survey",
    "reference.csv",
    package = "RuSSt"
  ))
  diff <- ss3_fished_difference(recruitment_metrics(o), expected)
  expect_equal(nrow(diff), 9001L)
  expect_lte(max(abs(diff$difference) / diff$bound), 1)
  header <- readLines(system.file(
    "extdata",
    "ss3-survey",
    "reference-objective.txt",
    package = "RuSSt"
  ))
  target <- as.numeric(sub(
    ".*Objective function value = ([^ ]+).*",
    "\\1",
    header
  ))
  expect_equal(o$objective, target, tolerance = 1e-12)
  base <- annual_model(c(7, -1), ss3_recruitment_data(), likelihood = "ss3")
  for (field in c(
    "numbers",
    "catch_age",
    "catch",
    "spawning",
    "recruitment",
    "unfished_spawning"
  )) {
    expect_equal(o[[field]], base[[field]], tolerance = 0)
  }
  expect_gt(max(abs(o$index - base$index)), 100)
  explicit <- ss3_recruitment_data()
  explicit$index_timing <- explicit$timing
  explicit$index_selectivity <- explicit$selectivity
  expect_equal(
    annual_model(c(7, -1), explicit, likelihood = "ss3"),
    base,
    tolerance = 0
  )
  for (which in c("index_timing", "index_selectivity")) {
    wrong <- d
    wrong[[which]] <- NULL
    expect_gt(max(abs(annual_model(c(7, -1), wrong)$index - o$index)), 10)
  }
  for (t in c(0, 1)) {
    d$index_timing <- t
    expect_equal(
      annual_model(c(7, -1), d)$index,
      reference_recruitment(d, c(7, -1))$index,
      tolerance = 1e-12
    )
  }
})

test_that("separate survey sensitivities agree with independent centered differences", {
  d <- ss3_survey_data()
  p <- c(6.8, -.8, d$recruitment_deviations)
  for (mode in c("lognormal", "ss3")) {
    gradient <- recruitment_gradient(p[1:2], d, likelihood = mode)
    reference <- function(p) {
      d$recruitment_deviations <- p[-(1:2)]
      o <- reference_recruitment(d, p[1:2])
      cr <- if (mode == "ss3") {
        log(1.1 * d$catch_obs) - log(o$catch + .1 * d$catch_obs)
      } else {
        log(d$catch_obs / o$catch)
      }
      sum(.5 * (cr / .2)^2) +
        sum(
          .5 *
            (log(d$index_obs / o$index) / .2)^2 +
            if (mode == "ss3") log(.2) else 0
        ) +
        o$recruitment_nll
    }
    fd <- vapply(
      seq_along(p),
      function(k) {
        u <- v <- p
        u[k] <- u[k] + 1e-5
        v[k] <- v[k] - 1e-5
        (reference(u) - reference(v)) / 2e-5
      },
      numeric(1)
    )
    expect_lt(max(abs(gradient - fd) / (1 + abs(gradient))), 2e-6)
  }
  d <- synthetic_example()$data
  d$index_timing <- .1
  d$index_selectivity <- rev(d$selectivity)
  p <- c(log(900), log(.3))
  g <- annual_gradient(p, d)
  fd <- vapply(
    1:2,
    function(k) {
      u <- v <- p
      u[k] <- u[k] + 1e-5
      v[k] <- v[k] - 1e-5
      (annual_model(u, d)$objective - annual_model(v, d)$objective) / 2e-5
    },
    numeric(1)
  )
  expect_equal(unname(g), fd, tolerance = 1e-7)
})

test_that("survey inputs reject invalid timing and selectivity", {
  d <- ss3_survey_data()
  expect_snapshot(
    error = TRUE,
    annual_model(c(7, -1), within(d, index_timing <- 1.1))
  )
  expect_snapshot(
    error = TRUE,
    annual_model(c(7, -1), within(d, index_selectivity <- c(0, 1)))
  )
  expect_snapshot(
    error = TRUE,
    annual_model(c(7, -1), within(d, index_selectivity <- rep(NA_real_, 41)))
  )
})
