test_that("native age transforms match independent R and six executable fixtures", {
  model <- annual_model(c(7, -1), ss3_tenyear_data(), likelihood = "ss3")
  for (name in names(ss3_age_pipeline_specs())) {
    inputs <- age_pipeline_input(ss3_age_pipeline_specs()[[name]])
    inputs$true_numbers <- model$catch_age[1, ]
    actual <- do.call(age_composition, inputs)
    independent <- do.call(reference_age_pipeline, inputs)
    expect_equal(actual, independent, tolerance = 1e-12, ignore_attr = TRUE)
    expected <- utils::read.csv(system.file(
      "extdata",
      "ss3-age-pipeline",
      name,
      "reference.csv",
      package = "RuSSt"
    ))
    diff <- ss3_fished_difference(
      age_pipeline_metrics(actual, inputs$bin_starts, model$objective),
      expected
    )
    expect_equal(nrow(diff), 180L)
    expect_lte(max(abs(diff$difference) / diff$bound), 1, label = name)
    expect_equal(
      actual$nll,
      multinomial_nll(actual$observed, actual$predicted, actual$effective_n)
    )
  }
})

test_that("sample-size adjustment, floor and lambda apply at distinct stages", {
  model <- annual_model(c(7, -1), ss3_tenyear_data())
  run <- function(name) {
    inputs <- age_pipeline_input(ss3_age_pipeline_specs()[[name]])
    inputs$true_numbers <- model$catch_age[1, ]
    do.call(age_composition, inputs)
  }
  a <- run("add")
  s <- run("n_scale")
  f <- run("n_floor")
  w <- run("lambda")
  expect_equal(
    c(a$effective_n, s$effective_n, f$effective_n, w$effective_n),
    c(100, 60, 75, 75)
  )
  expect_equal(s$nll, .6 * a$nll)
  expect_equal(f$nll, .75 * a$nll)
  expect_equal(w$nll, f$nll)
  expect_equal(w$terms, f$terms)
  expect_equal(w$weighted_nll, 2.5 * f$nll)
})

test_that("matrix, bin and addtocomp mismatch controls detect wrong transforms", {
  model <- annual_model(c(7, -1), ss3_tenyear_data())
  inputs <- age_pipeline_input(ss3_age_pipeline_specs()$add)
  inputs$true_numbers <- model$catch_age[1, ]
  correct <- do.call(age_composition, inputs)
  wrong <- inputs
  wrong$age_error <- diag(41)
  expect_gt(abs(do.call(age_composition, wrong)$nll - correct$nll), .01)
  wrong <- inputs
  wrong$bin_starts <- c(0, 2, 5, 9)
  expect_gt(
    max(abs(do.call(age_composition, wrong)$predicted - correct$predicted)),
    .02
  )
  wrong <- inputs
  wrong$add_to_comp <- 0
  expect_gt(
    max(abs(do.call(age_composition, wrong)$observed - correct$observed)),
    .01
  )
  counts <- inputs
  counts$observed <- counts$observed * 100
  expect_equal(do.call(age_composition, counts), correct, tolerance = 1e-12)
  # Adding to raw counts instead of proportions is a different convention.
  wrong_observed <- (counts$observed + inputs$add_to_comp) /
    sum(counts$observed + inputs$add_to_comp)
  expect_gt(max(abs(wrong_observed - correct$observed)), .01)
  wrong <- inputs
  wrong$age_error <- t(inputs$age_error)
  expect_snapshot(do.call(age_composition, wrong), error = TRUE)
})
