# A 100-year, 41-age, 101-coordinate penalized fit through installed RuSSt.
library(RuSSt)
observations <- read.csv(system.file(
  "extdata",
  "ss3-recruitment-fit",
  "observations.csv",
  package = "RuSSt"
))
deviations <- read.csv(system.file(
  "extdata",
  "ss3-recruitment",
  "deviations.csv",
  package = "RuSSt"
))
age <- 0:40
data <- list(
  M = .1,
  timing = .5,
  F = .5 * rep(c(.05, .15, .30, .12, .45, .08, .25, .35, .18, .40), 10),
  weight = .2 + .1 * age,
  maturity = as.numeric(age >= 3),
  selectivity = as.numeric(age >= 2),
  catch_obs = observations$catch_observed,
  index_obs = observations$index_observed,
  log_sd = c(.2, .2),
  index_epsilon = 1e-6,
  recruitment_model = "beverton_holt",
  steepness = .65,
  spawning_epsilon = .1,
  recruitment_deviations = rep(0, 100),
  recruitment_bias = deviations$bias,
  sigma_R = .6
)
fit <- fit_recruitment(data, start = exp(c(6.5, -.5)), likelihood = "ss3")
stopifnot(
  fit$convergence == 0,
  abs(fit$value + 150.970549175279) < 1e-8,
  abs(sum(fit$deviations)) < 1e-12
)
print(fit$estimates)
print(c(
  objective = fit$value,
  independent_coordinates = length(fit$par),
  deviation_sum = sum(fit$deviations)
))
# Expected values concern a penalized synthetic fit, not a real assessment.
