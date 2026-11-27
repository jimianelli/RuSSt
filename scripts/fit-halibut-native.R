library(RuSSt)
root <- '.local/external/iphc-2019-cw-long'
model <- read_halibut(file.path(root, 'original'))
timing <- system.time(fit <- fit_halibut(model, threads = 8L))
fit$elapsed <- unname(timing['elapsed'])
fit$timing <- timing
fit$starting_parameters <- model$start
saveRDS(fit, file.path(root, 'native-ad-joint-tight.rds'))
print(timing)
print(c(
  objective = fit$value,
  initial = fit$initial,
  convergence = fit$convergence,
  gradient = fit$projected_gradient,
  iterations = fit$iterations,
  evaluations = fit$evaluations
))
print(fit$prediction$components)
stopifnot(fit$convergence == 0L, fit$projected_gradient <= 1e-6)
