library(RuSSt)
root <- '.local/external/iphc-2019-cw-long'
model <- read_halibut(file.path(root, 'original'))
timing <- system.time(fit <- fit_halibut(model, threads = 8L))
fit$elapsed <- unname(timing['elapsed'])
fit$timing <- timing
fit$starting_parameters <- model$start
saveRDS(fit, file.path(root, 'native-ad-joint-tight.rds'))
write.csv(
  fit$estimates,
  file.path(root, 'native-estimates.csv'),
  row.names = FALSE
)
print(fit)
cat(
  "All",
  fit$n_estimated,
  "estimated entries written to:",
  file.path(root, 'native-estimates.csv'),
  "\n"
)
print(fit$prediction$components)
stopifnot(
  fit$convergence == 0L,
  fit$projected_gradient <= 1e-6,
  fit$n_estimated == 559L,
  fit$n_independent == 558L,
  fit$n_fixed == 47L
)
