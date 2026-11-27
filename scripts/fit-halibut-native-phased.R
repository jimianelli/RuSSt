# Native reverse-mode AD fit; each completed phase is saved privately.
library(RuSSt)
root <- '.local/external/iphc-2019-cw-long'
model <- read_halibut(file.path(root, 'original'))
parameters <- model$start
stages <- sort(unique(model$phase[model$phase > 0]))
rows <- list()
for (stage in stages) {
  current <- model
  current$phase[current$phase > stage] <- 0L
  elapsed <- system.time(
    fit <- fit_halibut(
      current,
      parameters,
      maxit = 500L,
      tolerance = 1e-4,
      threads = 8L,
      phased = FALSE
    )
  )[["elapsed"]]
  parameters <- fit$par
  rows[[length(rows) + 1L]] <- data.frame(
    phase = stage,
    seconds = elapsed,
    objective = fit$value,
    iterations = fit$iterations,
    evaluations = fit$evaluations,
    projected_gradient = fit$projected_gradient,
    convergence = fit$convergence
  )
  saveRDS(fit, file.path(root, paste0('native-ad-phase-', stage, '.rds')))
  write.csv(
    do.call(rbind, rows),
    file.path(root, 'native-ad-phases.csv'),
    row.names = FALSE
  )
  print(rows[[length(rows)]], row.names = FALSE)
  flush.console()
}
fit$stage_history <- do.call(rbind, rows)
fit$elapsed <- sum(fit$stage_history$seconds)
saveRDS(fit, file.path(root, 'native-ad-full-fit.rds'))
cat(
  'Final native convergence:',
  fit$convergence,
  '; total seconds:',
  fit$elapsed,
  '\n'
)
print(fit$prediction$components)
