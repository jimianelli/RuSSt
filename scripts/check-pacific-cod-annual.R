# The seven-point baseline uses the installed be82a85 package.
library(RuSSt)
base <- '.local/external/ebspcod'
baseline <- readRDS(file.path(base, 'before-causal.rds'))
rows <- lapply(names(baseline), function(point) {
  x <- baseline[[point]]
  prediction <- cod_predict(x$model, x$parameters)
  objective <- cod_objective(x$model, x$parameters)
  derivative <- cod_gradient(x$model, x$parameters)
  previous <- x$prediction
  # The legacy diagnostics report the new single pass and zero coupling error.
  diagnostics <- c('passes', 'coupling_error')
  stopifnot(identical(unname(prediction$diagnostics[diagnostics]), c(1, 0)))
  prediction$diagnostics[diagnostics] <- previous$diagnostics[diagnostics]
  state_error <- max(abs(unlist(prediction) - unlist(previous)) /
    pmax(1, abs(unlist(previous))))
  observation_error <- max(abs(unlist(objective) - unlist(x$objective)) /
    pmax(1, abs(unlist(x$objective))))
  gradient_error <- max(abs(derivative$unconstrained_gradient -
    x$derivative$unconstrained_gradient) / (1 + abs(x$derivative$unconstrained_gradient)))
  stopifnot(state_error < 1e-11, observation_error < 1e-11,
    gradient_error < 1e-8, derivative$nodes < x$derivative$nodes)
  data.frame(point, objective_delta = objective$value - x$objective$value,
    state_max_scaled = state_error, observation_max_scaled = observation_error,
    gradient_max_scaled = gradient_error, before_nodes = x$derivative$nodes,
    annual_nodes = derivative$nodes)
})
evidence <- do.call(rbind, rows)
write.csv(evidence, 'docs/benchmarks/pacific-cod/annual-pass-equivalence.csv', row.names = FALSE)
print(evidence, digits = 8)
