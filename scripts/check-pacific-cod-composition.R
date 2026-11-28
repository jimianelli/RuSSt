library(RuSSt)
base <- '.local/external/ebspcod'
baseline <- readRDS(file.path(base, 'before-composition.rds'))
evidence <- lapply(names(baseline), function(point) {
  x <- baseline[[point]]
  prediction <- cod_predict(x$model, x$parameters)
  objective <- cod_objective(x$model, x$parameters)
  gradient <- cod_gradient(x$model, x$parameters)
  raw_error <- abs(gradient$unconstrained_gradient - x$derivative$unconstrained_gradient)
  scaled_error <- max(raw_error / (1 + abs(x$derivative$unconstrained_gradient)))
  active_error <- max(abs(gradient$gradient - x$derivative$gradient))
  stopifnot(identical(prediction, x$prediction), identical(objective, x$objective),
    identical(gradient$value, objective$value), scaled_error < 1e-8,
    gradient$nodes < x$derivative$nodes)
  data.frame(point, objective_delta = objective$value - x$objective$value,
    active_gradient_max_absolute = active_error, full_gradient_max_scaled = scaled_error,
    before_nodes = x$derivative$nodes, fused_nodes = gradient$nodes)
})
evidence <- do.call(rbind, evidence)
write.csv(evidence, 'docs/benchmarks/pacific-cod/composition-equivalence.csv', row.names = FALSE)
print(evidence, digits = 8)
