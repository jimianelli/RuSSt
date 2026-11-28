# Self-contained installed native entry point: original inputs, no SS3 reports.
library(RuSSt)
args <- commandArgs(trailingOnly = TRUE)
path <- if (length(args)) args[1] else '.local/external/ebspcod/original'
model <- read_pacific_cod(path)
timing <- system.time({
  objective <- cod_objective(model)
  prediction <- cod_predict(model)
})
cat('RuSSt Pacific cod: original-input native prediction and objective\n')
cat('Historical slots:', length(model$start), '| Active entries:', sum(model$phase > 0), '\n')
cat('Fixed-parameter evaluation only; no full native fit or AD gradient.\n')
print(objective$components)
cat('Population coupling passes:', prediction$diagnostics['passes'],
    '| Elapsed prediction/objective:', timing['elapsed'], 's\n')
dir.create('.local/reports', recursive = TRUE, showWarnings = FALSE)
saveRDS(list(model = model, prediction = prediction, objective = objective, timing = timing),
        '.local/reports/pacific-cod-native-start.rds')
