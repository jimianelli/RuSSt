library(RuSSt)
m <- read_pacific_cod('.local/external/ebspcod/original')
rows <- list()
for (batch in 1:3) {
  elapsed <- system.time(for (i in 1:20) {
    out <- cod_objective(m)
    pop <- cod_predict(m)
  })[['elapsed']] / 20
  rows[[length(rows) + 1L]] <- data.frame(method = 'Native prediction + full objective, resident R',
                                        batch, seconds = elapsed, repetitions = 20)
  elapsed <- system.time(for (i in 1:10) gradient <- cod_gradient(m))[['elapsed']]/10
  rows[[length(rows)+1L]] <- data.frame(method='Native value + reverse gradient, resident R',
    batch,seconds=elapsed,repetitions=10)
  elapsed <- system.time(status <- system2('Rscript', 'scripts/pacific-cod-native.R',
    stdout = '.local/cod-native-benchmark-run.log', stderr = '.local/cod-native-benchmark-error.log'))[['elapsed']]
  stopifnot(status == 0L)
  rows[[length(rows) + 1L]] <- data.frame(method = 'Native prediction + full objective, fresh R',
                                        batch, seconds = elapsed, repetitions = 1)
}
raw <- do.call(rbind, rows)
summary <- do.call(rbind, lapply(unique(raw$method), function(method) {
  d <- raw$seconds[raw$method == method]
  data.frame(method, batches = length(d), median_seconds = median(d),
             minimum_seconds = min(d), maximum_seconds = max(d))
}))
write.csv(raw, 'docs/benchmarks/pacific-cod/native-evaluation-raw.csv', row.names = FALSE)
write.csv(summary, 'docs/benchmarks/pacific-cod/native-evaluation-summary.csv', row.names = FALSE)
print(summary, row.names = FALSE)
