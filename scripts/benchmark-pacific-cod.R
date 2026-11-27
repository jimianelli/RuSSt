library(RuSSt)
base <- normalizePath('.local/external/ebspcod')
# Analysis also defines annual_replay and checks the real-case fixtures.
source('scripts/pacific-cod-analysis.R')
raw <- list()
record <- function(method, batch, seconds, repetitions = 1L) {
  raw[[length(raw) + 1L]] <<- data.frame(method, batch, seconds, repetitions)
}
run_ss3 <- function(folder, stopph = FALSE) {
  previous <- setwd(file.path(base, folder))
  on.exit(setwd(previous))
  args <- c('-nohess', if (stopph) c('-stopph', '0'))
  elapsed <- system.time(status <- system2('./ss3', args, stdout = 'benchmark.log',
                                          stderr = 'benchmark-stderr.log'))[['elapsed']]
  stopifnot(status == 0L)
  header <- readLines('ss3.par', n = 1)
  gradient <- as.numeric(sub('.*Maximum gradient component = ([^ ]+).*', '\\1', header))
  if (!stopph) stopifnot(gradient < 1e-4)
  elapsed
}
for (batch in 1:3) {
  record('SS3 original full 178-entry fit, fresh process', batch, run_ss3('full-ss3'))
  record('SS3 original fixed-point reports, fresh process', batch, run_ss3('initial', TRUE))
  record('SS3 conditional 2-entry fit plus reports, fresh process', batch, run_ss3('conditional-ss3'))
  record('Rust 50-year conditional replay, resident R', batch,
    system.time(for (i in 1:20) annual_replay(results$initial$point))[['elapsed']] / 20, 20L)
  x <- results[['conditional-ss3']]
  record('Rust conditional 2-entry index fit, resident R', batch,
    system.time(for (i in 1:1000) fit_index_variance(x$coefficient,
      x$observations$obs, x$observations$se_log, start = ctl$Q_parms$INIT,
      lower = ctl$Q_parms$LO, upper = ctl$Q_parms$HI))[['elapsed']] / 1000, 1000L)
  cat('Completed timing batch', batch, '\n')
}
raw <- do.call(rbind, raw)
summary <- do.call(rbind, lapply(unique(raw$method), function(m) {
  y <- raw$seconds[raw$method == m]
  data.frame(method = m, batches = length(y), median_seconds = median(y),
             minimum_seconds = min(y), maximum_seconds = max(y))
}))
dir.create('docs/benchmarks/pacific-cod', recursive = TRUE, showWarnings = FALSE)
write.csv(raw, 'docs/benchmarks/pacific-cod/raw.csv', row.names = FALSE)
write.csv(summary, 'docs/benchmarks/pacific-cod/summary.csv', row.names = FALSE)
writeLines(trimws(c(capture.output(sessionInfo()), capture.output(Sys.info())), which = 'right'),
           'docs/benchmarks/pacific-cod/environment.txt')
print(summary, row.names = FALSE)
