# Run in a fresh R process: the historical input adapter uses r4ss 1.44.0,
# while v3.30.26 reporting needs the project-local newer report reader.
.libPaths(c('.local/r4ss-vignette-library', .libPaths()))
stopifnot(packageVersion('r4ss') == '1.56.0')
root <- '.local/external/ebspcod'
x <- readRDS(file.path(root, 'native-results.rds'))[['conditional-ss3']]
fit <- x$index_fit
run <- file.path(root, 'native-q-point-ss3')
dir.create(run, showWarnings = FALSE)
files <- c('BSPcod26_14.dat', 'MODEL_26.1.ctl', 'starter.ss',
           'forecast.ss', 'ss3', 'ss3.par')
stopifnot(all(file.copy(file.path(root, 'conditional-ss3', files), run,
                       overwrite = TRUE)))
s <- readLines(file.path(run, 'starter.ss'))
i <- grep('init_values_src:', s, fixed = TRUE)
stopifnot(length(i) == 1L)
s[i] <- sub('^0', '1', s[i])
writeLines(s, file.path(run, 'starter.ss'))
p <- readLines(file.path(run, 'ss3.par'))
for (j in 1:2) {
  i <- match(paste0('# Q_parm[', j, ']:'), p)
  stopifnot(!is.na(i))
  p[i + 1L] <- sprintf('%.17g', fit$par[j])
}
writeLines(p, file.path(run, 'ss3.par'))
status <- local({
  previous <- setwd(run)
  on.exit(setwd(previous))
  system2('./ss3', c('-nohess', '-stopph', '0'), stdout = 'run.log',
          stderr = 'run-stderr.log')
})
stopifnot(status == 0L)
replist <- r4ss::SS_output(run, covar = FALSE, forecast = FALSE,
                          verbose = FALSE, printstats = FALSE)
stopifnot(nrow(replist$timeseries) > 50L)
dir.create('.local/reports', showWarnings = FALSE)
saveRDS(replist, '.local/reports/pacific-cod-native-conditional-r4ss.rds')
cat('Imported SS3 reports evaluated at the native conditional q/SD fit:',
    nrow(replist$timeseries), 'time-series rows.\n')
