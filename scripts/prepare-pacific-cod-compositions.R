# Private fixed-point reports without forecast/benchmark state mutation.
base <- '.local/external/ebspcod'
for (point in c('initial', 'full-ss3', 'conditional-ss3')) {
  run <- file.path(base, paste0(point, '-composition'))
  dir.create(run, showWarnings = FALSE)
  files <- c('BSPcod26_14.dat', 'MODEL_26.1.ctl', 'starter.ss',
             'forecast.ss', 'ss3', 'ss3.par')
  stopifnot(all(file.copy(file.path(base, point, files), run, overwrite = TRUE)))
  s <- readLines(file.path(run, 'starter.ss'))
  i <- grep('init_values_src:', s, fixed = TRUE)
  stopifnot(length(i) == 1L)
  s[i] <- sub('^0', '1', s[i])
  writeLines(s, file.path(run, 'starter.ss'))
  f <- readLines(file.path(run, 'forecast.ss'))
  i <- grep('# Benchmarks:', f, fixed = TRUE)
  stopifnot(length(i) == 1L)
  f[i] <- sub('^1', '0', f[i])
  i <- grep('# Forecast:', f, fixed = TRUE)
  stopifnot(length(i) == 1L)
  f[i] <- sub('^1', '-1', f[i])
  writeLines(f, file.path(run, 'forecast.ss'))
  # Forecast=-1 removes the forecast recruitment vector from SS3's layout.
  p <- readLines(file.path(run, 'ss3.par'))
  i <- match('# Fcast_recruitments:', p)
  stopifnot(!is.na(i))
  p[i + 1L] <- ''
  writeLines(p, file.path(run, 'ss3.par'))
  status <- local({
    previous <- setwd(run)
    on.exit(setwd(previous))
    system2('./ss3', c('-nohess', '-stopph', '0'),
            stdout = 'run.log', stderr = 'run-stderr.log')
  })
  stopifnot(status == 0L)
}
