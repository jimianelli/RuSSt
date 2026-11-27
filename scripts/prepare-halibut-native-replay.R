# Evaluate the native optimum in SS3 without optimizing it.
library(RuSSt)
source('scripts/halibut-parameter-file.R')
root <- '.local/external/iphc-2019-cw-long'
fit <- readRDS(file.path(root, 'native-ad-joint-tight.rds'))
stopifnot(fit$convergence == 0, fit$projected_gradient <= 1e-6)
run <- file.path(root, 'native-point-ss3')
dir.create(run, showWarnings = FALSE)
files <- c(
  'starter.ss',
  'halibut.dat',
  'halibut.ctl',
  'forecast.ss',
  'wtatage.ss'
)
stopifnot(all(file.copy(
  file.path(root, 'original', files),
  run,
  overwrite = TRUE
)))
starter <- readLines(file.path(run, 'starter.ss'), warn = FALSE)
i <- grep('Initial values:', starter, fixed = TRUE)
stopifnot(length(i) == 1)
starter[i] <- sub('^[[:space:]]*0', '1', starter[i])
writeLines(starter, file.path(run, 'starter.ss'))
lines <- readLines(file.path(root, 'fit-full-ss3/ss3.par'))
p <- fit$par
put <- function(label, values) {
  at <- match(paste0('# ', label, ':'), lines)
  stopifnot(!is.na(at))
  lines[at + 1] <<- paste(sprintf('%.17g', values), collapse = ' ')
}
for (j in 1:22) {
  put(paste0('MGparm[', j, ']'), p[j])
}
for (j in 1:6) {
  put(paste0('SRparm[', j, ']'), p[22 + j])
}
for (j in 1:114) {
  put(paste0('Q_parm[', j, ']'), p[28 + j])
}
for (j in 1:299) {
  put(paste0('selparm[', j, ']'), p[142 + j])
}
put('recdev_early', p[442:507])
put('recdev1', p[508:596])
put('Fcast_recruitments', p[597:606])
writeLines(lines, file.path(run, 'ss3.par'))
stopifnot(
  max(abs(halibut_parameter_file(file.path(run, 'ss3.par')) - p)) < 1e-13
)
cat(
  'Prepared pinned SS3 evaluation of the native optimum, with all 606 values preserved.\n'
)
