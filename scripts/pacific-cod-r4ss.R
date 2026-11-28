# Run in a fresh R process: the historical input adapter uses r4ss 1.44.0,
# while v3.30.26 reporting needs the project-local newer report reader.
.libPaths(c('.local/r4ss-vignette-library', .libPaths()))
stopifnot(packageVersion('r4ss') == '1.56.0')
root <- '.local/external/ebspcod'
# Prefer the complete native fit. SS3 still writes the compatibility reports;
# the checked fixed-point run uses one evaluation and a huge convergence
# criterion, with no parameter update, Hessian or native uncertainty claim.
if (!('--conditional' %in% commandArgs(TRUE)) &&
    file.exists(file.path(root,'native-full-fit.rds'))) {
  status <- system2('Rscript','scripts/compare-pacific-cod-fit.R',
    stdout='.local/cod-r4ss-full-point.log',stderr='.local/cod-r4ss-full-point.log')
  stopifnot(status==0L)
  fit <- readRDS(file.path(root,'native-full-fit.rds'))
  stopifnot(fit$converged)
  run <- file.path(root,'native-full-point-ss3')
  lines <- readLines(file.path(run,'Report.sso'))
  trace <- grep('^phase=',readLines(file.path(run,'run.log')),value=TRUE)
  stopifnot(length(trace)==1L,grepl('iter= *0 ',trace))
  # The comparison script verifies all 207 returned parameters against the
  # native values at parameter-file print precision; framework iterations=2.
  replist <- r4ss::SS_output(run,covar=FALSE,forecast=FALSE,
                            verbose=FALSE,printstats=FALSE)
  stopifnot(nrow(replist$timeseries)>50L)
  replist$russt_provenance <- list(
    scope='Full 178-entry native cod fit; SS3-generated fixed-point reports',
    full_native_fit=TRUE,estimates=fit$parameters,
    uncertainty=FALSE,native_forecasts=FALSE,report_writer='SS3 v3.30.26')
  dir.create('.local/reports',showWarnings=FALSE)
  saveRDS(replist,'.local/reports/pacific-cod-native-full-r4ss.rds')
  cat('Imported SS3 fixed-point reports at the full native fit:',
      nrow(replist$timeseries),'time-series rows.\n')
  quit(save='no',status=0)
}

x <- readRDS(file.path(root, 'native-results.rds'))[['conditional-ss3']]
fit <- x$index_fit
# Prefer the newly standalone native population when the integrated checkpoint
# is available. This uses original observations, not report-derived coefficients.
if (file.exists(file.path(root, 'objective-results.rds'))) {
  library(RuSSt)
  model <- readRDS(file.path(root, 'objective-results.rds'))[['conditional-ss3']]$model
  prediction <- cod_predict(model)
  observations <- model$observations$index
  coefficient <- vapply(seq_len(nrow(observations)), function(i) {
    y <- observations$year[i] - 1976
    sum(prediction$numbers[y, ] * exp(-prediction$total_mortality[y, ] / 2) *
          prediction$biology$age_selection[, 2, y]) + 1e-6
  }, numeric(1))
  fit <- fit_index_variance(coefficient, observations$obs, observations$se_log,
    start = model$start[27:28], lower = model$lower[27:28], upper = model$upper[27:28])
}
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
replist$russt_provenance <- list(scope = 'Conditional q/SD fit; SS3-generated reports',
  full_native_fit = FALSE, estimates = fit$par)
dir.create('.local/reports', showWarnings = FALSE)
saveRDS(replist, '.local/reports/pacific-cod-native-conditional-r4ss.rds')
cat('Imported SS3 reports evaluated at the native conditional q/SD fit:',
    nrow(replist$timeseries), 'time-series rows.\n')
