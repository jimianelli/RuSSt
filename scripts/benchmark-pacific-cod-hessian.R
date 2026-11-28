# Paired fresh-process timings on macOS with the pinned Pacific cod executable.
args <- commandArgs(TRUE)
repetitions <- if (length(args)) as.numeric(args[1]) else 3L
stopifnot(repetitions %in% 1:20)
base <- normalizePath('.local/external/ebspcod')
run_root <- tempfile('hessian-timing-', tmpdir = base)
dir.create(run_root)
evidence <- 'docs/benchmarks/pacific-cod'
files <- c('BSPcod26_14.dat', 'MODEL_26.1.ctl', 'starter.ss', 'forecast.ss', 'ss3')

timed <- function(command, args) {
  elapsed <- system.time(status <- system2('/usr/bin/time',
    c('-l', '-o', 'elapsed.time', shQuote(command), args),
    stdout = 'run.log', stderr = 'run.log'))[['elapsed']]
  if (status != 0L) stop('Timed command failed in ', getwd())
  mem <- grep('maximum resident set size', readLines('elapsed.time'), value = TRUE)
  stopifnot(length(mem) == 1L)
  c(wall_seconds = elapsed, peak_rss_bytes = as.numeric(trimws(sub('maximum resident set size', '', mem))))
}
in_run <- function(directory, f) {
  previous <- setwd(directory)
  on.exit(setwd(previous))
  f()
}
ss3_stage <- function(lines, prefix) {
  line <- grep(prefix, lines, value = TRUE)
  stopifnot(length(line) == 1L)
  as.numeric(sub('.*\\(([0-9.]+) s\\).*', '\\1', line))
}

root <- getwd()
lib <- normalizePath('.local/library')
native_script <- file.path(root, 'scripts/fit-pacific-cod.R')
wrapper <- file.path(run_root, 'fit.R')
writeLines(c(sprintf('.libPaths(c(%s, .libPaths()))', deparse(lib)),
             sprintf('source(%s)', deparse(native_script))), wrapper)
all_rows <- list()
first_ss3 <- NULL
for (i in seq_len(repetitions)) {
  native_fits <- list()
  ss3_objectives <- numeric(2)
  # Alternate the Hessian order so the timing modes share warm-up effects.
  for (hessian in if (i %% 2L) c(FALSE, TRUE) else c(TRUE, FALSE)) {
    mode <- if (hessian) 'with Hessian' else 'fit only'
    tag <- if (hessian) 'hess' else 'fit'
    rust <- file.path(run_root, paste('rust', tag, i, sep = '-'))
    dir.create(rust)
    timing <- in_run(rust, function() timed('Rscript', c(shQuote(wrapper),
      shQuote(file.path(base, 'original')), 'fit.rds', if (hessian) '--hessian')))
    fit <- readRDS(file.path(rust, 'fit.rds'))
    stopifnot(fit$converged)
    native_fits[[tag]] <- fit
    all_rows[[length(all_rows) + 1L]] <- data.frame(repetition = i,
      implementation = 'RuSSt', mode, wall_seconds = timing[['wall_seconds']],
      peak_rss_bytes = timing[['peak_rss_bytes']], fit_seconds = fit$elapsed,
      hessian_seconds = if (hessian) fit$hessian_seconds else NA_real_,
      derived_seconds = NA_real_, dimension = if (hessian) nrow(fit$hessian$hessian) else NA_integer_,
      objective = fit$value, max_gradient = fit$max_internal_gradient)

    ss3 <- file.path(run_root, paste('ss3', tag, i, sep = '-'))
    dir.create(ss3)
    stopifnot(all(file.copy(file.path(base, 'original', files), ss3)))
    timing <- in_run(ss3, function() timed('./ss3', if (!hessian) '-nohess'))
    header <- readLines(file.path(ss3, 'ss3.par'), n = 1)
    objective <- as.numeric(sub('.*Objective function value = ([^ ]+).*', '\\1', header))
    gradient <- as.numeric(sub('.*Maximum gradient component = ([^ ]+).*', '\\1', header))
    stopifnot(is.finite(objective), is.finite(gradient), gradient <= fit$tolerance,
      abs(objective - fit$value) < 1e-7)
    ss3_objectives[1L + hessian] <- objective
    log <- readLines(file.path(ss3, 'run.log'))
    if (hessian) {
      stopifnot(all(file.exists(file.path(ss3, c('admodel.hes', 'ss3.cor', 'ss3.std')))))
      hes <- file(file.path(ss3, 'admodel.hes'), 'rb')
      dimension <- readBin(hes, 'integer', 1L, size = 4L, endian = 'little')
      close(hes)
      hessian_time <- ss3_stage(log, '^Calculating Hessian')
      derived_time <- ss3_stage(log, '^Differentiating .* derived quantities')
      if (is.null(first_ss3)) {
        first_ss3 <- ss3
        writeLines(first_ss3, file.path(base, 'timed-ss3-hessian-run.txt'))
      }
    } else {
      dimension <- NA_integer_
      hessian_time <- derived_time <- NA_real_
    }
    opt_line <- grep('^Optimization completed after [0-9.]+ s', log, value = TRUE)
    fit_time <- if (length(opt_line) == 1L)
      as.numeric(sub('^Optimization completed after ([0-9.]+) s.*', '\\1', opt_line))
      else NA_real_
    all_rows[[length(all_rows) + 1L]] <- data.frame(repetition = i,
      implementation = 'SS3', mode, wall_seconds = timing[['wall_seconds']],
      peak_rss_bytes = timing[['peak_rss_bytes']], fit_seconds = fit_time,
      hessian_seconds = hessian_time, derived_seconds = derived_time,
      dimension, objective, max_gradient = gradient)
    rows <- do.call(rbind, all_rows)
    write.csv(rows, file.path(evidence, 'hessian-timing-raw.csv'), row.names = FALSE)
    print(tail(rows, 2L))
  }
  stopifnot(identical(native_fits$fit$parameters, native_fits$hess$parameters),
    abs(diff(ss3_objectives)) < 1e-9)
}
safe_median <- function(x) if (all(is.na(x))) NA_real_ else median(x, na.rm = TRUE)
summary <- do.call(rbind, lapply(split(rows, list(rows$implementation, rows$mode)), function(x) {
  data.frame(implementation = x$implementation[1], mode = x$mode[1], repetitions = nrow(x),
    median_wall_seconds = median(x$wall_seconds), min_wall_seconds = min(x$wall_seconds),
    max_wall_seconds = max(x$wall_seconds), median_fit_seconds = safe_median(x$fit_seconds),
    median_hessian_seconds = safe_median(x$hessian_seconds),
    median_derived_seconds = safe_median(x$derived_seconds),
    median_peak_mib = median(x$peak_rss_bytes) / 2^20, dimension = x$dimension[1])
}))
write.csv(summary, file.path(evidence, 'hessian-timing-summary.csv'), row.names = FALSE)
print(summary, row.names = FALSE)
