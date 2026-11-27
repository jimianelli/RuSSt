# Full-case workflow timings. Run after sh scripts/halibut-full-fit.sh.
library(RuSSt)
source('scripts/halibut-parameter-file.R')
root <- '.local/external/iphc-2019-cw-long'
out <- '.local/benchmark-halibut-full'
dir.create(out, recursive = TRUE, showWarnings = FALSE)
exe <- normalizePath('.local/ss3/ss3', mustWork = TRUE)
checksum <- strsplit(
  readLines('docs/ss3-binary-sha256.txt'),
  '  ',
  fixed = TRUE
)[[1]][1]
actual <- strsplit(
  system2('shasum', c('-a', '256', shQuote(exe)), stdout = TRUE),
  '  ',
  fixed = TRUE
)[[1]][1]
stopifnot(identical(checksum, actual))
model <- read_halibut(file.path(root, 'original'))
starting <- model$start
ss3 <- halibut_parameter_file(file.path(root, 'fit-full-ss3/ss3.par'))
active <- which(model$phase > 0)
rows <- list()
record <- function(
  method,
  batch,
  seconds,
  objective,
  gradient,
  converged,
  parameter_difference
) {
  rows[[length(rows) + 1L]] <<- data.frame(
    method,
    batch,
    seconds,
    objective,
    gradient,
    converged,
    reported_parameters = 559,
    independent_coordinates = 558,
    parameter_difference
  )
  write.csv(do.call(rbind, rows), file.path(out, 'raw.csv'), row.names = FALSE)
}
verify <- function(f) {
  stopifnot(
    f$convergence == 0L,
    f$projected_gradient <= 1e-6,
    abs(f$initial - 61152.1648017388) < 1e-7,
    abs(f$value + 10.3383547682247) < 1e-7,
    max(abs(f$par[active] - ss3[active])) < 1e-5,
    identical(model$start, starting)
  )
}
# Warm only the shared library/tape allocator; each fit uses original starts.
invisible(halibut_gradient(model))
for (b in 1:3) {
  seconds <- system.time(f <- fit_halibut(model, threads = 8L))[["elapsed"]]
  verify(f)
  record(
    'Rust full fit, resident R',
    b,
    seconds,
    f$value,
    f$projected_gradient,
    TRUE,
    max(abs(f$par[active] - ss3[active]))
  )
  cat('Rust resident', b, seconds, 'seconds\n')
  flush.console()
}
writeLines(
  c(
    'library(RuSSt)',
    'model <- read_halibut(".local/external/iphc-2019-cw-long/original")',
    'fit <- fit_halibut(model,threads=8L)',
    'stopifnot(fit$convergence==0L,fit$projected_gradient<=1e-6)',
    'saveRDS(fit,".local/benchmark-halibut-full/fresh-fit.rds")'
  ),
  file.path(out, 'fresh.R')
)
for (b in 1:3) {
  seconds <- system.time(
    status <- system2(
      file.path(R.home('bin'), 'Rscript'),
      file.path(out, 'fresh.R'),
      stdout = file.path(out, 'fresh.log'),
      stderr = file.path(out, 'fresh.err')
    )
  )[["elapsed"]]
  stopifnot(status == 0)
  f <- readRDS(file.path(out, 'fresh-fit.rds'))
  verify(f)
  record(
    'Rust full fit, fresh R',
    b,
    seconds,
    f$value,
    f$projected_gradient,
    TRUE,
    max(abs(f$par[active] - ss3[active]))
  )
  cat('Rust fresh', b, seconds, 'seconds\n')
  flush.console()
}
run <- file.path(out, 'ss3')
dir.create(run, showWarnings = FALSE)
inputs <- c(
  'starter.ss',
  'halibut.dat',
  'halibut.ctl',
  'forecast.ss',
  'wtatage.ss'
)
stopifnot(
  all(file.copy(file.path(root, 'original', inputs), run, overwrite = TRUE)),
  all(
    tools::md5sum(file.path(root, 'original', inputs)) ==
      tools::md5sum(file.path(run, inputs))
  )
)
for (b in 1:3) {
  previous <- getwd()
  setwd(run)
  unlink(c('Report.sso', 'ss3.par'))
  seconds <- system.time(
    status <- system2(exe, '-nohess', stdout = 'run.log', stderr = 'run.err')
  )[["elapsed"]]
  setwd(previous)
  stopifnot(
    status == 0,
    any(grepl(
      'Run has completed',
      readLines(file.path(run, 'run.log')),
      fixed = TRUE
    ))
  )
  header <- readLines(file.path(run, 'ss3.par'), n = 1)
  objective <- as.numeric(sub(
    '.*Objective function value = ([^ ]+).*',
    '\\1',
    header
  ))
  gradient <- as.numeric(sub(
    '.*Maximum gradient component = ([^ ]+).*',
    '\\1',
    header
  ))
  stopifnot(
    grepl('Number of parameters = 559 ', header, fixed = TRUE),
    abs(objective + 10.3383547682247) < 1e-7,
    gradient < 1e-4
  )
  record(
    'SS3 full fit, fresh process',
    b,
    seconds,
    objective,
    gradient,
    TRUE,
    0
  )
  cat('SS3', b, seconds, 'seconds\n')
  flush.console()
}
x <- do.call(rbind, rows)
summary <- do.call(
  rbind,
  lapply(split(x, x$method), function(d) {
    data.frame(
      method = d$method[1],
      batches = nrow(d),
      median_seconds = median(d$seconds),
      min_seconds = min(d$seconds),
      max_seconds = max(d$seconds),
      all_converged = all(d$converged)
    )
  })
)
write.csv(summary, file.path(out, 'summary.csv'), row.names = FALSE)
writeLines(
  c(
    capture.output(sessionInfo()),
    Sys.info(),
    paste('Recorded', Sys.time()),
    'Native: simultaneous bounded BFGS history, reverse-mode AD, projected-gradient tolerance 1e-6.',
    'Native: 8 workers for numerical Fisher preconditioning; AD gradient itself uses one thread.',
    'SS3: original phases and configured gradient criterion 1e-4; -nohess.',
    'Same original scientific starts, bounds, data and final objective; 559 entries, 558 independent coordinates.',
    'Native resident excludes reader/startup; fresh R includes R, RuSSt/r4ss loading, original input parsing and RDS serialization.',
    'SS3 process includes standard reports and forecasts; Rust does not produce SS3 report/forecast suite.',
    'No uncertainty calculations; no intentional concurrent fitting, compilation or rendering during timings.',
    'OS caches may be warm. Workflow comparison, not isolated language or ADMB-kernel comparison.'
  ),
  file.path(out, 'environment.txt')
)
print(summary, row.names = FALSE)
