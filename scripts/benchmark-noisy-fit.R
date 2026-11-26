# Run after scripts/ss3-noisy-fit.sh. No downloads or installation.
library(RuSSt)
source("tests/testthat/helper-ss3-fished.R")
source("tests/testthat/helper-ss3-tenyear.R")
source("tests/testthat/helper-bh.R")
d <- ss3_bh_fit_data("inst/extdata/ss3-noisy-fit/data.ss")
p <- c(6.5, -.5)
reference_objective <- function(p) {
  o <- reference_bh(d, p)
  sum(
    .5 * ((log(1.1 * d$catch_obs) - log(o$catch + .1 * d$catch_obs)) / .2)^2
  ) +
    sum(.5 * ((log(d$index_obs) - log(o$index)) / .2)^2 + log(.2))
}
native <- function() annual_model(p, d, likelihood = "ss3")$objective
stopifnot(abs(native() - reference_objective(p)) < 1e-10)
root <- ".local/benchmark-noisy"
dir.create(root, recursive = TRUE, showWarnings = FALSE)
rows <- list()
measure <- function(name, n, f) {
  f() # warmup, outside timing
  for (batch in 1:7) {
    elapsed <- system.time(
      for (i in seq_len(n)) {
        f()
      }
    )[["elapsed"]]
    rows[[length(rows) + 1L]] <<- data.frame(
      task = name,
      batch = batch,
      iterations = n,
      seconds = elapsed,
      seconds_per_call = elapsed / n
    )
  }
}
measure("installed_R_native_evaluation", 5000L, native)
measure("independent_R_reference_evaluation", 1000L, function() {
  reference_objective(p)
})
measure("resident_R_native_fit", 20L, function() {
  fit <- fit_annual(d, start = exp(p), likelihood = "ss3")
  stopifnot(fit$convergence == 0, abs(fit$value + 5.47158940955820) < 1e-8)
})
saveRDS(d, file.path(root, "data.rds"))
child <- file.path(root, "fit-child.R")
writeLines(
  c(
    'library(RuSSt)',
    'd <- readRDS(".local/benchmark-noisy/data.rds")',
    'f <- fit_annual(d, start=exp(c(6.5,-.5)), likelihood="ss3")',
    'stopifnot(f$convergence == 0, abs(f$value + 5.47158940955820) < 1e-8)'
  ),
  child
)
measure("fresh_R_process_native_fit", 5L, function() {
  status <- system2(
    file.path(R.home("bin"), "Rscript"),
    child,
    stdout = file.path(root, "R-process.log"),
    stderr = file.path(root, "R-process.log")
  )
  stopifnot(status == 0)
})
for (mode in c("fixed", "fit")) {
  run <- file.path(root, mode)
  dir.create(run, showWarnings = FALSE)
  file.copy(
    list.files("inst/extdata/ss3-noisy-fit", "\\.ss$", full.names = TRUE),
    run,
    overwrite = TRUE
  )
  command <- normalizePath(".local/ss3/ss3")
  execute <- function() {
    old <- setwd(run)
    on.exit(setwd(old))
    unlink("Report.sso")
    status <- system2(
      command,
      if (mode == "fixed") c("-nohess", "-stopph", "0") else "-nohess",
      stdout = "run.log",
      stderr = "run.log"
    )
    stopifnot(
      status == 0,
      any(grepl("Run has completed", readLines("run.log"), fixed = TRUE))
    )
    line <- readLines("ss3.par", n = 1)
    objective <- as.numeric(sub(
      ".*Objective function value = ([^ ]+).*",
      "\\1",
      line
    ))
    target <- if (mode == "fixed") native() else -5.47158940955820
    stopifnot(abs(objective - target) < 1e-8)
  }
  measure(paste0("fresh_SS3_process_", mode), 5L, execute)
}
raw <- do.call(rbind, rows)
write.csv(raw, file.path(root, "raw.csv"), row.names = FALSE)
summary <- do.call(
  rbind,
  lapply(split(raw, raw$task), function(x) {
    data.frame(
      task = x$task[1],
      median_ms = median(x$seconds_per_call) * 1000,
      q25_ms = unname(quantile(x$seconds_per_call, .25)) * 1000,
      q75_ms = unname(quantile(x$seconds_per_call, .75)) * 1000
    )
  })
)
write.csv(summary, file.path(root, "summary.csv"), row.names = FALSE)
capture.output(
  sessionInfo(),
  Sys.info(),
  file = file.path(root, "environment.txt")
)
print(summary, row.names = FALSE)
