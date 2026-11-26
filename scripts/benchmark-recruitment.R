# Requires installed RuSSt, pinned SS3 and completed fixture comparisons.
library(RuSSt)
source("tests/testthat/helper-ss3-fished.R")
source("tests/testthat/helper-ss3-tenyear.R")
source("tests/testthat/helper-bh.R")
source("tests/testthat/helper-recruitment.R")
d <- ss3_recruitment_fit_data("inst/extdata/ss3-recruitment-fit/data.ss")
p <- c(6.5, -.5)
root <- ".local/benchmark-recruitment"
dir.create(root, recursive = TRUE, showWarnings = FALSE)
input <- list(
  c(
    d$M,
    exp(p),
    d$timing,
    d$index_epsilon,
    d$steepness,
    d$spawning_epsilon,
    d$sigma_R
  ),
  d$F,
  d$weight,
  d$maturity,
  d$selectivity,
  d$catch_obs,
  d$index_obs,
  d$recruitment_deviations,
  d$recruitment_bias,
  d$log_sd
)
writeLines(
  vapply(
    input,
    function(v) {
      paste(
        format(v, digits = 17, scientific = TRUE, trim = TRUE),
        collapse = " "
      )
    },
    ""
  ),
  file.path(root, "input.txt")
)
expected <- annual_model(p, d, likelihood = "ss3")$objective
reference <- reference_recruitment(d, p)
reference_objective <- sum(
  .5 *
    ((log(1.1 * d$catch_obs) - log(reference$catch + .1 * d$catch_obs)) / .2)^2
) +
  sum(.5 * (log(d$index_obs / reference$index) / .2)^2 + log(.2)) +
  reference$recruitment_nll
stopifnot(abs(reference_objective - expected) < 1e-9)
core <- "src/rust/target/release/examples/benchmark"
status <- system2(
  core,
  file.path(root, "input.txt"),
  stdout = file.path(root, "core.csv"),
  stderr = file.path(root, "core-check.txt")
)
stopifnot(status == 0)
checks <- read.csv(file.path(root, "core-check.txt"), header = FALSE)
stopifnot(
  abs(checks$V2[1] - expected) < 1e-9,
  abs(checks$V2[2] - recruitment_gradient(p, d, likelihood = "ss3")[1]) < 1e-8
)
rows <- list(read.csv(file.path(root, "core.csv")))
measure <- function(name, n, f) {
  f()
  for (batch in 1:5) {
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
measure("installed_R_native_evaluation", 1000L, function() {
  annual_model(p, d, likelihood = "ss3")$objective
})
measure("installed_R_native_gradient", 500L, function() {
  recruitment_gradient(p, d, likelihood = "ss3")
})
for (method in c("analytic", "finite_difference")) {
  measure(paste0("resident_R_fit_", method), 1L, function() {
    f <- fit_recruitment(
      d,
      start = exp(p),
      likelihood = "ss3",
      gradient = method
    )
    stopifnot(f$convergence == 0, abs(f$value + 150.970549175279) < 1e-7)
  })
}
saveRDS(d, file.path(root, "data.rds"))
child <- file.path(root, "fit-child.R")
writeLines(
  c(
    'library(RuSSt)',
    'd<-readRDS(".local/benchmark-recruitment/data.rds")',
    'f<-fit_recruitment(d,start=exp(c(6.5,-.5)),likelihood="ss3")',
    'stopifnot(f$convergence==0, abs(f$value+150.970549175279)<1e-7)'
  ),
  child
)
measure("fresh_R_process_analytic_fit", 1L, function() {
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
    list.files("inst/extdata/ss3-recruitment-fit", "\\.ss$", full.names = TRUE),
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
    value <- as.numeric(sub(
      ".*Objective function value = ([^ ]+).*",
      "\\1",
      line
    ))
    target <- if (mode == "fixed") expected else -150.970549175279
    stopifnot(abs(value - target) < 1e-7)
  }
  measure(paste0("fresh_SS3_process_", mode), 1L, execute)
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
