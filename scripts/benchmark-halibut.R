# Run only after sh scripts/halibut-rust-fit.sh and the original full reference.
library(RuSSt)
source("scripts/ss3-report.R")
source("tests/testthat/helper-ss3-fished.R")
source("scripts/halibut-qblocks-problem.R")
root <- ".local/external/iphc-2019-cw-long"
out <- ".local/benchmark-halibut"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
exe <- normalizePath(".local/ss3/ss3", mustWork = TRUE)
checksum <- strsplit(
  readLines("docs/ss3-binary-sha256.txt"),
  "  ",
  fixed = TRUE
)[[1]][1]
actual <- strsplit(
  system2("shasum", c("-a", "256", shQuote(exe)), stdout = TRUE),
  "  ",
  fixed = TRUE
)[[1]][1]
stopifnot(identical(actual, checksum))
p <- halibut_qblocks_problem(
  root,
  file.path(root, "fit-qblocks-ss3/initial-Report.sso")
)
fit <- function() {
  fit_log_indices(
    p$start,
    p$design,
    p$base,
    p$observed,
    p$sd,
    p$lower,
    p$upper,
    p$mean,
    p$precision,
    likelihood = "ss3"
  )
}
reference <- fit()
stopifnot(reference$convergence == 0)
rows <- list()
record <- function(method, batch, seconds, parameters, gradient, converged) {
  rows[[length(rows) + 1L]] <<- data.frame(
    method,
    batch,
    seconds,
    parameters,
    gradient,
    converged
  )
  write.csv(do.call(rbind, rows), file.path(out, "raw.csv"), row.names = FALSE)
}
# Batch timing amortizes process.time resolution; preparation outside timing.
for (b in 1:5) {
  elapsed <- system.time(
    for (k in 1:100) {
      f <- fit()
    }
  )[["elapsed"]] /
    100
  stopifnot(f$convergence == 0, max(abs(f$par - reference$par)) < 1e-12)
  record("Rust 114, resident R", b, elapsed, 114, f$projected_gradient, TRUE)
}
saveRDS(p, file.path(out, "problem.rds"))
writeLines(
  c(
    'library(RuSSt)',
    'p <- readRDS(".local/benchmark-halibut/problem.rds")',
    'f <- fit_log_indices(p$start,p$design,p$base,p$observed,p$sd,p$lower,p$upper,p$mean,p$precision,likelihood="ss3")',
    'stopifnot(f$convergence == 0)'
  ),
  file.path(out, "fresh.R")
)
for (b in 1:5) {
  elapsed <- system.time(
    status <- system2(
      file.path(R.home("bin"), "Rscript"),
      file.path(out, "fresh.R"),
      stdout = file.path(out, "fresh.log"),
      stderr = file.path(out, "fresh.err")
    )
  )[["elapsed"]]
  stopifnot(status == 0)
  record(
    "Rust 114, fresh R",
    b,
    elapsed,
    114,
    reference$projected_gradient,
    TRUE
  )
}
inputs <- c(
  "starter.ss",
  "halibut.dat",
  "halibut.ctl",
  "forecast.ss",
  "wtatage.ss"
)
for (scope in c("114", "559")) {
  source <- file.path(
    root,
    if (scope == "114") "fit-qblocks-ss3" else "original"
  )
  run <- file.path(out, paste0("ss3-", scope))
  dir.create(run, recursive = TRUE, showWarnings = FALSE)
  stopifnot(all(file.copy(file.path(source, inputs), run, overwrite = TRUE)))
  # Original starter selects control-file initial values; never use generated par.
  stopifnot(all(
    tools::md5sum(file.path(source, inputs)) ==
      tools::md5sum(file.path(run, inputs))
  ))
  for (b in 1:3) {
    previous <- getwd()
    setwd(run)
    unlink(c("Report.sso", "ss3.par"))
    args <- c("-nohess", if (scope == "114") c("-stopph", "1"))
    elapsed <- system.time(
      status <- system2(
        exe,
        args,
        stdout = "benchmark.log",
        stderr = "benchmark.err"
      )
    )[["elapsed"]]
    setwd(previous)
    stopifnot(
      status == 0,
      any(grepl(
        "Run has completed",
        readLines(file.path(run, "benchmark.log")),
        fixed = TRUE
      ))
    )
    header <- readLines(file.path(run, "ss3.par"), n = 1)
    gradient <- as.numeric(sub(
      ".*Maximum gradient component = ([^ ]+).*",
      "\\1",
      header
    ))
    stopifnot(
      grepl(
        paste0("Number of parameters = ", scope, " "),
        header,
        fixed = TRUE
      ),
      is.finite(gradient)
    )
    objective <- as.numeric(sub(
      ".*Objective function value = ([^ ]+).*",
      "\\1",
      header
    ))
    stopifnot(
      abs(
        objective - if (scope == "114") 6008.52460081105 else -10.3383547682247
      ) <
        1e-7
    )
    record(
      paste0("SS3 ", scope, " , fresh process"),
      b,
      elapsed,
      as.integer(scope),
      gradient,
      gradient < 1e-4
    )
    cat(scope, b, elapsed, "seconds; gradient", gradient, "\n")
  }
}
x <- do.call(rbind, rows)
s <- do.call(
  rbind,
  lapply(split(x, x$method), function(d) {
    data.frame(
      method = d$method[1],
      parameters = d$parameters[1],
      batches = nrow(d),
      median_seconds = median(d$seconds),
      min_seconds = min(d$seconds),
      max_seconds = max(d$seconds),
      all_converged = all(d$converged)
    )
  })
)
write.csv(s, file.path(out, "summary.csv"), row.names = FALSE)
writeLines(
  c(
    capture.output(sessionInfo()),
    Sys.info(),
    paste("Recorded", Sys.time()),
    "SS3 v3.30.26; -nohess; no uncertainty calculation; same control-file starts.",
    "114: fixed SS3 population coefficients; native objective is index plus Q priors.",
    "SS3 114 does NOT meet configured gradient criterion; times are completion, not convergence times.",
    "559: SS3 only. Full native halibut objective absent; no full-fit speedup can be calculated."
  ),
  file.path(out, "environment.txt")
)
print(s, row.names = FALSE)
