library(RuSSt)
source("tests/testthat/helper-ss3-fished.R")
source("tests/testthat/helper-ss3-tenyear.R")
source("tests/testthat/helper-bh.R")
source("scripts/ss3-report.R")
run <- ".local/ss3/BHFit"
stopifnot(any(grepl(
  "Run has completed",
  readLines(file.path(run, "run.log")),
  fixed = TRUE
)))
par <- readLines(file.path(run, "ss3.par"))
stopifnot(grepl("Number of parameters = 2 ", par[1], fixed = TRUE))
value <- function(label) {
  i <- match(paste0("# ", label, ":"), par)
  stopifnot(!is.na(i))
  as.numeric(par[i + 1])
}
ss3_parameters <- c(value("SRparm[1]"), value("Q_parm[1]"))
ss3_objective <- as.numeric(sub(
  ".*Objective function value = ([^ ]+).*",
  "\\1",
  par[1]
))
max_gradient <- as.numeric(sub(
  ".*Maximum gradient component = ([^ ]+).*",
  "\\1",
  par[1]
))
stopifnot(max_gradient < 1e-4, max(abs(ss3_parameters - c(7, -1))) < 1e-6)
report <- readLines(file.path(run, "Report.sso"), warn = FALSE)
stopifnot(grepl("#V3.30.26.00;", report[1], fixed = TRUE))
catch <- ss3_section(report, "CATCH report:15", "Fleet Fleet_Name")
catch <- catch[catch$Yr %in% 2000:2010, ]
index <- ss3_section(report, "INDEX_2 report:22 annual", "Fleet Fleet_name")
stopifnot(nrow(catch) == 11L, nrow(index) == 11L, all(index$Yr == 2000:2010))
d <- ss3_bh_fit_data("inst/extdata/ss3-bh-fit/data.ss")
fit <- fit_annual(d, start = exp(c(6.5, -.5)), likelihood = "ss3")
stopifnot(fit$convergence == 0, max(abs(fit$par - c(7, -1))) < 1e-6)
hessian <- stats::optimHess(fit$par, function(p) {
  annual_model(p, d, likelihood = "ss3")$objective
})
eigenvalues <- eigen(hessian, symmetric = TRUE)$values
stopifnot(min(eigenvalues) > 0)
row <- function(metric, year, value, tolerance) {
  data.frame(
    metric = metric,
    year = year,
    value = as.numeric(value),
    tolerance = tolerance
  )
}
expected <- rbind(
  row("log_r0", NA_integer_, ss3_parameters[1], 1e-6),
  row("log_q", NA_integer_, ss3_parameters[2], 1e-6),
  row("objective", NA_integer_, ss3_objective, 1e-8),
  row("catch_prediction", 2000:2010, catch$Exp, ss3_print_bound(catch$Exp)),
  row("index_prediction", 2000:2010, index$Exp, ss3_print_bound(index$Exp))
)
actual <- c(fit$par, fit$value, fit$prediction$catch, fit$prediction$index)
diff <- data.frame(
  expected,
  native = unname(actual),
  difference = unname(actual) - expected$value
)
stopifnot(all(abs(diff$difference) <= diff$tolerance))
utils::write.csv(diff, file.path(run, "fit-difference.csv"), row.names = FALSE)
reference <- "inst/extdata/ss3-bh-fit/reference.csv"
if (identical(commandArgs(trailingOnly = TRUE), "--record")) {
  utils::write.csv(expected, reference, row.names = FALSE)
  writeLines(
    c(
      par[1],
      "# SRparm[1]:",
      format(ss3_parameters[1], digits = 15),
      "# Q_parm[1]:",
      format(ss3_parameters[2], digits = 15)
    ),
    file.path(dirname(reference), "reference-fit.txt")
  )
} else {
  stopifnot(isTRUE(all.equal(
    expected,
    utils::read.csv(reference),
    tolerance = 0
  )))
}
print(diff[1:3, ], row.names = FALSE, digits = 12)
cat("22 fitted catch/index predictions also agree at printed precision.\n")
cat("Local Hessian eigenvalues:", format(eigenvalues, digits = 10), "\n")
cat(
  "Two shared fitted parameters only; no uncertainty or gradient parity claim.\n"
)
