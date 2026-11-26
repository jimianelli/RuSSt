library(RuSSt)
source("tests/testthat/helper-ss3-fished.R")
source("tests/testthat/helper-ss3-tenyear.R")
source("tests/testthat/helper-bh.R")
source("tests/testthat/helper-recruitment.R")
source("scripts/ss3-report.R")
run <- ".local/ss3/RecruitmentFit"
stopifnot(any(grepl(
  "Run has completed",
  readLines(file.path(run, "run.log")),
  fixed = TRUE
)))
par <- readLines(file.path(run, "ss3.par"))
value <- function(label) {
  i <- match(paste0("# ", label, ":"), par)
  stopifnot(!is.na(i))
  as.numeric(strsplit(trimws(par[i + 1L]), " +")[[1]])
}
p <- c(value("SRparm[1]"), value("Q_parm[1]"))
dev <- value("recdev1")
objective <- as.numeric(sub(
  ".*Objective function value = ([^ ]+).*",
  "\\1",
  par[1]
))
max_gradient <- as.numeric(sub(
  ".*Maximum gradient component = ([^ ]+).*",
  "\\1",
  par[1]
))
stopifnot(length(dev) == 100L, abs(sum(dev)) < 1e-8, max_gradient < 1e-4)
d <- ss3_recruitment_fit_data("inst/extdata/ss3-recruitment-fit/data.ss")
fit <- fit_recruitment(d, start = exp(c(6.5, -.5)), likelihood = "ss3")
stopifnot(fit$convergence == 0)
common_data <- d
common_data$recruitment_deviations <- dev
common <- annual_model(p, common_data, likelihood = "ss3")
r <- readLines(file.path(run, "Report.sso"), warn = FALSE)
stopifnot(grepl("#V3.30.26.00;", r[1], fixed = TRUE))
c <- ss3_section(r, "CATCH report:15", "Fleet Fleet_Name")
c <- c[c$Yr %in% 2000:2099, ]
i <- ss3_section(r, "INDEX_2 report:22 annual", "Fleet Fleet_name")
stopifnot(
  nrow(c) == 100L,
  nrow(i) == 100L,
  all(c$Yr == 2000:2099),
  all(i$Yr == 2000:2099)
)
summary <- readLines(file.path(run, "ss_summary.sso"))
rec_loss <- as.numeric(strsplit(
  grep("^Recruitment ", summary, value = TRUE),
  " +"
)[[1]][2])
row <- function(metric, value, tolerance, year = 0L) {
  data.frame(metric, year, value, tolerance)
}
expected <- rbind(
  row("log_r0", p[1], 1e-5),
  row("log_q", p[2], 1e-5),
  row("deviation", dev, 1e-5, 2000:2099),
  row("fitted_objective", objective, 1e-8),
  row("catch", c$Exp, ss3_print_bound(c$Exp), 2000:2099),
  row("index", i$Exp, ss3_print_bound(i$Exp), 2000:2099),
  row("catch_loss", c$Like, ss3_print_bound(c$Like), 2000:2099),
  row(
    "index_loss",
    i[["Like+log(s)"]],
    ss3_print_bound(i[["Like+log(s)"]]),
    2000:2099
  ),
  row("recruitment_loss", rec_loss, ss3_print_bound(rec_loss)),
  row("common_objective", objective, 1e-8)
)
actual <- c(
  fit$par[1:2],
  fit$deviations,
  fit$value,
  common$catch,
  common$index,
  common$catch_nll,
  common$index_nll,
  common$recruitment_nll,
  common$objective
)
diff <- data.frame(
  expected,
  native = unname(actual),
  difference = unname(actual) - expected$value
)
write.csv(diff, file.path(run, "difference.csv"), row.names = FALSE)
stopifnot(all(abs(diff$difference) <= diff$tolerance))
reference <- "inst/extdata/ss3-recruitment-fit/reference.csv"
if (identical(commandArgs(trailingOnly = TRUE), "--record")) {
  write.csv(expected, reference, row.names = FALSE)
  writeLines(par[1], "inst/extdata/ss3-recruitment-fit/reference-objective.txt")
} else {
  frozen <- read.csv(reference)
  stopifnot(
    identical(expected$metric, frozen$metric),
    identical(expected$year, frozen$year),
    all(abs(expected$value - frozen$value) <= frozen$tolerance)
  )
}
cat(nrow(diff), "shared-fit/common-point values pass.\n")
cat("Max deviation estimate difference:", max(abs(fit$deviations - dev)), "\n")
cat("Fitted objective difference:", fit$value - objective, "\n")
cat("SS3 reported max gradient:", max_gradient, "\n")
cat("Native optimizer calls:", fit$counts, "\n")
