library(RuSSt)
source("tests/testthat/helper-ss3-fished.R")
source("tests/testthat/helper-ss3-tenyear.R")
source("tests/testthat/helper-bh.R")
source("tests/testthat/helper-recruitment.R")
source("tests/testthat/helper-survey.R")
source("scripts/ss3-report.R")
run <- ".local/ss3/Survey"
stopifnot(any(grepl(
  "Run has completed",
  readLines(file.path(run, "run.log")),
  fixed = TRUE
)))
r <- readLines(file.path(run, "Report.sso"), warn = FALSE)
stopifnot(grepl("#V3.30.26.00;", r[1], fixed = TRUE))
section <- function(marker, header) ss3_section(r, marker, header)
n <- section("NUMBERS_AT_AGE report:35", "Area Bio_Pattern Sex")
c <- section("CATCH_AT_AGE report:40", "Area Fleet Sex")
catch <- section("CATCH report:15", "Fleet Fleet_Name")
i <- section("INDEX_2 report:22 annual", "Fleet Fleet_name")
s <- section("TIME_SERIES report:16  BioSmry_age:_1  Continuous_F", "Area Yr")
start <- grep("^Yr SpawnBio ", r)
block <- r[seq.int(start, length(r))]
block <- block[seq_len(which(!nzchar(trimws(block)))[1] - 1L)]
sr <- read.table(
  text = paste(
    c(block[1], grep("^20[0-9][0-9] ", block, value = TRUE)),
    collapse = "\n"
  ),
  header = TRUE,
  check.names = FALSE
)
years <- 2000:2099
n <- n[n$Yr %in% years & n[["Beg/Mid"]] == "B" & n$Era == "TIME", ]
c <- c[c$Yr %in% years & c$Era == "TIME", ]
catch <- catch[catch$Yr %in% years, ]
s <- s[s$Yr %in% years, ]
stopifnot(
  nrow(n) == 100L,
  nrow(c) == 100L,
  nrow(i) == 100L,
  nrow(sr) == 100L,
  all(n$Yr == years),
  all(c$Yr == years),
  all(catch$Yr == years),
  all(i$Yr == years),
  all(sr$Yr == years),
  all(s$Yr == years),
  all(n$Sex == 1),
  all(n$Area == 1),
  all(c$Fleet == 1),
  all(c$Type == "dead"),
  all(i$Fleet == 2),
  all(i$Time == years + .25)
)
d <- ss3_survey_data()
stopifnot(
  max(abs(sr$biasadjuster - d$recruitment_bias)) < 1e-12,
  max(abs(sr$dev - d$recruitment_deviations)) < 1e-12
)
summary <- readLines(file.path(run, "ss_summary.sso"))
loss <- as.numeric(strsplit(
  grep("^Recruitment ", summary, value = TRUE),
  " +"
)[[1]][2])
# Reuse metric ordering with report values rather than an independent extraction order.
report <- list(
  numbers = as.matrix(n[, as.character(0:40)]),
  catch_age = as.matrix(c[, as.character(0:40)]),
  catch = catch$Exp,
  index = i$Exp,
  spawning = s$SpawnBio,
  recruitment = s$Recruit_0,
  recruitment_expected = sr$exp_recr,
  recruitment_produced = sr$pred_recr,
  catch_nll = catch$Like,
  index_nll = i[["Like+log(s)"]],
  recruitment_nll = loss
)
expected <- recruitment_metrics(report)
o <- annual_model(c(7, -1), d, likelihood = "ss3")
diff <- ss3_fished_difference(recruitment_metrics(o), expected)
write.csv(diff, file.path(run, "difference.csv"), row.names = FALSE)
stopifnot(all(diff$within_print_bound))
header <- readLines(file.path(run, "ss3.par"), n = 1)
objective <- as.numeric(sub(
  ".*Objective function value = ([^ ]+).*",
  "\\1",
  header
))
stopifnot(abs(o$objective - objective) < 1e-8)
reference <- "inst/extdata/ss3-survey/reference.csv"
if (identical(commandArgs(trailingOnly = TRUE), "--record")) {
  write.csv(expected, reference, row.names = FALSE)
  writeLines(header, "inst/extdata/ss3-survey/reference-objective.txt")
} else {
  frozen <- read.csv(reference)
  stopifnot(
    identical(frozen$metric, expected$metric),
    identical(frozen$year, expected$year),
    all(abs(frozen$value - expected$value) <= ss3_print_bound(frozen$value))
  )
}
cat(nrow(diff), "values within six-significant-digit report bounds.\n")
cat(
  "High-precision objective difference:",
  format(o$objective - objective, digits = 12),
  "\n"
)
