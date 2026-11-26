library(RuSSt)
source("tests/testthat/helper-ss3-fished.R")
source("tests/testthat/helper-ss3-tenyear.R")
source("scripts/ss3-report.R")
run <- ".local/ss3/TenYear"
lines <- readLines(file.path(run, "Report.sso"), warn = FALSE)
catch <- ss3_section(lines, "CATCH report:15", "Fleet Fleet_Name")
index <- ss3_section(lines, "INDEX_2 report:22 annual", "Fleet Fleet_name")
catch <- catch[catch$Yr %in% 2000:2010, ]
stopifnot(
  nrow(catch) == 11L,
  nrow(index) == 11L,
  all(as.integer(catch$Yr) == 2000:2010),
  all(index$Yr == 2000:2010),
  all(catch$Mult == 1),
  all(catch$se == .2),
  all(index$SE == .2)
)
summary <- readLines(file.path(run, "ss_summary.sso"))
summary_value <- function(label) {
  x <- grep(paste0("^", label, " "), summary, value = TRUE)
  stopifnot(length(x) == 1L)
  as.numeric(strsplit(x, "[[:space:]]+")[[1]][2])
}
row <- function(metric, year, value) {
  data.frame(metric = metric, year = year, age = NA_integer_, value = value)
}
expected <- rbind(
  row("catch_term", 2000:2010, catch$Like),
  row("index_term", 2000:2010, index[["Like+log(s)"]]),
  row("catch_total", NA_integer_, summary_value("Catch")),
  row("index_total", NA_integer_, summary_value("Survey")),
  row("objective_total", NA_integer_, summary_value("TOTAL_LogL"))
)
d <- ss3_tenyear_data()
o <- annual_model(c(7, -1), d, likelihood = "ss3")
actual <- rbind(
  row("catch_term", 2000:2010, o$catch_nll),
  row("index_term", 2000:2010, o$index_nll),
  row("catch_total", NA_integer_, o$components["catch"]),
  row("index_total", NA_integer_, o$components["index"]),
  row("objective_total", NA_integer_, o$objective)
)
# Summary rows have no year; compare with an explicit sentinel only for key checks.
keys_actual <- actual
keys_expected <- expected
keys_actual$year[is.na(keys_actual$year)] <- keys_expected$year[is.na(
  keys_expected$year
)] <- 0L
diff <- ss3_fished_difference(keys_actual, keys_expected)
print(
  diff[diff$metric %in% c("catch_total", "index_total", "objective_total"), ],
  row.names = FALSE,
  digits = 8
)
cat(
  "22 individual terms also pass; maximum bound fraction =",
  max(abs(diff$difference) / diff$bound),
  "\n"
)
utils::write.csv(
  diff,
  file.path(run, "likelihood-difference.csv"),
  row.names = FALSE
)
stopifnot(all(diff$within_print_bound))
reference <- "inst/extdata/ss3-tenyear/reference-likelihood.csv"
if (identical(commandArgs(trailingOnly = TRUE), "--record")) {
  utils::write.csv(expected, reference, row.names = FALSE)
} else {
  stopifnot(isTRUE(all.equal(
    expected,
    utils::read.csv(reference, colClasses = c(age = "integer")),
    tolerance = 0
  )))
}
cat(
  "Positive retained-catch and lognormal-index likelihood terms/totals agree at report precision.\n"
)
