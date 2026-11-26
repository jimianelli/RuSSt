library(RuSSt)
source("tests/testthat/helper-ss3-fished.R")
source("tests/testthat/helper-ss3-tenyear.R")
source("scripts/ss3-report.R")
run <- ".local/ss3/Age"
stopifnot(any(grepl(
  "Run has completed",
  readLines(file.path(run, "run.log")),
  fixed = TRUE
)))
report <- readLines(file.path(run, "Report.sso"), warn = FALSE)
stopifnot(grepl("#V3.30.26.00;", report[1], fixed = TRUE))
fit <- ss3_section(report, "FIT_AGE_COMPS report:28", "Fleet Fleet_Name")
stopifnot(
  nrow(fit) == 1L,
  fit$Yr == 2000,
  fit$Fleet == 1,
  fit$Nsamp_in == 100,
  fit$Nsamp_adj == 100
)
lines <- readLines(file.path(run, "CompReport.sso"), warn = FALSE)
pos <- match("Composition_Database", lines)
stopifnot(!is.na(pos))
# Only the two full bin rows; the following row is an unrelated metadata footer.
bins <- utils::read.table(
  text = paste(lines[(pos + 1L):(pos + 3L)], collapse = "\n"),
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
stopifnot(
  all(bins$Kind == "AGE"),
  all(bins$Fleet == 1),
  all(bins$Yr == 2000),
  all(bins$Nsamp_adj == 100),
  all(bins$Nsamp_in == 100),
  identical(bins$Bin, 2:3)
)
o <- annual_model(c(7, -1), ss3_tenyear_data(), likelihood = "ss3")
p <- c(sum(o$catch_age[1, 1:3]), sum(o$catch_age[1, 4:41]))
p <- p / sum(p)
observed <- c(.6, .4)
value <- multinomial_nll(observed, p, 100)
row <- function(metric, value, age = NA_integer_) {
  data.frame(metric = metric, year = 2000L, age = age, value = value)
}
expected <- rbind(
  row("age_observed", bins$Obs, 2:3),
  row("age_predicted", bins$Exp, 2:3),
  row("age_terms", bins$Like, 2:3),
  row("age_total", fit$Like)
)
actual <- rbind(
  row("age_observed", observed, 2:3),
  row("age_predicted", p, 2:3),
  row("age_terms", 100 * observed * log(observed / p), 2:3),
  row("age_total", value)
)
diff <- ss3_fished_difference(actual, expected)
names(diff)[names(diff) == "rust"] <- "comparison"
print(diff, row.names = FALSE, digits = 9)
stopifnot(all(diff$within_print_bound))
utils::write.csv(diff, file.path(run, "age-difference.csv"), row.names = FALSE)
reference <- "inst/extdata/ss3-age/reference.csv"
if (identical(commandArgs(trailingOnly = TRUE), "--record")) {
  utils::write.csv(expected, reference, row.names = FALSE)
} else {
  stopifnot(isTRUE(all.equal(
    expected,
    utils::read.csv(reference),
    tolerance = 0
  )))
}
cat(
  "Narrow positive-bin age likelihood and transformed predicted bins agree at SS3 report precision.\n"
)
