source("tests/testthat/helper-ss3-fished.R")
source("tests/testthat/helper-ss3-tenyear.R")
source("tests/testthat/helper-bh.R")
source("tests/testthat/helper-recruitment.R")
d <- ss3_recruitment_data()
years <- 2000:2099
out <- "inst/extdata/ss3-recruitment"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
replace_table <- function(text, header, rows) {
  i <- which(startsWith(text, header))
  stopifnot(length(i) == 1L)
  j <- which(startsWith(text, "-9999") & seq_along(text) > i)[1]
  c(text[seq_len(i)], rows, text[seq.int(j, length(text))])
}
for (file in c(
  "control.ss",
  "data.ss",
  "starter.ss",
  "forecast.ss",
  "wtatage.ss"
)) {
  text <- readLines(file.path("inst/extdata/ss3-bh", file))
  if (file == "control.ss") {
    first <- grep("#do_recdev:", text, fixed = TRUE)
    last <- first + 4L
    controls <- c(
      "1 #do_recdev: supplied zero-sum devvector",
      "2000 # first main dev",
      "2099 # last main dev",
      "-1 # fixed recdev phase",
      "1 # read 13 advanced options",
      "0 # no early devs",
      "-4 # early phase",
      "-4 # forecast phase",
      "1 # forecast lambda",
      "2000 # last no bias",
      "2010 # first full bias",
      "2089 # last full bias",
      "2099 # first recent no bias",
      ".8 # max bias",
      "0 # no cycle",
      "-5 # lower dev",
      "5 # upper dev",
      "100 # supplied deviations",
      paste(years, format(d$recruitment_deviations, digits = 17, trim = TRUE))
    )
    text <- c(
      text[seq_len(first - 1L)],
      controls,
      text[seq.int(last + 1L, length(text))]
    )
    i <- grep("#_F_setup", text, fixed = TRUE)
    text <- c(
      text[seq_len(i - 1L)],
      "0.3 -1 100 #_F_setup",
      paste(1, years, 1, d$F, .2, -1),
      text[seq.int(i + 12L, length(text))]
    )
  }
  if (file == "data.ss") {
    text <- sub("^2010 #_endyr", "2099 #_endyr", text)
    text <- replace_table(
      text,
      "#_year\tseason\tfleet\tcatch\tcatch_se",
      paste(years, 1, 1, 1000, .2)
    )
    text <- replace_table(
      text,
      "#_year\tseas\tindex\tobs\tse_log",
      paste(years, 7, 2, 1000, .2)
    )
  }
  if (file == "starter.ss") {
    text <- sub("^2010 #_maxyr_sdreport", "2099 #_maxyr_sdreport", text)
  }
  writeLines(text, file.path(out, file))
}
write.csv(
  data.frame(
    spawning_year = years,
    deviation = d$recruitment_deviations,
    bias = d$recruitment_bias
  ),
  file.path(out, "deviations.csv"),
  row.names = FALSE
)
