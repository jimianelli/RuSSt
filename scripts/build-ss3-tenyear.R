# Deterministic token-preserving adaptation of the committed one-year fixture.
source("tests/testthat/helper-ss3-fished.R")
source("tests/testthat/helper-ss3-tenyear.R")
out <- "inst/extdata/ss3-tenyear"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
for (name in c(
  "control.ss",
  "data.ss",
  "starter.ss",
  "forecast.ss",
  "wtatage.ss"
)) {
  text <- readLines(file.path("inst/extdata/ss3-fished", name))
  if (name == "control.ss") {
    row <- which(grepl("#_F_setup", text, fixed = TRUE))
    stopifnot(length(row) == 1L)
    f <- ss3_tenyear_data()$F
    details <- paste(1, 2000:2010, 1, f, 0.2, -1)
    text <- c(
      text[seq_len(row - 1L)],
      "0.3 -1 11 #_F_setup",
      details,
      text[seq.int(row + 1L, length(text))]
    )
  }
  if (name == "data.ss") {
    text <- sub("^2001 #_endyr", "2010 #_endyr", text)
    replace_table <- function(text, header, rows) {
      start <- which(startsWith(text, header))
      stopifnot(length(start) == 1L)
      end <- which(startsWith(text, "-9999") & seq_along(text) > start)[1]
      c(text[seq_len(start)], rows, text[seq.int(end, length(text))])
    }
    text <- replace_table(
      text,
      "#_year\tseason\tfleet\tcatch\tcatch_se",
      paste(2000:2010, 1, 1, 1000, 0.2)
    )
    text <- replace_table(
      text,
      "#_year\tseas\tindex\tobs\tse_log",
      paste(2000:2010, 7, 2, 1000, 0.2)
    )
  }
  if (name == "starter.ss") {
    text <- sub("^2001 #_maxyr_sdreport", "2010 #_maxyr_sdreport", text)
  }
  writeLines(trimws(text, which = "right"), file.path(out, name))
}
