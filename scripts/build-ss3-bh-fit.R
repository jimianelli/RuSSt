library(RuSSt)
source("tests/testthat/helper-ss3-fished.R")
source("tests/testthat/helper-ss3-tenyear.R")
source("tests/testthat/helper-bh.R")
x <- ss3_bh_data()
truth <- annual_model(c(7, -1), x, likelihood = "ss3")
out <- "inst/extdata/ss3-bh-fit"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
for (file in c(
  "control.ss",
  "data.ss",
  "starter.ss",
  "forecast.ss",
  "wtatage.ss"
)) {
  text <- readLines(file.path("inst/extdata/ss3-bh", file))
  if (file == "control.ss") {
    i <- grep("#_SR_LN(R0)", text, fixed = TRUE)
    stopifnot(length(i) == 1L)
    text[i] <- "3 31 6.5 10.3 10 0 1 0 0 0 0 0 0 0 #_SR_LN(R0)"
    i <- grep("#_LnQ_base_SURVEY1(2)", text, fixed = TRUE)
    stopifnot(length(i) == 1L)
    text[i] <- "-7 5 -0.5 0 1 0 1 0 0 0 0 0 0 0 #_LnQ_base_SURVEY1(2)"
  }
  if (file == "data.ss") {
    replace <- function(text, header, values, fleet, month) {
      i <- which(startsWith(text, header))
      stopifnot(length(i) == 1L)
      j <- which(startsWith(text, "-9999") & seq_along(text) > i)[1]
      values <- format(values, digits = 17, scientific = FALSE, trim = TRUE)
      rows <- paste(2000:2010, month, fleet, values, .2)
      c(text[seq_len(i)], rows, text[seq.int(j, length(text))])
    }
    text <- replace(
      text,
      "#_year\tseason\tfleet\tcatch\tcatch_se",
      truth$catch,
      1,
      1
    )
    text <- replace(text, "#_year\tseas\tindex\tobs\tse_log", truth$index, 2, 7)
  }
  writeLines(text, file.path(out, file))
}
