source("tests/testthat/helper-ss3-fished.R")
source("tests/testthat/helper-ss3-tenyear.R")
source("tests/testthat/helper-bh.R")
source("tests/testthat/helper-recruitment.R")
d <- ss3_recruitment_data()
truth <- reference_recruitment(d, c(7, -1))
# Deterministic nonzero residuals; no RNG-version dependency.
observed_catch <- truth$catch * exp(.2 * sin(seq_len(100) * 1.7))
observed_index <- truth$index * exp(.2 * cos(seq_len(100) * 1.3))
out <- "inst/extdata/ss3-recruitment-fit"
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
  text <- readLines(file.path("inst/extdata/ss3-recruitment", file))
  if (file == "control.ss") {
    text[grep(
      "#_SR_LN(R0)",
      text,
      fixed = TRUE
    )] <- "3 31 6.5 10.3 10 0 1 0 0 0 0 0 0 0 #_SR_LN(R0)"
    text[grep(
      "#_LnQ_base_SURVEY1(2)",
      text,
      fixed = TRUE
    )] <- "-7 5 -.5 0 1 0 1 0 0 0 0 0 0 0 #_LnQ_base_SURVEY1(2)"
    text <- sub("^-1 # fixed recdev phase", "1 # fitted recdev phase", text)
    i <- grep("100 # supplied deviations", text, fixed = TRUE)
    text[i + seq_len(100)] <- paste(2000:2099, 0)
  }
  if (file == "data.ss") {
    text <- replace_table(
      text,
      "#_year\tseason\tfleet\tcatch\tcatch_se",
      paste(
        2000:2099,
        1,
        1,
        format(observed_catch, digits = 17, trim = TRUE),
        .2
      )
    )
    text <- replace_table(
      text,
      "#_year\tseas\tindex\tobs\tse_log",
      paste(
        2000:2099,
        7,
        2,
        format(observed_index, digits = 17, trim = TRUE),
        .2
      )
    )
  }
  writeLines(text, file.path(out, file))
}
write.csv(
  data.frame(
    spawning_year = 2000:2099,
    generating_deviation = d$recruitment_deviations,
    generating_catch = truth$catch,
    generating_index = truth$index,
    catch_observed = observed_catch,
    index_observed = observed_index
  ),
  file.path(out, "observations.csv"),
  row.names = FALSE
)
