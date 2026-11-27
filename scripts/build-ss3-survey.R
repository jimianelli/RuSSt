out <- "inst/extdata/ss3-survey"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
for (file in c(
  "control.ss",
  "data.ss",
  "starter.ss",
  "forecast.ss",
  "wtatage.ss"
)) {
  text <- readLines(file.path("inst/extdata/ss3-recruitment", file))
  if (file == "control.ss") {
    i <- grep("#_AgeSel_P_1_SURVEY1(2)", text, fixed = TRUE)
    stopifnot(length(i) == 1L)
    text[i] <- "0 40 5 5 99 0 -99 0 0 0 0 0 0 0 #_AgeSel_P_1_SURVEY1(2)"
  }
  if (file == "data.ss") {
    i <- which(startsWith(text, "#_year\tseas\tindex\tobs\tse_log"))
    stopifnot(length(i) == 1L)
    text[i + seq_len(100)] <- paste(2000:2099, 4, 2, 1000, .2)
  }
  writeLines(text, file.path(out, file))
}
