# One bounded deterministic BH fixture; other inputs retain the ten-year lineage.
out <- "inst/extdata/ss3-bh"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
for (file in c(
  "control.ss",
  "data.ss",
  "starter.ss",
  "forecast.ss",
  "wtatage.ss"
)) {
  text <- readLines(file.path("inst/extdata/ss3-tenyear", file))
  if (file == "control.ss") {
    text <- sub("^4 #_Spawner-Recruitment", "3 #_Spawner-Recruitment", text)
    text <- sub("^0 # 0/1 to use steepness", "1 # 0/1 to use steepness", text)
    i <- grep("#_SR_BH_steep", text, fixed = TRUE)
    stopifnot(length(i) == 1L)
    text[i] <- "0.2 1 0.65 0.7 0.05 0 -99 0 0 0 0 0 0 0 #_SR_BH_steep"
  }
  writeLines(text, file.path(out, file))
}
