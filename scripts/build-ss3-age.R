# A deliberately narrow positive-bin multinomial test, derived from ten-year inputs.
out <- "inst/extdata/ss3-age"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
for (name in c(
  "control.ss",
  "data.ss",
  "starter.ss",
  "forecast.ss",
  "wtatage.ss"
)) {
  text <- readLines(file.path("inst/extdata/ss3-tenyear", name))
  if (name == "data.ss") {
    pos <- which(text == "0 #_N_agebins")
    stopifnot(length(pos) == 1L)
    block <- c(
      "2 #_N_agebins",
      "2 3 # age bins; lower and upper tails accumulate",
      "1 #_N_ageerror_definitions",
      paste((0:40) + .5, collapse = " "),
      paste(rep(.001, 41), collapse = " "),
      "# mintail addtocomp combsex compress error parm minN",
      "0 0 1 0 0 0 1",
      "0 0 1 0 0 0 1",
      "1 # Lbin_method",
      "2000 7 1 1 0 1 1 -1 100 0.6 0.4",
      "-9999 0 0 0 0 0 0 0 0 0 0"
    )
    text <- c(
      text[seq_len(pos - 1)],
      block,
      text[seq.int(pos + 1, length(text))]
    )
  }
  writeLines(text, file.path(out, name))
}
