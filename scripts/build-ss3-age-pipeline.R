source("tests/testthat/helper-age-pipeline.R")
for (name in names(ss3_age_pipeline_specs())) {
  spec <- ss3_age_pipeline_specs()[[name]]
  out <- file.path("inst/extdata/ss3-age-pipeline", name)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  for (file in c(
    "control.ss",
    "data.ss",
    "starter.ss",
    "forecast.ss",
    "wtatage.ss"
  )) {
    text <- readLines(file.path("inst/extdata/ss3-tenyear", file))
    if (file == "data.ss") {
      pos <- which(text == "0 #_N_agebins")
      stopifnot(length(pos) == 1L)
      block <- c(
        "4 #_N_agebins",
        "1 3 6 10",
        "1 #_N_ageerror_definitions",
        paste((0:40) + .5 + spec$bias, collapse = " "),
        paste(rep(spec$sd, 41), collapse = " "),
        "# mintail addtocomp combsex compress error parm minN",
        paste(0, spec$add, 1, 0, 0, 0, spec$min_n),
        "0 0 1 0 0 0 1",
        "1 # Lbin_method",
        "2000 7 1 1 0 1 1 -1 100 .1 .2 .4 .3",
        "-9999 0 0 0 0 0 0 0 0 0 0 0 0"
      )
      text <- c(
        text[seq_len(pos - 1)],
        block,
        text[seq.int(pos + 1, length(text))]
      )
    }
    if (file == "control.ss") {
      pos <- which(text == "-9999 1 0 # terminator")
      stopifnot(length(pos) == 1L)
      if (spec$mult != 1) {
        text <- append(text, paste(5, 1, spec$mult), after = pos - 1L)
      }
      pos <- which(text == "-9999 0 0 0 0 # terminator")
      stopifnot(length(pos) == 1L)
      if (spec$lambda != 1) {
        text <- append(text, paste(5, 1, 1, spec$lambda, 0), after = pos - 1L)
      }
    }
    writeLines(text, file.path(out, file))
  }
}
