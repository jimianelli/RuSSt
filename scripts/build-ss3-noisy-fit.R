# Fixed independent log-scale perturbations of the committed perfect-data fixture.
source("tests/testthat/helper-ss3-fished.R")
source("tests/testthat/helper-ss3-tenyear.R")
source("tests/testthat/helper-bh.R")
base <- ss3_bh_fit_data("inst/extdata/ss3-bh-fit/data.ss")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(20261126)
z_c <- rnorm(11)
z_i <- rnorm(11)
catch <- base$catch_obs * exp(.2 * z_c)
index <- base$index_obs * exp(.2 * z_i)
out <- "inst/extdata/ss3-noisy-fit"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
for (file in c(
  "control.ss",
  "data.ss",
  "starter.ss",
  "forecast.ss",
  "wtatage.ss"
)) {
  text <- readLines(file.path("inst/extdata/ss3-bh-fit", file))
  if (file == "data.ss") {
    replace <- function(text, header, values, fleet, month) {
      i <- which(startsWith(text, header))
      stopifnot(length(i) == 1L)
      j <- which(startsWith(text, "-9999") & seq_along(text) > i)[1]
      c(
        text[seq_len(i)],
        paste(
          2000:2010,
          month,
          fleet,
          format(values, digits = 17, scientific = FALSE, trim = TRUE),
          .2
        ),
        text[seq.int(j, length(text))]
      )
    }
    text <- replace(text, "#_year\tseason\tfleet\tcatch\tcatch_se", catch, 1, 1)
    text <- replace(text, "#_year\tseas\tindex\tobs\tse_log", index, 2, 7)
  }
  writeLines(text, file.path(out, file))
}
utils::write.csv(
  data.frame(
    year = 2000:2010,
    catch_base = base$catch_obs,
    index_base = base$index_obs,
    catch_z = z_c,
    index_z = z_i,
    catch_observed = catch,
    index_observed = index
  ),
  file.path(out, "noise.csv"),
  row.names = FALSE
)
