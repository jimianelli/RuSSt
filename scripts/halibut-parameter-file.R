# Read the native model's full original-order parameter vector from ADMB output.
halibut_parameter_file <- function(path) {
  lines <- readLines(path)
  vector <- function(label) {
    i <- match(paste0("# ", label, ":"), lines)
    stopifnot(!is.na(i))
    scan(text = lines[i + 1], quiet = TRUE)
  }
  family <- function(name, n) {
    vapply(
      seq_len(n),
      function(i) vector(paste0(name, "[", i, "]")),
      numeric(1)
    )
  }
  p <- c(
    family("MGparm", 22),
    family("SRparm", 6),
    family("Q_parm", 114),
    family("selparm", 299),
    vector("recdev_early"),
    vector("recdev1"),
    vector("Fcast_recruitments")
  )
  stopifnot(length(p) == 606)
  p
}
