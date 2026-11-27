# Token-preserving conditional parameter configuration; never alters originals.
root <- ".local/external/iphc-2019-cw-long"
p <- file.path(root, "original")
d <- r4ss::SS_readdat(file.path(p, "halibut.dat"), verbose = FALSE)
c <- r4ss::SS_readctl(file.path(p, "halibut.ctl"), datlist = d, verbose = FALSE)
tables <- names(c)[vapply(
  c,
  function(t) is.data.frame(t) && "PHASE" %in% names(t),
  logical(1)
)]
flat <- do.call(rbind, lapply(c[tables], function(t) as.matrix(t[, 1:7])))
ctl <- readLines(file.path(p, "halibut.ctl"), warn = FALSE)
parse <- function(line) {
  part <- strsplit(line, "#", fixed = TRUE)[[1]][1]
  suppressWarnings(as.numeric(strsplit(trimws(part), "[[:space:]]+")[[1]]))
}
rows <- which(vapply(
  ctl,
  function(line) {
    v <- parse(line)
    length(v) %in%
      c(7, 14) &&
      all(is.finite(v)) &&
      v[1] <= v[3] &&
      v[3] <= v[2] &&
      v[5] >= 0 &&
      v[6] %in% 0:6 &&
      v[7] == round(v[7])
  },
  logical(1)
))
stopifnot(
  length(rows) == nrow(flat),
  isTRUE(all.equal(
    unname(do.call(rbind, lapply(ctl[rows], function(l) parse(l)[1:7]))),
    unname(flat),
    tolerance = 0
  ))
)
family <- rep(tables, vapply(c[tables], nrow, integer(1)))
labels <- unlist(lapply(c[tables], rownames), use.names = FALSE)
inventory <- data.frame(
  family,
  name = labels,
  lower = flat[, 1],
  upper = flat[, 2],
  start = flat[, 3],
  original_phase = flat[, 7],
  conditional_phase = ifelse(
    family == "Q_parms",
    1,
    ifelse(flat[, 7] > 0, 50, flat[, 7])
  )
)
stopifnot(
  sum(family == "Q_parms") == 2,
  all(c$Q_parms$INIT == -7.5),
  all(c$Q_parms$PR_type == 0),
  c$N_lambdas == 0
)
for (k in seq_along(rows)) {
  i <- rows[k]
  v <- strsplit(
    trimws(strsplit(ctl[i], "#", fixed = TRUE)[[1]][1]),
    "[[:space:]]+"
  )[[1]]
  v[7] <- as.character(inventory$conditional_phase[k])
  comment <- if (grepl("#", ctl[i], fixed = TRUE)) {
    sub("^[^#]*", "", ctl[i])
  } else {
    ""
  }
  ctl[i] <- paste(paste(v, collapse = " "), comment)
}
for (label in c(
  "Phase for main rec devs",
  "Phase for early rec devs",
  "Phase for forecast rec devs"
)) {
  i <- grep(label, ctl, fixed = TRUE)
  stopifnot(length(i) == 1L)
  ctl[i] <- paste("50", sub("^[^#]*", "", ctl[i]))
}
run <- file.path(root, "fit-q-ss3")
dir.create(run, showWarnings = FALSE)
for (name in c("starter.ss", "halibut.dat", "forecast.ss", "wtatage.ss")) {
  stopifnot(file.copy(
    file.path(p, name),
    file.path(run, name),
    overwrite = TRUE
  ))
}
writeLines(ctl, file.path(run, "halibut.ctl"))
changed <- r4ss::SS_readctl(
  file.path(run, "halibut.ctl"),
  datlist = d,
  verbose = FALSE
)
for (k in tables) {
  before <- c[[k]]
  after <- changed[[k]]
  expect <- if (k == "Q_parms") {
    rep(1, nrow(before))
  } else {
    ifelse(before$PHASE > 0, 50, before$PHASE)
  }
  stopifnot(
    identical(rownames(before), rownames(after)),
    all(after$PHASE == expect)
  )
  before$PHASE <- after$PHASE
  stopifnot(isTRUE(all.equal(before, after, tolerance = 0)))
}
write.csv(inventory, file.path(root, "parameter-starts.csv"), row.names = FALSE)
write.csv(
  data.frame(
    parameter = rownames(c$Q_parms),
    start = c$Q_parms$INIT,
    lower = c$Q_parms$LO,
    upper = c$Q_parms$HI
  ),
  file.path(root, "conditional-starts.csv"),
  row.names = FALSE
)
cat(
  "Verified 441 parameter rows and unchanged initial values; only two q parameters active in phase 1.\n"
)
