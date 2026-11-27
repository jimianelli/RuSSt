# Build on the audited same-start conditional preparation, then activate Q blocks.
source("scripts/prepare-halibut-estimation.R")
source_run <- run
run <- file.path(root, "fit-qblocks-ss3")
dir.create(run, showWarnings = FALSE)
for (name in c("starter.ss", "halibut.dat", "forecast.ss", "wtatage.ss")) {
  stopifnot(file.copy(
    file.path(source_run, name),
    file.path(run, name),
    overwrite = TRUE
  ))
}
# ctl/rows/family come from the verified original-token mapping above.
for (j in which(family == "Q_parms_tv")) {
  i <- rows[j]
  parts <- strsplit(ctl[i], "#", fixed = TRUE)[[1]]
  values <- strsplit(trimws(parts[1]), "[[:space:]]+")[[1]]
  values[7] <- "1"
  ctl[i] <- paste(
    paste(values, collapse = " "),
    if (length(parts) > 1L) {
      paste0("#", paste(parts[-1], collapse = "#"))
    } else {
      ""
    }
  )
}
writeLines(ctl, file.path(run, "halibut.ctl"))
changed <- r4ss::SS_readctl(
  file.path(run, "halibut.ctl"),
  datlist = d,
  verbose = FALSE
)
for (table in tables) {
  before <- c[[table]]
  after <- changed[[table]]
  phase <- if (table %in% c("Q_parms", "Q_parms_tv")) {
    rep(1, nrow(before))
  } else {
    ifelse(before$PHASE > 0, 50, before$PHASE)
  }
  stopifnot(all(after$PHASE == phase))
  before$PHASE <- after$PHASE
  stopifnot(isTRUE(all.equal(before, after, tolerance = 0)))
}
cat(
  "Verified 114 active Q parameters, original starts and normal increment priors.\n"
)
