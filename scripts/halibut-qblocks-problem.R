# Explicit SS3 cumulative block design, not an inferred fit to SS3 predictions.
halibut_qblocks_problem <- function(root, report_file) {
  d <- r4ss::SS_readdat(
    file.path(root, "original/halibut.dat"),
    verbose = FALSE
  )
  c <- r4ss::SS_readctl(
    file.path(root, "original/halibut.ctl"),
    datlist = d,
    verbose = FALSE
  )
  lines <- readLines(report_file, warn = FALSE)
  stopifnot(grepl("#V3.30.26.00;", lines[1], fixed = TRUE))
  i <- ss3_section(lines, "INDEX_2 report:22 annual", "Fleet Fleet_name")
  stopifnot(
    nrow(i) == 146L,
    all(i$Use == 1),
    all(i$SuprPer == "_"),
    c$N_lambdas == 0,
    all(c$Q_parms$Block_Fxn == 3),
    all(c$Q_options$extra_se == 0),
    all(c$Q_options$biasadj == 0),
    all(c$Q_options$float == 0)
  )
  key <- function(y, f) paste(y, f, sep = "/")
  idx <- match(key(i$Yr, i$Fleet), key(d$CPUE$year, d$CPUE$index))
  stopifnot(!anyNA(idx), all(i$SE == d$CPUE$se_log[idx]))
  pars <- rbind(c$Q_parms[, 1:7], c$Q_parms_tv[, 1:7])
  stopifnot(
    nrow(pars) == 114L,
    all(pars$PR_type %in% c(0, 6)),
    all(pars$INIT[1:2] == -7.5),
    all(pars$INIT[-(1:2)] == 0)
  )
  x <- matrix(0, nrow(i), nrow(pars))
  offset <- 2L
  for (g in 1:2) {
    fleet <- c$Q_options$fleet[g]
    x[i$Fleet == fleet, g] <- 1
    b <- matrix(c$Block_Design[[c$Q_parms$Block[g]]], ncol = 2, byrow = TRUE)
    for (j in seq_len(nrow(b))) {
      rows <- which(i$Fleet == fleet & i$Yr >= b[j, 1] & i$Yr <= b[j, 2])
      if (length(rows)) x[rows, offset + seq_len(j)] <- 1
    }
    offset <- offset + nrow(b)
  }
  stopifnot(offset == 114L)
  precision <- ifelse(pars$PR_type == 6, 1 / pars$PR_SD^2, 0)
  list(
    design = x,
    base = i$Vuln_bio + 1e-6,
    observed = d$CPUE$obs[idx],
    sd = d$CPUE$se_log[idx],
    start = pars$INIT,
    lower = pars$LO,
    upper = pars$HI,
    mean = pars$PRIOR,
    precision = precision,
    labels = rownames(pars),
    index = i,
    coefficient_bound = ss3_print_bound(i$Vuln_bio)
  )
}
