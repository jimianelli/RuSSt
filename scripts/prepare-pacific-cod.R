# Inputs are parsed only to profile/stage this configuration; Rust kernels
# are called by pacific-cod-analysis.R for all new calculations.
root <- '.local/external/ebspcod'
d <- r4ss::SS_readdat(file.path(root, 'original/BSPcod26_14.dat'), verbose = FALSE)
c <- r4ss::SS_readctl(file.path(root, 'original/MODEL_26.1.ctl'), datlist = d, verbose = FALSE)
stopifnot(d$styr == 1977, d$endyr == 2026, d$nseas == 1, d$Nages == 14,
          d$Nsexes == 1, d$N_areas == 1, d$Nfleets == 2, c$F_Method == 3,
          c$F_iter == 5, c$GrowthModel == 2, c$N_GP == 1, c$N_platoon == 1,
          all(c$size_selex_types$Pattern == 24), all(c$age_selex_types$Pattern == 0),
          all(d$len_info$mintailcomp == -1), all(d$age_info$mintailcomp == -1),
          all(d$len_info$addtocomp == 1e-6), all(d$age_info$addtocomp == 1e-6),
          all(d$len_info$CompError == 0), all(d$age_info$CompError == 0))
saveRDS(list(d = d, c = c), file.path(root, 'parsed.rds'))
for (run in c('initial', 'full-ss3')) {
  dest <- file.path(root, run)
  dir.create(dest, showWarnings = FALSE)
  files <- c('BSPcod26_14.dat', 'MODEL_26.1.ctl', 'starter.ss', 'forecast.ss', 'ss3')
  stopifnot(all(file.copy(file.path(root, 'original', files), dest, overwrite = TRUE)))
}
