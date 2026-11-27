if (!requireNamespace("r4ss", quietly = TRUE)) {
  stop("The local external-case preflight requires the existing r4ss package.")
}
root <- ".local/external/iphc-2019-cw-long"
original <- file.path(root, "original")
d <- r4ss::SS_readdat(file.path(original, "halibut.dat"), verbose = FALSE)
c <- r4ss::SS_readctl(
  file.path(original, "halibut.ctl"),
  datlist = d,
  verbose = FALSE
)
stopifnot(
  d$styr == 1888,
  d$endyr == 2019,
  d$nseas == 1,
  d$Nsexes == 2,
  d$Nages == 30,
  d$N_areas == 1,
  d$Nfleets == 6,
  sum(d$fleetinfo$type == 1) == 5,
  sum(d$fleetinfo$type == 3) == 1,
  c$F_Method == 1,
  c$N_GP == 1,
  c$N_platoon == 1,
  c$EmpiricalWAA == 1
)
profile <- data.frame(
  feature = c(
    "start_year",
    "end_year",
    "sexes",
    "ages_including_plus",
    "catch_fleets",
    "surveys",
    "areas",
    "annual_seasons",
    "spawning_month",
    "F_method",
    "growth_model",
    "stock_recruit",
    "recdev_mode",
    "block_designs",
    "full_native_fit"
  ),
  value = c(
    d$styr,
    d$endyr,
    d$Nsexes,
    d$Nages + 1,
    5,
    1,
    d$N_areas,
    d$nseas,
    d$spawn_month,
    c$F_Method,
    c$GrowthModel,
    c$SR_function,
    c$do_recdev,
    c$N_Block_Designs,
    1
  )
)
write.csv(profile, file.path(root, "configuration.csv"), row.names = FALSE)
write.csv(d$fleetinfo, file.path(root, "fleets.csv"), row.names = FALSE)
cat(
  "Configured local IPHC 2019 coastwide-long input profile: two sexes, five catch fleets, Pope fishing.\n"
)
