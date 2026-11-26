# Development-only builder; committed inputs are the replay contract.
# Requires r4ss 1.44.0 and the pinned Simple inputs from ss3-reference.sh.
library(r4ss)
stopifnot(as.character(packageVersion("r4ss")) == "1.44.0")
# Refuse a modified baseline; SS3 overwrites ss3.par, which is not read here.
manifest <- utils::read.table("docs/ss3-sha256.txt", stringsAsFactors = FALSE)
for (name in c("data.ss", "control.ss", "starter.ss")) {
  file <- file.path(".local/ss3/Simple", name)
  sha <- strsplit(system2("shasum", c("-a", "256", file), stdout = TRUE), " ")[[
    1
  ]][1]
  stopifnot(sha == manifest$V1[manifest$V2 == paste0("Simple/", name)])
}
d <- SS_readdat(".local/ss3/Simple/data.ss", verbose = FALSE)
c <- SS_readctl(".local/ss3/Simple/control.ss", datlist = d, verbose = FALSE)
d$Comments <- "#C RuSSt fixed F fixture; derived from pinned SS3 Simple; CC0"
d$styr <- 2000
d$endyr <- 2001
d$spawn_month <- 7
d$Nsexes <- d$Ngenders <- 1
d$Nfleets <- 2
d$fleetinfo <- d$fleetinfo[1:2, ]
d$fleetnames <- d$fleetnames[1:2]
d$surveytiming <- c(-1, 1)
d$units_of_catch <- c(1, 1)
d$areas <- c(1, 1)
d$fleetinfo$units <- 1
d$catch <- data.frame(
  year = 2000:2001,
  seas = 1,
  fleet = 1,
  catch = 1000,
  catch_se = 0.1
)
d$CPUEinfo <- d$CPUEinfo[1:2, ]
d$CPUEinfo$Units <- 1
d$CPUEinfo$SD_Report <- 0
d$CPUE <- data.frame(
  year = 2000:2001,
  seas = 7,
  index = 2,
  obs = 1000,
  se_log = 0.2
)
d$use_lencomp <- 0
d$lencomp <- NULL
d$len_info <- d$len_info[1:2, ]
d$N_agebins <- 0
d$agebin_vector <- numeric()
d$N_ageerror_definitions <- 0
d$ageerror <- NULL
d$agecomp <- NULL
d$age_info <- d$age_info[1:2, ]
d$use_MeanSize_at_Age_obs <- 0
d$MeanSize_at_Age_obs <- NULL
c$Comments <- d$Comments
c$Block_Design[[1]][] <- 2000
c$Nsexes <- 1
c$Nfleets <- 2
c$fleetnames <- d$fleetnames
c$EmpiricalWAA <- 1
c$maturity_option <- 5
c$First_Mature_Age <- 3
c$MG_parms <- c$MG_parms[!grepl("Mal", rownames(c$MG_parms)), ]
c$MG_parms$PHASE <- -99
c$MG_parms$PR_type <- 0
c$SR_function <- 4
c$SR_parms$INIT[1] <- 7
c$SR_parms$PHASE <- -99
c$SR_parms$PR_type <- 0
c$do_recdev <- 0
c$recdev_adv <- 0
c$max_bias_adj <- 0
c$F_Method <- 2
c$F_ballpark_year <- -2000
c$F_setup <- c(0.3, -1, 0)
c$Q_options <- c$Q_options[1, , drop = FALSE]
c$Q_options$extra_se <- 0
c$Q_parms <- c$Q_parms[1, , drop = FALSE]
c$Q_parms$INIT <- -1
c$Q_parms$PHASE <- -99
c$size_selex_types <- c$size_selex_types[1:2, ]
c$size_selex_types[,] <- 0
c$age_selex_types <- c$age_selex_types[1:2, ]
c$size_selex_parms <- NULL
c$age_selex_parms <- c$age_selex_parms[1:4, ]
c$age_selex_parms$INIT <- c(2, 40, 2, 40)
c$age_selex_parms$PHASE <- -99
c$more_stddev_reporting <- 0
c$lambdas <- NULL
c$N_lambdas <- 0
out <- "inst/extdata/ss3-fished"
SS_writedat(d, file.path(out, "data.ss"), overwrite = TRUE, verbose = FALSE)
SS_writectl(c, file.path(out, "control.ss"), overwrite = TRUE, verbose = FALSE)
# Correct a stale r4ss label: SS3 option 5 reads empirical fecundity.
ctlfile <- file.path(out, "control.ss")
ctltext <- readLines(ctlfile)
ctltext <- sub(
  "5=disabled",
  "5=read fecundity from wtatage.ss",
  ctltext,
  fixed = TRUE
)
writeLines(ctltext, ctlfile)
weights <- 0.2 + 0.1 * (0:40)
fecundity <- weights * as.numeric(0:40 >= 3)
rows <- lapply(c(-2, -1, 0, 1, 2), function(f) {
  c(-2000, 1, 1, 1, 1, f, if (f == -2) fecundity else weights)
})
writeLines(
  c(
    "40 # maximum age",
    "# year season sex growth_pattern birth_season fleet; ages 0:40",
    vapply(rows, function(x) paste(x, collapse = " "), character(1)),
    paste(c(-9999, rep(0, 46)), collapse = " ")
  ),
  file.path(out, "wtatage.ss")
)
# Preserve complete starter syntax, remove random bootstrap and prior contributions.
s <- readLines(".local/ss3/Simple/starter.ss")
s <- sub("^1 #_N_bootstraps", "0 #_N_bootstraps", s)
s <- sub("^1 #_prior_like", "0 #_prior_like", s)
s <- sub("^1969 #_minyr_sdreport", "2000 #_minyr_sdreport", s)
s <- sub("^2011 #_maxyr_sdreport", "2001 #_maxyr_sdreport", s)
s <- sub("^-1 #_seed", "123 #_seed", s)
s <- sub("^2 #_depl_basis", "1 #_depl_basis", s)
s <- sub("^0 #_Compatibility", "1 #_Compatibility", s)
writeLines(s, file.path(out, "starter.ss"))
# Benchmarks disabled; forecast=-1 needs no subsequent controls.
writeLines(
  c(
    "0 # benchmarks disabled",
    "2 # MSY method (unused)",
    "0.4 # SPR target (unused)",
    "0.4 # biomass target (unused)",
    "0 0 0 0 0 0 0 0 0 0 # benchmark years (unused)",
    "1 # relative F basis (unused)",
    "-1 # no forecast"
  ),
  file.path(out, "forecast.ss")
)
# Normalize generated trailing whitespace without changing any input tokens.
for (file in list.files(out, pattern = "\\.ss$", full.names = TRUE)) {
  writeLines(trimws(readLines(file), which = "right"), file)
}
