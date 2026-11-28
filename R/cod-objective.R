#' Read the supported Pacific cod input configuration
#' @param path Directory containing the original Pacific cod data, control
#'   and starter files. The files are read without modification.
#' @return A prepared `russt_cod` object with original starts, bounds, phases,
#'   observations and native objective packet. The 207 historical slots contain
#'   178 active entries for the original case; 15 unused forecast slots are omitted.
#' @details This uses the configuration-specific r4ss 1.44 input adapter. It
#'   supports only the guarded annual 1977--2026, one-sex Richards/Pope-hybrid
#'   cod configuration. Growth, selection, initialization, recruitment and the
#'   historical objective subsequently run in Rust. It does not calculate
#'   uncertainty or forecasts. Use [fit_pacific_cod()] for estimation and
#'   [cod_gradient()] for reverse derivatives.
#' @export
read_pacific_cod <- function(path) {
  if (!requireNamespace('r4ss', quietly = TRUE)) stop('read_pacific_cod requires r4ss.')
  d <- r4ss::SS_readdat(file.path(path, 'BSPcod26_14.dat'), verbose = FALSE)
  c <- r4ss::SS_readctl(file.path(path, 'MODEL_26.1.ctl'), datlist = d, verbose = FALSE)
  stopifnot(d$styr == 1977, d$endyr == 2026, d$nseas == 1, d$Nsubseasons == 2,
    d$spawn_month == 1, d$Nsexes == 1, d$Nages == 14, d$N_areas == 1,
    d$Nfleets == 2, c$GrowthModel == 2, c$Growth_Age_for_L1 == 1.5,
    c$Growth_Age_for_L2 == 999, c$Exp_Decay == -999, c$CV_Growth_Pattern == 0,
    c$N_GP == 1, c$N_platoon == 1, c$F_Method == 3, c$F_iter == 5,
    c$maxF == 3, c$SR_function == 3, c$Use_steep_init_equi == 0,
    all(c$size_selex_types$Pattern == 24), all(c$age_selex_types$Pattern == 0),
    all(d$len_info$mintailcomp == -1), all(d$age_info$mintailcomp == -1),
    all(d$len_info$addtocomp == 1e-6), all(d$age_info$addtocomp == 1e-6),
    all(d$len_info$CompError == 0), all(d$age_info$CompError == 0),
    all(d$CPUE$seas == 7), all(d$CPUEinfo$Errtype == 0),
    all(d$CPUEinfo$Units == 0), all(d$agecomp$Seas[d$agecomp$FltSvy > 0] == 7),
    c$MainRdevYrFirst == 1977, c$MainRdevYrLast == 2026,
    c$N_Read_recdevs == 0, c$do_recdev == 1,
    all(d$lencomp$Gender == 0), all(d$agecomp$Gender == 0),
    all(d$lencomp$Part == 0), all(d$agecomp$Part == 0))
  stopifnot(identical(as.numeric(d$agebin_vector), as.numeric(0:12)),
    identical(as.numeric(d$lbin_vector), seq(4.5, 119.5, 5)),
    identical(as.numeric(d$lbin_vector_pop), c(.001, seq(.5, 119.5, 1))),
    c$maturity_option == 1, c$fecundity_option == 1, c$First_Mature_Age == 1,
    c$SD_add_to_LAA == 0, c$hermaphroditism_option == 0,
    c$MG_parms$dev_link[2] == 5, c$MG_parms$dev_link[4] == 5,
    c$MG_parms$dev_minyr[2] == 2000, c$MG_parms$dev_maxyr[2] == 2026,
    c$MG_parms$dev_minyr[4] == 2000, c$MG_parms$dev_maxyr[4] == 2026,
    all(c$size_selex_types$Male == 0), all(c$size_selex_types$Discard == 0))
  stopifnot(d$N_environ_variables == 0, d$N_sizefreq_methods == 0,
    d$use_MeanSize_at_Age_obs == 0,
    all(c$lambdas$like_comp == 7 & c$lambdas$value == 0),
    all(c$MG_parms[['env_var&link']] == 0), all(c$SR_parms[['env_var&link']] == 0),
    all(c$size_selex_parms[['env_var&link']] == 0),
    all(c$Q_parms[['env_var&link']] == 0), all(c$Q_parms$dev_link == 0),
    all(c$Q_parms$Block == 0), nrow(c$Q_options) == 1,
    c$Q_options$link == 1, c$Q_options$extra_se == 1,
    c$Q_options$biasadj == 0, c$Q_options$float == 0,
    all(c$MG_parms$Block == 0),
    c$MG_parms$INIT[14] == 1, c$MG_parms$INIT[15] == .5,
    all(c$MG_parms_tv$INIT[c(2, 4)] == 0),
    c$size_selex_parms_tv$INIT[4] == 0, c$SR_parms$INIT[5] == 0, all(c$MG_parms$dev_link[-c(2, 4)] == 0),
    all(c$SR_parms$dev_link == 0), all(c$SR_parms$Block[-4] == 0),
    c$SR_parms$Block[4] == 1,
    c$SR_parms$Block_Fxn[4] == 1,
    all(c$size_selex_parms$Block[c(1, 3)] == 4),
    all(c$size_selex_parms$Block_Fxn[c(1, 3)] == 2),
    all(c$size_selex_parms$Block[-c(1, 3)] == 0),
    all(c$size_selex_parms$dev_link[-9] == 0),
    all(d$len_info$minsamplesize == 1), all(d$age_info$minsamplesize == 1),
    all(c$Variance_adjustment_list$Factor %in% c(4, 5)),
    c$size_selex_parms$dev_link[9] == 2,
    c$size_selex_parms$dev_minyr[9] == 1982,
    c$size_selex_parms$dev_maxyr[9] == 2026)
  select <- function(x) x[, c('LO', 'HI', 'INIT', 'PHASE'), drop = FALSE]
  mg <- rbind(c$MG_parms[, 1:7], c$MG_parms_tv[, 1:7])
  sr <- rbind(c$SR_parms[, 1:7], c$SR_parms_tv[, 1:7])
  sel <- rbind(c$size_selex_parms[, 1:7], c$size_selex_parms_tv[, 1:7])
  stopifnot(nrow(mg) == 19, nrow(sr) == 6, nrow(sel) == 16,
    all(mg$PR_type == 0), all(sr$PR_type == 0), all(sel$PR_type == 0),
    all(c$Q_parms$PR_type == 0), all(c$init_F$PR_type == 0))
  rec <- data.frame(LO = c$min_rec_dev, HI = c$max_rec_dev, INIT = 0,
    PHASE = ifelse(1963:2026 < 1977, c$recdev_early_phase, c$recdev_phase),
    row.names = paste0('recdev_', 1963:2026))
  dev <- data.frame(LO = -10, HI = 10, INIT = 0,
    PHASE = c(rep(c$MG_parms$dev_PH[2], 27), rep(c$MG_parms$dev_PH[4], 27),
              rep(c$size_selex_parms$dev_PH[9], 45)),
    row.names = c(paste0('L1_dev_', 2000:2026), paste0('K_dev_', 2000:2026),
                  paste0('survey_width_dev_', 1982:2026)))
  pars <- rbind(select(mg), select(sr), select(c$init_F), select(c$Q_parms),
                select(sel), rec, dev)
  catches <- vapply(1977:2026, function(y) d$catch$catch[d$catch$year == y & d$catch$fleet == 1], numeric(1))
  sd <- vapply(1977:2026, function(y) d$catch$catch_se[d$catch$year == y & d$catch$fleet == 1], numeric(1))
  eq <- d$catch[d$catch$year < 1977, ]
  stopifnot(nrow(eq) == 1, eq$fleet == 1, all(catches > 0), all(sd > 0))
  idx <- d$CPUE[d$CPUE$index > 0, ]
  stopifnot(all(idx$index == 2))
  indices <- cbind(idx$year - 1977, idx$obs, idx$se_log)
  v <- c$Variance_adjustment_list
  lf <- af <- rep(1, 2)
  lf[v$Fleet[v$Factor == 4]] <- v$Value[v$Factor == 4]
  af[v$Fleet[v$Factor == 5]] <- v$Value[v$Factor == 5]
  lc <- d$lencomp[d$lencomp$FltSvy > 0, ]
  ac <- d$agecomp[d$agecomp$FltSvy > 0, ]
  stopifnot(all(lc$Seas == ifelse(lc$FltSvy == 1, 1, 7)))
  stopifnot(all(lc$Nsamp > 0), all(ac$Nsamp > 0),
    all(idx$year %in% 1977:2026), all(lc$Yr %in% 1977:2026),
    all(ac$Yr %in% 1977:2026))
  lengths <- cbind(lc$Yr - 1977, lc$FltSvy - 1, pmax(1, lc$Nsamp * lf[lc$FltSvy]), as.matrix(lc[, -(1:6)]))
  ages <- cbind(ac$Yr - 1977, ac$FltSvy - 1, pmax(1, ac$Nsamp * af[ac$FltSvy]), ac$Ageerr - 1,
    match(ac$Lbin_lo, d$lbin_vector_pop) - 1, match(ac$Lbin_hi, d$lbin_vector_pop) - 1,
    as.matrix(ac[, -(1:9)]))
  errors <- lapply(1:2, function(i) {
    mean <- as.numeric(d$ageerror[2 * i - 1L, ])
    if (all(mean == -1)) mean <- 0:14 + .5
    normal_error_key(mean, as.numeric(d$ageerror[2 * i, ]), d$agebin_vector[-1])
  })
  soft <- cbind(sel$LO, sel$HI, as.numeric(sel$PHASE > 0))
  starter <- readLines(file.path(path, 'starter.ss'), warn = FALSE)
  softline <- starter[grepl('soft_bounds:', starter, fixed = TRUE)]
  stopifnot(length(softline) == 1)
  softflag <- scan(text = sub('#.*', '', softline), quiet = TRUE)
  packet <- c(nrow(indices), nrow(lengths), nrow(ages), catches, sd,
              eq$catch, eq$catch_se, t(indices), t(lengths), t(ages),
              unlist(lapply(errors, function(x) as.double(t(x)))), t(soft))
  stopifnot(nrow(pars) == 207, all(is.finite(packet)))
  structure(list(start = stats::setNames(pars$INIT, rownames(pars)), lower = pars$LO,
    upper = pars$HI, phase = pars$PHASE, packet = as.double(packet),
    controls = c(c$init_F$INIT, c$last_early_yr_nobias_adj, c$first_yr_fullbias_adj,
      c$last_yr_fullbias_adj, c$first_recent_yr_nobias_adj, c$max_bias_adj,
      as.integer(c$recdev_early_phase >= 0), as.integer(c$recdev_phase >= 0), softflag),
    counts = c(index = nrow(indices), length = nrow(lengths), age = nrow(ages)),
    observations = list(index = idx, length = lc, age = ac)), class = 'russt_cod')
}

.cod_parameters <- function(p) {
  dev <- matrix(0, 50, 3)
  dev[24:50, 1] <- p[109:135]
  dev[24:50, 2] <- p[136:162]
  dev[6:50, 3] <- p[163:207]
  list(growth = p[1:19], recruitment = p[20:25], initial_f = p[26], q = p[27:28],
       selection = p[29:44], recruitment_deviations = p[45:108], deviations = dev)
}

#' Evaluate the complete historical objective of the supported Pacific cod case
#' @param model Prepared input from [read_pacific_cod()].
#' @param parameters The full 207-slot historical parameter vector. Defaults
#'   to original control starts; fixed values must be preserved and the main
#'   recruitment deviation vector must sum to zero.
#' @return Objective components, index/length/age predictions and individual
#'   composition/catch losses. The population, biology and objective run in Rust.
#' @details This evaluates the supported case only, with unit observation
#'   lambdas, no parameter priors, the input's normal deviation penalties and
#'   selection soft boundaries. Forecast-only parameters and calculations are
#'   excluded. Use [cod_gradient()] and [fit_pacific_cod()] for native
#'   derivatives and fitting. The objective excludes ADMB's tiny optimizer
#'   boundary barrier, which contributes to its printed gradients. Call
#'   [cod_hessian()] for local curvature in the feasible parameter directions.
#'   Annual and halibut gradients use different model structures.
#' @export
cod_objective <- function(model, parameters = model$start) {
  p <- .checked_cod_parameters(model, parameters)
  cfg <- model$controls
  cfg[1] <- p$initial_f
  n <- model$counts
  nout <- as.integer(12 + n[1] + n[2] * 24 + n[3] * 13 + n[2] + n[3] + 50)
  o <- .C(C_russt_cod_objective, as.integer(length(model$packet)), model$packet,
    as.double(p$growth), as.double(p$selection), as.double(t(p$deviations)),
    as.double(p$recruitment), as.double(p$recruitment_deviations), as.double(p$q),
    as.double(cfg), nout, result = double(nout), status = integer(1))
  if (o$status != 0L) stop('Native cod objective rejected parameters or numerical result.')
  at <- 0L
  take <- function(n) { v <- o$result[at + seq_len(n)]; at <<- at + n; v }
  components <- stats::setNames(take(12), c('catch', 'equilibrium_catch', 'index',
    'length', 'age', 'recruitment', 'initial_regime', 'parameter_deviations',
    'soft_bounds', 'prior', 'crash', 'total'))
  result <- list(value = unname(components['total']), components = components,
    index = take(n[1]), length_prediction = matrix(take(n[2] * 24), n[2], 24, byrow = TRUE),
    age_prediction = matrix(take(n[3] * 13), n[3], 13, byrow = TRUE),
    length_nll = take(n[2]), age_nll = take(n[3]), catch_nll = take(50))
  stopifnot(at == nout)
  result
}

.checked_cod_parameters <- function(model, parameters) {
  if (!inherits(model, 'russt_cod') || !is.numeric(parameters) ||
      length(parameters) != 207L || any(!is.finite(parameters))) {
    stop('Supply a prepared Pacific cod model and its 207 historical parameters.')
  }
  active <- model$phase > 0
  if (any(parameters[!active] != model$start[!active]) ||
      any(parameters[active] < model$lower[active] | parameters[active] > model$upper[active]) ||
      abs(sum(parameters[59:108])) > 1e-7) {
    stop('Preserve fixed values, active bounds and the main recruitment zero-sum constraint.')
  }
  .cod_parameters(parameters)
}

#' Predict the supported Pacific cod population from prepared original inputs
#' @inheritParams cod_objective
#' @return The native population and generated biology returned by
#'   [cod_population()]. No SS3-generated state is required.
#' @details This is a fixed-parameter prediction entry point, not a fit.
#' @export
cod_predict <- function(model, parameters = model$start) {
  p <- .checked_cod_parameters(model, parameters)
  catches <- model$packet[3 + seq_len(50)]
  cod_population(p$growth, p$selection, p$deviations, p$recruitment,
    p$recruitment_deviations, catches, p$initial_f,
    bias_ramp = model$controls[2:6], bias_active = as.logical(model$controls[7:8]))
}
