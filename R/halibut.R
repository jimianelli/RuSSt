#' Read the supported 2019 coastwide-long halibut configuration
#'
#' @param path Directory containing `halibut.dat`, `halibut.ctl`, and
#'   `wtatage.ss`. Original files are read without modification.
#' @return A prepared `russt_halibut` object with original starts, bounds,
#'   phases, fixed observation arrays and a native data packet.
#' @details This is a configuration-specific experimental adapter, not a
#'   general SS3 reader. It requires the optional r4ss package. It supports
#'   annual January spawning/settlement, two sexes, empirical weights, five
#'   Pope fisheries, one survey, double-normal selection with sex offsets and
#'   cumulative blocks, fixed normal age error, combined/joint-sex multinomial
#'   observations with tail compression, and normal parameter priors.
#'   Forecasts, uncertainty and general SS3 options are not implemented.
#' @export
read_halibut <- function(path) {
  if (!requireNamespace("r4ss", quietly = TRUE)) {
    stop("read_halibut requires r4ss.")
  }
  d <- r4ss::SS_readdat(file.path(path, "halibut.dat"), verbose = FALSE)
  c <- r4ss::SS_readctl(
    file.path(path, "halibut.ctl"),
    datlist = d,
    verbose = FALSE
  )
  stopifnot(
    d$styr == 1888,
    d$endyr == 2019,
    d$nseas == 1,
    d$Nsexes == 2,
    d$N_areas == 1,
    d$Nfleets == 6,
    c$N_GP == 1,
    c$N_platoon == 1,
    c$SR_function == 3,
    d$use_lencomp == 0,
    all(d$fleetinfo$need_catch_mult == 0),
    all(c$size_selex_types$Pattern == 0),
    c$SR_parms$INIT[5] == 0,
    c$F_ballpark_year < d$styr,
    d$Nages == 30,
    d$spawn_month == 1,
    c$F_Method == 1,
    c$maxF == .8,
    c$EmpiricalWAA == 1,
    c$MainRdevYrFirst == 1925,
    c$MainRdevYrLast == 2013,
    c$recdev_early_start == 1859,
    c$do_recdev == 1,
    c$N_Read_recdevs == 0,
    c$N_lambdas == 0,
    identical(as.numeric(d$agebin_vector), as.numeric(2:25)),
    all(d$age_info$mintailcomp == .001),
    all(d$age_info$addtocomp == 1e-4),
    all(d$age_info$combine_M_F == 0),
    all(d$age_info$CompressBins == 0),
    all(d$age_info$CompError == 0),
    all(d$agecomp$Part == 0),
    all(d$agecomp$Gender %in% c(0, 3)),
    all(d$agecomp$Lbin_lo == -1),
    all(d$agecomp$Lbin_hi == -1),
    all(c$age_selex_parms$dev_link == 0),
    all(c$age_selex_parms[["env_var&link"]] == 0),
    all(c$age_selex_parms$Block_Fxn[c$age_selex_parms$Block > 0] == 3),
    all(c$Q_parms$Block_Fxn == 3),
    all(c$Q_options$extra_se == 0),
    all(c$Q_options$biasadj == 0),
    all(c$Q_options$float == 0)
  )
  stopifnot(
    identical(as.numeric(c$age_selex_types$Pattern), c(20, 20, 20, 20, 15, 20)),
    identical(as.numeric(c$age_selex_types$Male), c(3, 4, 0, 0, 0, 3)),
    all(c$age_selex_types$Discard == 0),
    c$age_selex_types$Special[5] == 4
  )
  keys <- c(
    "MG_parms",
    "SR_parms",
    "SR_parms_tv",
    "Q_parms",
    "Q_parms_tv",
    "age_selex_parms",
    "age_selex_parms_tv"
  )
  pars <- do.call(rbind, lapply(keys, function(k) c[[k]][, 1:7]))
  stopifnot(nrow(pars) == 441, all(pars$PR_type %in% c(0, 6)))
  recyears <- 1859:2023
  recphase <- ifelse(
    recyears < 1925,
    c$recdev_early_phase,
    ifelse(recyears <= 2013, c$recdev_phase, c$Fcast_recr_phase)
  )
  rp <- data.frame(
    LO = c$min_rec_dev,
    HI = c$max_rec_dev,
    INIT = 0,
    PRIOR = 0,
    PR_SD = 0,
    PR_type = 0,
    PHASE = recphase,
    row.names = paste0("recdev_", recyears)
  )
  pars <- rbind(pars, rp)
  years <- 1888:2019
  # Static linear parameter maps; native code applies parameter values.
  maps <- list()
  add_blocks <- function(base, offset, delta) {
    nextdelta <- delta
    for (j in seq_len(nrow(base))) {
      if (base$Block[j] > 0) {
        blocks <- matrix(
          c$Block_Design[[base$Block[j]]],
          ncol = 2,
          byrow = TRUE
        )
        for (b in seq_len(nrow(blocks))) {
          yy <- which(years >= blocks[b, 1] & years <= blocks[b, 2])
          for (y in yy) {
            maps[[length(maps) + 1L]] <<-
              cbind(y - 1L, offset + j - 1L, nextdelta + seq_len(b) - 1L)
          }
        }
        nextdelta <- nextdelta + nrow(blocks)
      }
    }
    nextdelta
  }
  stopifnot(
    add_blocks(c$Q_parms, 28, 30) == 142,
    add_blocks(c$age_selex_parms, 142, 187) == 441
  )
  maps <- do.call(rbind, maps)
  w <- r4ss::SS_readwtatage(file.path(path, "wtatage.ss"), verbose = FALSE)
  agecols <- as.character(0:30)
  weight <- function(y, f, sex) {
    x <- w[w$Fleet == f & w$Sex == sex, ]
    j <- which(x$Yr == y)
    if (!length(j)) {
      eligible <- which(x$Yr < 0 & -x$Yr <= y)
      stopifnot(length(eligible) > 0)
      j <- eligible[which.max(-x$Yr[eligible])]
    }
    stopifnot(length(j) == 1)
    as.numeric(x[j, agecols])
  }
  waa <- array(0, c(2, 31, 6, 132))
  fec <- matrix(0, 31, 132)
  for (y in seq_along(years)) {
    for (f in 1:6) {
      for (sex in 1:2) {
        waa[sex, , f, y] <- weight(years[y], f, sex)
      }
    }
    fec[, y] <- weight(years[y], -2, 1)
  }
  catches <- matrix(0, 5, 132)
  for (i in seq_len(nrow(d$catch))) {
    x <- d$catch[i, ]
    if (x$year %in% years && x$fleet <= 5) {
      catches[x$fleet, match(x$year, years)] <- x$catch
    }
  }
  environment <- d$envdat$Value[match(years, d$envdat$Yr)]
  bias <- pmax(
    0,
    pmin(
      1,
      (recyears - c$last_early_yr_nobias_adj) /
        (c$first_yr_fullbias_adj - c$last_early_yr_nobias_adj),
      (c$first_recent_yr_nobias_adj - recyears) /
        (c$first_recent_yr_nobias_adj - c$last_yr_fullbias_adj)
    )
  ) *
    c$max_bias_adj
  error <- array(0, c(24, 31, 2))
  for (e in 1:2) {
    for (a in 1:31) {
      mu <- as.numeric(d$ageerror[2 * e - 1, a])
      sd <- as.numeric(d$ageerror[2 * e, a])
      cut <- as.numeric(d$agebin_vector[-1])
      cdf <- if (sd > 0) {
        halibut_normal_cdf((cut - mu) / sd)
      } else {
        as.numeric(cut >= mu)
      }
      error[, a, e] <- diff(c(0, cdf, 1))
    }
  }
  timing <- function(month) ((month %% 1000) - 1) / 12
  index <- cbind(
    match(d$CPUE$year, years) - 1,
    d$CPUE$index - 1,
    timing(d$CPUE$seas),
    d$CPUEinfo$Units[d$CPUE$index],
    d$CPUE$obs,
    d$CPUE$se_log
  )
  av <- rep(1, 6)
  v <- c$Variance_adjustment_list
  av[v$Fleet[v$Factor == 5]] <- v$Value[v$Factor == 5]
  ac <- d$agecomp
  age <- cbind(
    match(ac$Yr, years) - 1,
    ac$FltSvy - 1,
    ac$Gender,
    ac$Ageerr - 1,
    timing(ac$Seas),
    pmax(ac$Nsamp * av[ac$FltSvy], d$age_info$minsamplesize[ac$FltSvy]),
    as.matrix(ac[, -(1:9)])
  )
  prior <- cbind(
    pars$PRIOR[1:441],
    ifelse(pars$PR_type[1:441] == 6, 1 / pars$PR_SD[1:441]^2, 0)
  )
  packet <- c(
    132,
    nrow(index),
    nrow(age),
    nrow(maps),
    waa,
    fec,
    catches,
    environment,
    bias,
    t(maps),
    error,
    t(index),
    t(age),
    t(prior)
  )
  stopifnot(
    all(is.finite(packet)),
    all(waa >= 0),
    all(fec >= 0),
    all(catches >= 0),
    ncol(age) == 54,
    ncol(index) == 6,
    nrow(pars) == 606,
    sum(pars$PHASE > 0) == 559
  )
  structure(
    list(
      packet = as.double(packet),
      parameters = pars,
      start = stats::setNames(pars$INIT, rownames(pars)),
      lower = pars$LO,
      upper = pars$HI,
      phase = pars$PHASE,
      years = years,
      index = d$CPUE,
      age = ac,
      output_length = as.integer(
        9 + 132 * (62 + 372 + 310 + 2) + nrow(index) + nrow(age) * 97
      )
    ),
    class = "russt_halibut"
  )
}

#' Evaluate the native halibut population and integrated objective
#' @param model A prepared object from [read_halibut()].
#' @param parameters Full parameter vector, including fixed values; defaults
#'   to the original control-file starts. Main 1925--2013 deviations must sum
#'   to zero, as required by the SS3 deviation-vector constraint.
#' @return Objective, component contributions, January numbers, selection,
#'   dead catches, spawning biomass, recruitment, index predictions, and
#'   processed observed/predicted age bins and individual age losses.
#' @details All parameter-dependent population and likelihood calculations run
#'   in Rust, without calling SS3. This path is separate from [annual_model()];
#'   its existing analytic gradients must not be used here. Unsupported growth,
#'   maturity and autocorrelation values must remain at their original starts.
#' @export
halibut_objective <- function(model, parameters = model$start) {
  if (
    !inherits(model, "russt_halibut") ||
      !is.numeric(parameters) ||
      length(parameters) != 606L ||
      any(!is.finite(parameters)) ||
      any(parameters < model$lower) ||
      any(parameters > model$upper)
  ) {
    stop(
      "Supply a prepared halibut model and 606 finite parameters within bounds."
    )
  }
  unsupported <- c(2:12, 14:21, 27)
  if (any(parameters[unsupported] != model$start[unsupported])) {
    stop(
      "This configuration does not support changes to growth, maturity or recruitment autocorrelation parameters."
    )
  }
  if (abs(sum(parameters[441 + which(1859:2023 %in% 1925:2013)])) > 1e-7) {
    stop("Main recruitment deviations must sum to zero.")
  }
  out <- .C(
    C_russt_halibut,
    as.integer(length(model$packet)),
    model$packet,
    as.double(parameters),
    model$output_length,
    result = double(model$output_length),
    status = integer(1)
  )
  if (out$status != 0L) {
    stop("Native halibut objective rejected configuration or numerical result.")
  }
  at <- 0L
  take <- function(n) {
    v <- out$result[at + seq_len(n)]
    at <<- at + n
    v
  }
  components <- stats::setNames(
    take(9),
    c(
      "index",
      "age",
      "recruitment",
      "prior",
      "crash",
      "forecast_recruitment",
      "B0",
      "R0",
      "total"
    )
  )
  numbers <- array(take(132 * 62), c(2, 31, 132))
  selectivity <- array(take(132 * 372), c(2, 31, 6, 132))
  catches <- array(take(132 * 310), c(2, 31, 5, 132))
  spawn <- take(132)
  recruits <- take(132)
  index <- take(nrow(model$index))
  age <- matrix(take(nrow(model$age) * 97), nrow(model$age), 97, byrow = TRUE)
  stopifnot(at == model$output_length)
  list(
    value = unname(components["total"]),
    components = components,
    numbers = numbers,
    selectivity = selectivity,
    catch_numbers = catches,
    spawning_biomass = spawn,
    recruitment = recruits,
    index = index,
    age_prediction = age[, 1:48],
    age_observed = age[, 49:96],
    age_nll = age[, 97]
  )
}

#' Fit the integrated halibut objective in native Rust
#' @param model A model prepared by [read_halibut()].
#' @param parameters Full original-order starting parameters.
#' @param maxit Maximum L-BFGS iterations per phase.
#' @param tolerance Curvature-scaled projected-gradient tolerance. This is
#'   not the ADMB transformed-parameter gradient criterion.
#' @param threads Number of native Fisher-preconditioner workers (1--16).
#' @param phased Experimental original-phase staging. The verified default
#'   estimates all active parameters simultaneously from the original starts.
#' @return Parameters, native objective/predictions, convergence (zero only
#'   when the final native gradient criterion passes), iteration/evaluation
#'   counts and per-phase diagnostics. The `estimates` data frame contains every
#'   active entry with its actual start, estimate, change and bounds;
#'   `parameter_table` also includes fixed slots. Printing shows the active,
#'   independent and fixed counts. No Hessian or uncertainty estimate.
#' @details The population, objective, bounded L-BFGS solver, line search and
#'   reverse-mode automatic derivatives run in Rust. A damped Fisher-information
#'   preconditioner uses finite differences of predicted indices and age bins.
#'   Main recruitment deviations are
#'   projected onto their bounded zero-sum constraint. Fixed control-file
#'   parameters remain fixed. Reverse-mode AD supplies the optimization gradient;
#'   finite differences only prepare the Fisher preconditioner. No executable
#'   ADMB gradient parity is claimed.
#' @export
fit_halibut <- function(
  model,
  parameters = model$start,
  maxit = 1000L,
  tolerance = 1e-6,
  threads = 4L,
  phased = FALSE
) {
  started <- proc.time()[["elapsed"]]
  initial <- halibut_objective(model, parameters)
  if (
    length(model$phase) != 606L ||
      any(!is.finite(model$phase)) ||
      !any(model$phase > 0) ||
      any(model$phase[508:596] != model$phase[508])
  ) {
    stop(
      "Supply at least one active parameter and a common phase for all main recruitment deviations."
    )
  }
  integer_scalar <- function(x, lo, hi) {
    is.numeric(x) &&
      length(x) == 1L &&
      is.finite(x) &&
      x == floor(x) &&
      x >= lo &&
      x <= hi
  }
  if (
    !integer_scalar(maxit, 1, 1e6) ||
      !integer_scalar(threads, 1, 16) ||
      !is.numeric(tolerance) ||
      length(tolerance) != 1L ||
      !is.finite(tolerance) ||
      tolerance <= 0 ||
      !is.logical(phased) ||
      length(phased) != 1L ||
      is.na(phased)
  ) {
    stop("Invalid native fitting controls.")
  }
  scale <- rep(.3, 606)
  precision <- model$packet[(length(model$packet) - 881L):length(model$packet)]
  precision <- matrix(precision, 441, 2, byrow = TRUE)[, 2]
  scale[which(precision > 0)] <- 1 / sqrt(precision[precision > 0])
  scale[c(1, 13)] <- .02
  scale[23] <- .1
  scale[29:30] <- .1
  out <- .C(
    C_russt_halibut_fit,
    as.integer(length(model$packet)),
    model$packet,
    parameters = as.double(parameters),
    as.double(model$lower),
    as.double(model$upper),
    as.double(scale),
    as.integer(model$phase),
    as.double(c(maxit, tolerance, threads, phased, 0, 0)),
    diagnostic = double(41),
    status = integer(1)
  )
  if (out$status != 0L) {
    stop("Native nonlinear fit failed while evaluating objective or gradient.")
  }
  diagnostic <- out$diagnostic
  stages <- matrix(diagnostic[-(1:5)], 9, 4, byrow = TRUE)
  stages <- stages[stages[, 1] > 0, , drop = FALSE]
  colnames(stages) <- c(
    "phase",
    "objective",
    "projected_gradient",
    "convergence"
  )
  fitted <- halibut_objective(model, out$parameters)
  active <- which(model$phase > 0 & model$upper > model$lower)
  labels <- names(model$start)
  if (is.null(labels)) {
    labels <- paste0("parameter_", seq_along(parameters))
  }
  table <- data.frame(
    slot = seq_along(parameters),
    parameter = labels,
    phase = model$phase,
    estimated = seq_along(parameters) %in% active,
    start = as.double(parameters),
    estimate = out$parameters,
    change = out$parameters - as.double(parameters),
    lower = model$lower,
    upper = model$upper
  )
  structure(
    list(
      par = stats::setNames(out$parameters, names(model$start)),
      value = fitted$value,
      convergence = as.integer(diagnostic[5]),
      iterations = as.integer(diagnostic[2]),
      evaluations = as.integer(diagnostic[3]),
      projected_gradient = diagnostic[4],
      stages = stages,
      initial = initial$value,
      prediction = fitted,
      n_estimated = length(active),
      n_independent = length(active) - as.integer(any(active %in% 508:596)),
      n_fixed = length(parameters) - length(active),
      n_changed = sum(abs(table$change[active]) > 1e-10),
      estimates = table[active, , drop = FALSE],
      parameter_table = table,
      elapsed = unname(proc.time()[["elapsed"]] - started)
    ),
    class = "russt_halibut_fit"
  )
}

#' @rdname fit_halibut
#' @param x A native halibut fit returned by `fit_halibut()`.
#' @param ... Additional arguments, currently ignored.
#' @export
print.russt_halibut_fit <- function(x, ...) {
  cat("RuSSt native Rust fit (reverse-mode AD)\n")
  cat(
    "Estimated entries:",
    x$n_estimated,
    " | Independent coordinates:",
    x$n_independent,
    "\n"
  )
  cat(
    "Fixed slots:",
    x$n_fixed,
    " | Changed from starts (>1e-10):",
    x$n_changed,
    "\n"
  )
  cat(
    "Objective:",
    format(x$initial, digits = 12),
    "->",
    format(x$value, digits = 12),
    "\n"
  )
  cat(
    "Convergence:",
    x$convergence,
    " | Projected gradient:",
    format(x$projected_gradient, scientific = TRUE, digits = 4),
    " | Iterations:",
    x$iterations,
    "\n"
  )
  if (!is.null(x$elapsed)) {
    cat("Elapsed:", sprintf("%.3f s", x$elapsed), "\n")
  }
  cat("All estimated entries: fit$estimates\n")
  invisible(x)
}

# Abramowitz-Stegun 26.2.17, evaluated as a polynomial in t. SS3/ADMB
# uses this approximation rather than R's higher-accuracy pnorm.
halibut_normal_cdf <- function(z) {
  t <- 1 / (1 + .2316419 * abs(z))
  coefficients <- c(
    .319381530,
    -.356563782,
    1.781477937,
    -1.821255978,
    1.330274429
  )
  tail <- .3989422804 *
    exp(-z^2 / 2) *
    as.vector(outer(t, 1:5, `^`) %*% coefficients)
  ifelse(z >= 0, 1 - tail, tail)
}

#' Reverse-mode automatic derivatives of the integrated halibut objective
#' @param model A prepared object from [read_halibut()].
#' @param parameters Full original-order parameter vector.
#' @return Objective value, raw 606-coordinate gradient, the gradient with
#'   main recruitment coordinates projected onto their zero-sum subspace, and
#'   the number of reverse-mode tape nodes used.
#' @details Simulation and differentiation instantiate the same Rust model
#'   equations. Each call records and reverses a fresh tape, so evaluated
#'   smooth-cap branches follow the supplied point. The gradient is conditional
#'   on the fixed age-error matrices and model configuration. Main recruitment
#'   derivatives must be used along zero-sum directions. This is native AD,
#'   not a claim of executable ADMB gradient parity.
#' @export
halibut_gradient <- function(model, parameters = model$start) {
  reference <- halibut_objective(model, parameters)$value
  out <- .C(
    C_russt_halibut_gradient,
    as.integer(length(model$packet)),
    model$packet,
    as.double(parameters),
    value = double(1),
    gradient = double(606),
    nodes = double(1),
    status = integer(1)
  )
  if (
    out$status != 0L ||
      any(!is.finite(out$gradient)) ||
      abs(out$value - reference) > 1e-9 * (1 + abs(reference))
  ) {
    stop(
      "Native reverse-mode halibut evaluation failed its value/gradient checks."
    )
  }
  projected <- out$gradient
  projected[508:596] <- projected[508:596] - mean(projected[508:596])
  list(
    value = out$value,
    gradient = stats::setNames(out$gradient, names(model$start)),
    main_projected_gradient = stats::setNames(projected, names(model$start)),
    tape_nodes = out$nodes
  )
}
