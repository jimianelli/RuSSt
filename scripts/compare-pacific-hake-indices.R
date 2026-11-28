library(RuSSt)
source("scripts/ss3-report.R")
source("tests/testthat/helper-ss3-fished.R")

case_dir <- Sys.getenv("RUSST_HAKE_DIR", ".local/external/pacific-hake-2025")

read_hake_indices <- function(file) {
  lines <- readLines(file, warn = FALSE)
  header <- which(startsWith(lines, "#_year\tmonth\tindex\tobs\tse_log"))
  stopifnot(length(header) == 1L)
  end <- which(seq_along(lines) > header & grepl("^\\s*-9999\\s", lines))[1L]
  stopifnot(!is.na(end))
  read.table(
    text = lines[seq.int(header + 1L, end - 1L)],
    col.names = c("year", "month", "index", "observed", "log_sd")
  )
}

parameter <- function(lines, label) {
  tokens <- strsplit(
    trimws(lines[grepl(paste0(" ", label, " "), lines, fixed = TRUE)]),
    "\\s+"
  )[[1L]]
  stopifnot(length(tokens) >= 9L, identical(tokens[2L], label))
  setNames(
    as.numeric(tokens[c(3L, 6L, 7L, 8L)]),
    c("value", "lower", "upper", "start")
  )
}

index_loss <- function(squared_score, sd, df) {
  data_loss <- if (df == 0L) {
    squared_score / 2
  } else {
    0.5 * (df + 1L) * log1p(squared_score / df)
  }
  data_loss + log(sd)
}

compare_survey <- function(checkpoint, fleet, x, meta, lines, original) {
  survey <- meta$fleetname
  suffix <- sprintf("%s(%d)", survey, fleet)
  q_param <- parameter(lines, paste0("LnQ_base_", suffix))
  sd_param <- parameter(lines, paste0("Q_extraSD_", suffix))
  count <- if (fleet == 2L) 15L else 14L
  stopifnot(
    identical(sort(x$Yr), x$Yr),
    nrow(x) == count,
    all(x$SuprPer == "_"),
    all(x$Area == 1L),
    all(x$Seas == 1L),
    all(x$Month == 7L),
    all(x$Calc_Q == meta$Qbase),
    all(x$Eff_Q == meta$Qbase),
    meta$Link == 1L,
    meta$ExtraStd == 1L,
    meta$BiasAdj == 0L,
    meta$Float == 1L,
    meta$Err_type == if (fleet == 2L) 0L else 13L,
    meta[["Num=0/Bio=1"]] == if (fleet == 2L) 1L else 0L,
    all(original$month == x$Month),
    all(abs(original$observed - x$Obs) <= ss3_print_bound(x$Obs)),
    all(original$log_sd == x$SE_input),
    all(q_param[c("lower", "upper")] == c(-15, 15)),
    all(sd_param[c("lower", "upper")] == c(0.05, 1.2))
  )
  if (identical(checkpoint, "initial")) {
    stopifnot(sd_param["value"] == sd_param["start"])
  }

  # SS3 adds its small index stabilizer to the selected numbers or biomass.
  base <- x$Vuln_bio + 1e-6
  base_bound <- ss3_print_bound(x$Vuln_bio)
  sd <- original$log_sd + sd_param[["value"]]
  sd_bound <- if (checkpoint == "initial") {
    0
  } else {
    ss3_print_bound(sd_param[["value"]])
  }
  stopifnot(
    all(base > base_bound),
    all(sd > sd_bound),
    all(abs(sd - x$SE) <= sd_bound + ss3_print_bound(x$SE) + 1e-13)
  )
  q_fit <- fit_log_indices(
    start = q_param[["start"]],
    design = matrix(1, nrow = count, ncol = 1L),
    base_prediction = base,
    observed = original$observed,
    log_sd = sd,
    lower = q_param[["lower"]],
    upper = q_param[["upper"]],
    likelihood = "ss3"
  )
  log_ratio <- log(original$observed / base)
  weights <- 1 / sd^2
  closed_q <- weighted.mean(log_ratio, weights)
  stopifnot(q_fit$convergence == 0L, abs(q_fit$par - closed_q) < 1e-10)

  # Bound q's response to rounding of both the vulnerable input and added SD.
  sd_lo <- sd - sd_bound
  sd_hi <- sd + sd_bound
  weight_lo <- 1 / sd_hi^2
  weight_hi <- 1 / sd_lo^2
  delta_weight <- pmax(weights - weight_lo, weight_hi - weights)
  delta_ratio <- -log1p(-base_bound / base)
  q_bound <- sum(
    weight_hi * delta_ratio + delta_weight * abs(log_ratio - closed_q)
  ) /
    sum(weight_lo)
  stopifnot(
    abs(q_fit$par - q_param[["value"]]) <=
      q_bound + ss3_print_bound(q_param[["value"]])
  )

  prediction_lo <- (base - base_bound) * exp(closed_q - q_bound)
  prediction_hi <- (base + base_bound) * exp(closed_q + q_bound)
  prediction <- q_fit$prediction
  prediction_bound <- pmax(
    prediction - prediction_lo,
    prediction_hi - prediction
  ) +
    ss3_print_bound(x$Exp)
  prediction_error <- abs(prediction - x$Exp)
  stopifnot(all(prediction_error <= prediction_bound))

  residual_lo <- log(original$observed / prediction_hi)
  residual_hi <- log(original$observed / prediction_lo)
  square_lo <- ifelse(
    residual_lo <= 0 & residual_hi >= 0,
    0,
    pmin(residual_lo^2, residual_hi^2)
  ) /
    sd_hi^2
  square_hi <- pmax(residual_lo^2, residual_hi^2) / sd_lo^2
  loss_lo <- index_loss(square_lo, sd_lo, meta$Err_type)
  loss_hi <- index_loss(square_hi, sd_hi, meta$Err_type)
  square <- (log(original$observed / prediction) / sd)^2
  independent_loss <- index_loss(square, sd, meta$Err_type)
  # The native Gaussian profiler recovers SS3's q even for the t survey.
  # Its native lognormal loss is comparable only for the acoustic survey.
  comparison_loss <- if (fleet == 2L) q_fit$terms else independent_loss
  if (fleet == 2L) {
    stopifnot(max(abs(comparison_loss - independent_loss)) < 1e-11)
  } else {
    stopifnot(max(abs(q_fit$terms - independent_loss)) > 0.05)
  }
  report_loss <- as.numeric(x[["Like+log(s)"]])
  loss_bound <- pmax(comparison_loss - loss_lo, loss_hi - comparison_loss) +
    ss3_print_bound(report_loss)
  loss_error <- abs(comparison_loss - report_loss)
  stopifnot(
    all(loss_error <= loss_bound),
    abs(sum(comparison_loss) - meta$logL) <=
      sum(loss_bound) + ss3_print_bound(meta$logL)
  )

  variance <- NULL
  if (fleet == 2L && checkpoint == "fit") {
    # Conditional on fitted SS3 selected biomass, estimate only q and extra SD.
    fit <- fit_index_variance(
      base,
      original$observed,
      original$log_sd,
      start = c(q_param[["start"]], sd_param[["start"]]),
      lower = c(q_param[["lower"]], sd_param[["lower"]]),
      upper = c(q_param[["upper"]], sd_param[["upper"]])
    )
    profile <- function(extra_sd) {
      scale <- original$log_sd + extra_sd
      q <- weighted.mean(log_ratio, 1 / scale^2)
      sum(index_loss(((log_ratio - q) / scale)^2, scale, 0L))
    }
    oracle <- optimize(profile, sd_param[c("lower", "upper")], tol = 1e-12)
    stopifnot(
      fit$value < fit$initial,
      abs(fit$par[["extra_sd"]] - oracle$minimum) < 1e-7,
      abs(fit$value - oracle$objective) < 1e-10,
      abs(fit$par[["extra_sd"]] - sd_param[["value"]]) < 2e-6,
      abs(fit$par[["log_q"]] - q_param[["value"]]) < 2e-6
    )
    variance <- data.frame(
      survey,
      n_used = count,
      start_log_q = q_param[["start"]],
      start_extra_sd = sd_param[["start"]],
      rust_log_q = fit$par[["log_q"]],
      ss3_log_q = q_param[["value"]],
      rust_extra_sd = fit$par[["extra_sd"]],
      ss3_extra_sd = sd_param[["value"]],
      r_profile_extra_sd = oracle$minimum,
      rust_nll = fit$value,
      ss3_nll = meta$logL
    )
  }
  loss_source <- if (fleet == 2L) "RuSSt lognormal" else "Independent R t(13)"
  list(
    summary = data.frame(
      checkpoint,
      fleet,
      survey,
      n_used = count,
      ss3_log_q = q_param[["value"]],
      rust_log_q = q_fit$par,
      max_prediction_relative_error = max(prediction_error / x$Exp),
      max_prediction_bound_fraction = max(prediction_error / prediction_bound),
      loss_source,
      ss3_nll = meta$logL,
      comparison_nll = sum(comparison_loss),
      max_loss_absolute_error = max(loss_error),
      max_loss_bound_fraction = max(loss_error / loss_bound)
    ),
    observations = data.frame(
      checkpoint,
      fleet,
      survey,
      year = x$Yr,
      observed = original$observed,
      ss3_prediction = x$Exp,
      rust_prediction = prediction,
      prediction_bound,
      loss_source,
      ss3_loss = report_loss,
      comparison_loss,
      loss_bound
    ),
    variance = variance
  )
}

original <- read_hake_indices(file.path(case_dir, "original", "hake_data.ss"))
stopifnot(nrow(original) == 58L, all(abs(original$index) %in% 2:3))
rows <- lapply(c("initial", "fit"), function(checkpoint) {
  lines <- readLines(
    file.path(case_dir, checkpoint, "Report.sso"),
    warn = FALSE
  )
  stopifnot(startsWith(lines[1L], "#V3.30.26.00;"))
  reported <- ss3_section(lines, "INDEX_2 report:22 annual", "Fleet Fleet_name")
  summary <- ss3_section(
    lines[
      !lines %in%
        c(
          "RMSE_Qdev_not_in_logL",
          "penalty_mean_Qdev_not_in_logL_in_randwalk_approach"
        )
    ],
    "INDEX_1 report:21 summary",
    "Fleet Link"
  )
  stopifnot(nrow(reported) == nrow(original), all(reported$Use %in% c(-1L, 1L)))
  lapply(2:3, function(fleet) {
    rows <- reported[reported$Fleet == fleet, ]
    d <- original[abs(original$index) == fleet, ]
    meta <- summary[summary$Fleet == fleet, ]
    stopifnot(
      nrow(meta) == 1L,
      identical(rows$Yr, d$year),
      all(rows$Use == sign(d$index))
    )
    use <- rows$Use == 1L
    compare_survey(checkpoint, fleet, rows[use, ], meta, lines, d[use, ])
  })
})
rows <- unlist(rows, recursive = FALSE)
for (kind in c("summary", "observations", "variance")) {
  result <- do.call(rbind, lapply(rows, "[[", kind))
  write.csv(
    result,
    file.path(case_dir, paste0("index-", kind, ".csv")),
    row.names = FALSE
  )
  if (kind != "observations") print(result, row.names = FALSE, digits = 8)
}
cat(
  "PASS: conditional q, index predictions, acoustic loss and fitted extra SD. Age-1 t likelihood independently checked in R.\n"
)
