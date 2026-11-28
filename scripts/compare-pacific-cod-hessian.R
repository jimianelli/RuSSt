# Compare local covariance for the pinned Pacific cod case.
# Usage: Rscript scripts/compare-pacific-cod-hessian.R SS3_RUN [NATIVE_RDS]
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 1:2)
run <- normalizePath(args[[1L]])
checkpoint <- if (length(args) == 2L) args[[2L]] else {
  ".local/external/ebspcod/native-hessian-checkpoint.rds"
}
native <- readRDS(checkpoint)
model <- native$model
fit <- native$fit
curvature <- native$hessian
active <- which(model$phase > 0L)
dimension <- length(active)
stopifnot(
  inherits(model, "russt_cod"), length(model$start) == 207L,
  dimension == 178L, all(59:108 %in% active),
  isTRUE(fit$converged), length(fit$parameters) == 207L,
  isTRUE(curvature$positive_definite),
  identical(dim(curvature$basis), c(207L, 177L)),
  identical(dim(curvature$covariance), c(177L, 177L)),
  length(curvature$standard_errors) == 207L
)

# The reference executable lists recruitment deviations ahead of initial F,
# catchability and selection. RuSSt puts them after selection. Check the full
# ADMB label sequence (including repeated labels) before permuting the basis.
ss3_slots <- c(1:25, 45:108, 26:44, 109:207)
ss3_slots <- ss3_slots[ss3_slots %in% active]
admb_labels <- c(
  paste0("MGparm[", 1:19, "]"), paste0("SRparm[", 1:6, "]"), "init_F[1]",
  paste0("Q_parm[", 1:2, "]"), paste0("selparm[", 1:16, "]"),
  rep("recdev_early", 14), rep("recdev1", 50),
  rep(paste0("parm_dev[", 1:3, "]"), c(27, 27, 45))
)
basis <- curvature$basis[ss3_slots, , drop = FALSE]
main <- which(ss3_slots %in% 59:108)
stopifnot(
  identical(sort(ss3_slots), active), length(admb_labels) == 207L,
  max(abs(crossprod(basis) - diag(ncol(basis)))) < 1e-12,
  max(abs(colSums(basis[main, , drop = FALSE]))) < 1e-12
)

# The first 178 .cor rows are parameter statistics. The later rows correspond
# to quantities derived by SS3, which this script does not compare.
report <- readLines(file.path(run, "ss3.cor"), n = dimension + 2L)
stopifnot(length(report) == dimension + 2L, grepl("std.dev", report[[2L]], fixed = TRUE))
rows <- strsplit(trimws(report[-c(1L, 2L)]), "[[:space:]]+")
stopifnot(
  identical(lengths(rows), seq_len(dimension) + 4L),
  identical(vapply(rows, function(row) row[[1L]], ""), as.character(seq_len(dimension))),
  identical(vapply(rows, function(row) row[[2L]], ""), admb_labels[ss3_slots])
)
printed_par <- vapply(rows, function(row) as.numeric(row[[3L]]), 0.0)
printed_sd <- vapply(rows, function(row) as.numeric(row[[4L]]), 0.0)
printed_cor <- matrix(0, dimension, dimension)
for (i in seq_len(dimension)) {
  printed_cor[i, seq_len(i)] <- as.numeric(rows[[i]][-(1:4)])
}
printed_cor <- printed_cor + t(printed_cor) - diag(dimension)
stopifnot(all(is.finite(c(printed_par, printed_sd, printed_cor))), all(printed_sd > 0),
          all(diag(printed_cor) == 1))

# Layout for the pinned little-endian ADMB 13.2 executable. The Hessian is in
# optimizer coordinates including the boundary and deviation-centering
# penalties. ADMB's local scales recover its reported physical uncertainty.
# ADMB 13.2 src/nh99/mod_hess.cpp writes the matrix and scaling fields.
# src/nh99/model5.cpp applies 10000 times the squared mean before centering.
read_hessian <- function(path, dimension) {
  expected_size <- 12 + 8 * (dimension^2 + 2 * dimension)
  stopifnot(file.info(path)$size == expected_size)
  stream <- file(path, "rb")
  on.exit(close(stream))
  read_int <- function() readBin(stream, integer(), 1L, size = 4L, endian = "little")
  read_double <- function(n) readBin(stream, double(), n, size = 8L, endian = "little")
  stopifnot(read_int() == dimension)
  h <- matrix(read_double(dimension^2), dimension, dimension, byrow = TRUE)
  stopifnot(read_int() == 0L)
  scale <- read_double(dimension)
  stopifnot(read_int() == -987L)
  par <- read_double(dimension)
  stopifnot(all(is.finite(c(h, scale, par))), all(scale > 0))
  list(hessian = (h + t(h)) / 2, scale = scale, par = par)
}
reference <- read_hessian(file.path(run, "admodel.hes"), dimension)
physical_covariance <- chol2inv(chol(reference$hessian)) * tcrossprod(reference$scale)
physical_sd <- sqrt(diag(physical_covariance))
physical_cor <- cov2cor(physical_covariance)
max_report_sd_error <- max(abs(physical_sd / printed_sd - 1))
max_report_cor_error <- max(abs(physical_cor - printed_cor))
max_scaled_fit_difference <- max(abs(fit$parameters[ss3_slots] - reference$par) /
                                 (1 + abs(reference$par)))
stopifnot(
  max(abs(reference$par - printed_par) / (1 + abs(reference$par))) < 5e-5,
  max_report_sd_error < 6e-5, max_report_cor_error < 6e-5,
  max_scaled_fit_difference < 1e-4
)

# Compare after restricting the *covariance* to the same feasible tangent
# space. Inverting H projected in raw ADMB optimizer coordinates would retain
# the wrong metric and conflate the recdev centering and bound transformations.
ss3_tangent_covariance <- crossprod(basis, physical_covariance %*% basis)
ss3_projected_sd <- sqrt(rowSums((basis %*% ss3_tangent_covariance) * basis))
native_sd <- curvature$standard_errors[ss3_slots]
stopifnot(all(is.finite(c(native_sd, ss3_projected_sd))),
          all(native_sd > 0), all(ss3_projected_sd > 0))
relative_error <- abs(native_sd / ss3_projected_sd - 1)
is_main <- seq_len(dimension) %in% main
covariance_error <- curvature$covariance - ss3_tangent_covariance
covariance_scale <- tcrossprod(sqrt(diag(ss3_tangent_covariance)))
max_scaled_covariance_error <- max(abs(covariance_error) / covariance_scale)
raw_sum_variance <- sum(physical_covariance[main, main])
# The centering penalty leaves a raw sum variance of 50^2 / 20000. Require
# agreement after projection at a tolerance wider than report rounding and
# finite-difference variation across methods.
stopifnot(abs(raw_sum_variance - length(main)^2 / 20000) < 1e-5,
          max(relative_error) < 5e-4, max_scaled_covariance_error < 5e-4)
metrics <- c(
  SS3_active_slots = dimension,
  native_independent_directions = ncol(basis),
  max_scaled_point_difference = max_scaled_fit_difference,
  binary_vs_printed_SS3_SD_max_relative_error = max_report_sd_error,
  binary_vs_printed_SS3_correlation_max_abs_error = max_report_cor_error,
  raw_SS3_main_dev_sum_variance = raw_sum_variance,
  native_vs_reported_SS3_SD_max_relative_error = max(abs(native_sd / printed_sd - 1)),
  native_vs_projected_SS3_SD_max_relative_error = max(relative_error),
  native_vs_projected_main_dev_SD_max_relative_error = max(relative_error[is_main]),
  native_vs_projected_other_SD_max_relative_error = max(relative_error[!is_main]),
  tangent_covariance_max_scaled_difference = max_scaled_covariance_error
)
comparison <- data.frame(metric = names(metrics), value = unname(metrics))
print(comparison, row.names = FALSE, digits = 10)
# Detailed matrices and parameter estimates remain with the private run.
write.csv(comparison, file.path(run, "russt-hessian-comparison.csv"), row.names = FALSE)
write.csv(comparison, 'docs/benchmarks/pacific-cod/hessian-covariance-comparison.csv', row.names = FALSE)
