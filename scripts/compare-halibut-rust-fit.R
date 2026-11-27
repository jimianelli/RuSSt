library(RuSSt)
source("scripts/ss3-report.R")
source("tests/testthat/helper-ss3-fished.R")
source("scripts/halibut-qblocks-problem.R")
root <- ".local/external/iphc-2019-cw-long"
run <- file.path(root, "fit-qblocks-ss3")
for (file in c("initial.log", "fit.log")) {
  stopifnot(any(grepl(
    "Run has completed",
    readLines(file.path(run, file)),
    fixed = TRUE
  )))
}
readpar <- function(file) {
  p <- readLines(file)
  list(
    par = vapply(
      1:114,
      function(j) as.numeric(p[match(paste0("# Q_parm[", j, "]:"), p) + 1]),
      numeric(1)
    ),
    objective = as.numeric(sub(
      ".*Objective function value = ([^ ]+).*",
      "\\1",
      p[1]
    )),
    gradient = as.numeric(sub(
      ".*Maximum gradient component = ([^ ]+).*",
      "\\1",
      p[1]
    )),
    header = p[1]
  )
}
s <- readpar(file.path(run, "ss3.par"))
initial <- readpar(file.path(run, "initial.par"))
p <- halibut_qblocks_problem(root, file.path(run, "initial-Report.sso"))
stopifnot(
  identical(p$start, initial$par),
  grepl("Number of parameters = 114 ", s$header, fixed = TRUE),
  is.finite(s$gradient),
  abs(initial$objective - 61152.1648017388) < 1e-8
)
fit <- fit_log_indices(
  p$start,
  p$design,
  p$base,
  p$observed,
  p$sd,
  p$lower,
  p$upper,
  p$mean,
  p$precision,
  likelihood = "ss3"
)
print(c(
  convergence = fit$convergence,
  iterations = fit$iterations,
  projected_gradient = fit$projected_gradient
))
stopifnot(fit$convergence == 0)
f <- ss3_section(
  readLines(file.path(run, "Report.sso"), warn = FALSE),
  "INDEX_2 report:22 annual",
  "Fleet Fleet_name"
)
stopifnot(identical(f$Vuln_bio, p$index$Vuln_bio))
# Independent R normal equations; use only as an oracle for this interior case.
w <- 1 / p$sd^2
x <- p$design
y <- log(p$observed / p$base)
h <- crossprod(x, x * w) + diag(p$precision)
rhs <- as.vector(crossprod(x, w * y)) + p$precision * p$mean
reference <- as.vector(solve(h, rhs))
stopifnot(
  all(reference > p$lower),
  all(reference < p$upper),
  max(abs(fit$par - reference)) < 1e-8,
  max(abs(fit$hessian - h)) < 1e-7
)
cat("max parameter discrepancy", max(abs(fit$par - s$par)), "\n")
# Printed-input uncertainty in fitted parameters for the interior quadratic.
base_lo <- pmax(p$index$Vuln_bio - p$coefficient_bound, 0) + 1e-6
base_hi <- p$index$Vuln_bio + p$coefficient_bound + 1e-6
influence <- solve(h, t(x) * rep(w, each = ncol(x)))
log_error <- pmax(abs(log(p$base / base_lo)), abs(log(base_hi / p$base)))
parameter_bound <- as.vector(abs(influence) %*% log_error)
# ADMB's declared tolerance is in a different parameter mapping. Explicit
# allowance 1e-5 is separate from the rounded-coefficient bound.
tolerance <- parameter_bound + 1e-5
stopifnot(all(abs(fit$par - s$par) <= tolerance))
objective <- function(par, base) {
  r <- log(base) + as.vector(x %*% par) - log(p$observed)
  sum(.5 * (r / p$sd)^2 + log(p$sd)) + .5 * sum(p$precision * (par - p$mean)^2)
}
stopifnot(abs(objective(fit$par, p$base) - fit$value) < 1e-7)
# Actual common-point prediction/loss and prior comparisons.
points <- list(
  initial = list(par = p$start, index = p$index),
  fitted = list(par = s$par, index = f)
)
metrics <- list()
for (name in names(points)) {
  q <- points[[name]]$par
  ir <- points[[name]]$index
  eta <- as.vector(x %*% q)
  prediction <- p$base * exp(eta)
  rlo <- log(p$observed) - log(base_hi) - eta
  rhi <- log(p$observed) - log(base_lo) - eta
  loss <- .5 * ((log(p$observed) - log(prediction)) / p$sd)^2 + log(p$sd)
  ll <- .5 *
    ifelse(rlo <= 0 & rhi >= 0, 0, pmin(rlo^2, rhi^2)) /
    p$sd^2 +
    log(p$sd)
  lu <- .5 * pmax(rlo^2, rhi^2) / p$sd^2 + log(p$sd)
  pb <- exp(eta) * p$coefficient_bound + ss3_print_bound(ir$Exp)
  lb <- pmax(loss - ll, lu - loss) + ss3_print_bound(ir[["Like+log(s)"]])
  stopifnot(
    all(abs(prediction - ir$Exp) <= pb),
    all(abs(loss - ir[["Like+log(s)"]]) <= lb)
  )
  metrics[[name]] <- data.frame(
    point = name,
    max_prediction_fraction = max(abs(prediction - ir$Exp) / pb),
    max_loss_fraction = max(abs(loss - ir[["Like+log(s)"]]) / lb)
  )
}
# Compare each of the 108 normal prior contributions at SS3's common point.
report_lines <- readLines(file.path(run, "Report.sso"), warn = FALSE)
prior_lines <- grep(
  "^[0-9]+ LnQ_base_Commercial\\(1\\)_BLK1delta_",
  report_lines,
  value = TRUE
)
prior_parts <- strsplit(trimws(prior_lines), "[[:space:]]+")
prior_labels <- vapply(prior_parts, function(v) v[2], "")
prior_report <- vapply(prior_parts, function(v) as.numeric(v[16]), numeric(1))
ids <- which(p$precision > 0)
matched <- match(p$labels[ids], prior_labels)
stopifnot(length(ids) == 108L, !anyNA(matched))
prior_native <- .5 * p$precision[ids] * (s$par[ids] - p$mean[ids])^2
prior_error <- abs(prior_native - prior_report[matched])
stopifnot(all(prior_error <= ss3_print_bound(prior_report[matched])))
write.csv(
  data.frame(
    parameter = p$labels[ids],
    native = prior_native,
    reference = prior_report[matched],
    error = prior_error,
    bound = ss3_print_bound(prior_report[matched])
  ),
  file.path(root, "rust-fit-priors.csv"),
  row.names = FALSE
)
wrong <- x
for (row in which(p$index$Fleet == 1)) {
  delta_cols <- which(x[row, 3:111] > 0) + 2L
  if (length(delta_cols) > 1L) wrong[row, delta_cols[-length(delta_cols)]] <- 0
}
bad <- fit_log_indices(
  s$par,
  wrong,
  p$base,
  p$observed,
  p$sd,
  p$lower,
  p$upper,
  p$mean,
  p$precision,
  likelihood = "ss3",
  max_iterations = 1
)
controls <- data.frame(
  control = c("block_offsets_not_cumulative", "normal_priors_omitted"),
  common_point_objective_difference = c(
    abs(bad$initial_value - objective(s$par, p$base)),
    sum(prior_native)
  )
)
stopifnot(all(controls$common_point_objective_difference > 100))
write.csv(controls, file.path(root, "rust-fit-controls.csv"), row.names = FALSE)
# Objective-change bounds cancel all non-Q fixed components.
loss_range <- function(q) {
  eta <- as.vector(x %*% q)
  a <- log(p$observed / base_hi) - eta
  b <- log(p$observed / base_lo) - eta
  pen <- .5 * sum(p$precision * (q - p$mean)^2)
  c(
    sum(.5 * ifelse(a <= 0 & b >= 0, 0, pmin(a^2, b^2)) / p$sd^2 + log(p$sd)) +
      pen,
    sum(.5 * pmax(a^2, b^2) / p$sd^2 + log(p$sd)) + pen
  )
}
a <- loss_range(p$start)
b <- loss_range(s$par)
change <- s$objective - initial$objective
stopifnot(change >= b[1] - a[2] - 1e-7, change <= b[2] - a[1] + 1e-7)
summary <- data.frame(
  parameter = p$labels,
  start = p$start,
  rust = fit$par,
  ss3 = s$par,
  difference = fit$par - s$par,
  coefficient_print_bound = parameter_bound,
  optimizer_allowance = 1e-5
)
write.csv(
  summary,
  file.path(root, "rust-fit-parameters.csv"),
  row.names = FALSE
)
write.csv(
  do.call(rbind, metrics),
  file.path(root, "rust-fit-point-checks.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(
    parameters = 114,
    initial_ss3 = initial$objective,
    final_ss3 = s$objective,
    initial_native = fit$initial_value,
    final_native = fit$value,
    ss3_change = change,
    native_change = fit$value - fit$initial_value,
    difference = (objective(s$par, p$base) - fit$initial_value) - change,
    change_lower = b[1] - a[2],
    change_upper = b[2] - a[1],
    native_projected_gradient = fit$projected_gradient,
    ss3_reported_gradient = s$gradient,
    ss3_reported_converged = s$gradient < 1e-4,
    iterations = fit$iterations
  ),
  file.path(root, "rust-fit-summary.csv"),
  row.names = FALSE
)
saveRDS(
  list(fit = fit, problem = p, ss3 = s, index = f),
  file.path(root, "rust-fit.rds")
)
cat(
  "PASS: fully native 114-parameter conditional fitting; 692 common-point index/prior checks and independent R solve.\n"
)
cat(
  "Native objective",
  fit$value,
  "SS3 total",
  s$objective,
  "— different constant-component scope.\n"
)

if (s$gradient >= 1e-4) {
  cat(
    "SS3 reference gradient criterion NOT met:",
    s$gradient,
    "; parameter agreement is not an optimizer-convergence claim.\n"
  )
}
