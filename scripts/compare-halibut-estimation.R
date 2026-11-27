library(RuSSt)
source("scripts/ss3-report.R")
source("tests/testthat/helper-ss3-fished.R")
root <- ".local/external/iphc-2019-cw-long"
run <- file.path(root, "fit-q-ss3")
for (log in c("initial.log", "fit.log")) {
  stopifnot(any(grepl(
    "Run has completed",
    readLines(file.path(run, log)),
    fixed = TRUE
  )))
}
par <- function(file) {
  text <- readLines(file)
  get <- function(label) {
    as.numeric(text[match(paste0("# ", label, ":"), text) + 1L])
  }
  list(
    q = c(get("Q_parm[1]"), get("Q_parm[2]")),
    objective = as.numeric(sub(
      ".*Objective function value = ([^ ]+).*",
      "\\1",
      text[1]
    )),
    gradient = as.numeric(sub(
      ".*Maximum gradient component = ([^ ]+).*",
      "\\1",
      text[1]
    )),
    header = text[1]
  )
}
initial <- par(file.path(run, "initial.par"))
final <- par(file.path(run, "ss3.par"))
original <- par(file.path(root, "run-v3.30.26", "ss3.par"))
stopifnot(
  identical(initial$q, c(-7.5, -7.5)),
  abs(initial$objective - original$objective) < 1e-8,
  grepl("Number of parameters = 2 ", final$header, fixed = TRUE),
  final$gradient < 1e-4
)
report <- function(file) {
  r <- readLines(file, warn = FALSE)
  stopifnot(grepl("#V3.30.26.00;", r[1], fixed = TRUE))
  ss3_section(r, "INDEX_2 report:22 annual", "Fleet Fleet_name")
}
i <- report(file.path(run, "initial-Report.sso"))
f <- report(file.path(run, "Report.sso"))
d <- r4ss::SS_readdat(file.path(root, "original/halibut.dat"), verbose = FALSE)
key <- function(year, fleet) paste(year, fleet, sep = "/")
matchrow <- match(key(i$Yr, i$Fleet), key(d$CPUE$year, d$CPUE$index))
stopifnot(
  nrow(i) == 146L,
  nrow(f) == 146L,
  all(i$Use == 1),
  all(i$SuprPer == "_"),
  !anyNA(matchrow),
  identical(i$Vuln_bio, f$Vuln_bio),
  identical(key(i$Yr, i$Fleet), key(f$Yr, f$Fleet)),
  all(d$CPUEinfo$Errtype == 0),
  all(i$SE == d$CPUE$se_log[matchrow])
)
observed <- d$CPUE$obs[matchrow]
sd <- d$CPUE$se_log[matchrow]
group <- match(i$Fleet, c(1L, 6L))
stopifnot(!anyNA(group))
base <- i$Vuln_bio + 1e-6
bnd <- ss3_print_bound(i$Vuln_bio)
lo <- pmax(i$Vuln_bio - bnd, 0) + 1e-6
hi <- i$Vuln_bio + bnd + 1e-6
fit <- fit_index_scale(
  initial$q,
  base,
  observed,
  sd,
  group,
  likelihood = "ss3",
  lower = -12,
  upper = 0
)
stopifnot(fit$convergence == 0, identical(fit$start_log_q, initial$q))
closed <- vapply(
  1:2,
  function(g) {
    weighted.mean(
      log(observed[group == g] / base[group == g]),
      1 / sd[group == g]^2
    )
  },
  numeric(1)
)
qlo <- vapply(
  1:2,
  function(g) {
    weighted.mean(
      log(observed[group == g] / hi[group == g]),
      1 / sd[group == g]^2
    )
  },
  numeric(1)
)
qhi <- vapply(
  1:2,
  function(g) {
    weighted.mean(
      log(observed[group == g] / lo[group == g]),
      1 / sd[group == g]^2
    )
  },
  numeric(1)
)
stopifnot(
  max(abs(fit$par - closed)) < 1e-8,
  all(final$q >= qlo - 1e-7),
  all(final$q <= qhi + 1e-7)
)
loss_bounds <- function(q) {
  rlo <- log(observed) - log(hi) - q[group]
  rhi <- log(observed) - log(lo) - q[group]
  squared_min <- ifelse(rlo <= 0 & rhi >= 0, 0, pmin(rlo^2, rhi^2))
  list(
    lo = .5 * squared_min / sd^2 + log(sd),
    hi = .5 * pmax(rlo^2, rhi^2) / sd^2 + log(sd)
  )
}
check_point <- function(q, reference) {
  out <- index_scale(q, base, observed, sd, group, likelihood = "ss3")
  b <- loss_bounds(q)
  pred_bound <- exp(q[group]) * bnd + ss3_print_bound(reference$Exp)
  term_bound <- pmax(out$terms - b$lo, b$hi - out$terms) +
    ss3_print_bound(reference[["Like+log(s)"]])
  stopifnot(
    all(abs(out$prediction - reference$Exp) <= pred_bound),
    all(abs(out$terms - reference[["Like+log(s)"]]) <= term_bound)
  )
  c(
    max_pred_fraction = max(abs(out$prediction - reference$Exp) / pred_bound),
    max_term_fraction = max(
      abs(out$terms - reference[["Like+log(s)"]]) / term_bound
    )
  )
}
points <- rbind(
  initial = check_point(initial$q, i),
  fitted_common_point = check_point(final$q, f)
)
common <- index_scale(final$q, base, observed, sd, group, likelihood = "ss3")
initial_bounds <- loss_bounds(initial$q)
final_bounds <- loss_bounds(final$q)
change_lo <- sum(final_bounds$lo) - sum(initial_bounds$hi)
change_hi <- sum(final_bounds$hi) - sum(initial_bounds$lo)
ss3_change <- final$objective - initial$objective
native_change <- common$objective - fit$initial$objective
stopifnot(ss3_change >= change_lo - 1e-7, ss3_change <= change_hi + 1e-7)
# Wrong starts are a semantic mismatch even when this convex fit ends identically.
stopifnot(max(abs(fit$initial$gradient)) > 1, abs(native_change) > 1000)
wrong <- index_scale(
  initial$q,
  base,
  observed,
  rep(.1, length(sd)),
  group,
  likelihood = "ss3"
)
stopifnot(abs(wrong$objective - fit$initial$objective) > 100)
wrong_start <- index_scale(
  initial$q + .5,
  base,
  observed,
  sd,
  group,
  likelihood = "ss3"
)
wrong_group <- index_scale(
  final$q,
  base,
  observed,
  sd,
  3L - group,
  likelihood = "ss3"
)
controls <- data.frame(
  control = c("wrong_log_sd", "wrong_start_log_q", "swapped_q_groups"),
  absolute_loss_difference = c(
    abs(wrong$objective - fit$initial$objective),
    abs(wrong_start$objective - fit$initial$objective),
    abs(wrong_group$objective - common$objective)
  )
)
stopifnot(all(controls$absolute_loss_difference > 100))
write.csv(
  controls,
  file.path(root, "conditional-negative-controls.csv"),
  row.names = FALSE
)

summary <- data.frame(
  parameter = c("log_q_commercial", "log_q_survey"),
  start_native = fit$start_log_q,
  start_ss3 = initial$q,
  fitted_native = fit$par,
  fitted_ss3 = final$q,
  difference = fit$par - final$q,
  rounded_input_optimum_lower = qlo,
  rounded_input_optimum_upper = qhi
)
write.csv(
  summary,
  file.path(root, "conditional-estimates.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(point = rownames(points), points),
  file.path(root, "conditional-point-checks.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(
    initial_ss3_total = initial$objective,
    fitted_ss3_total = final$objective,
    native_index_initial = fit$initial$objective,
    native_index_fitted = fit$value,
    ss3_total_change = ss3_change,
    native_index_change = native_change,
    difference = native_change - ss3_change,
    change_lower = change_lo,
    change_upper = change_hi,
    ss3_max_gradient = final$gradient
  ),
  file.path(root, "conditional-objectives.csv"),
  row.names = FALSE
)
saveRDS(
  list(
    fit = fit,
    base = base,
    observed = observed,
    sd = sd,
    group = group,
    initial = i,
    reference = f
  ),
  file.path(root, "conditional-fit.rds")
)
print(summary, digits = 12, row.names = FALSE)
cat(
  "Initial total objective unchanged:",
  format(initial$objective, digits = 16),
  "\n"
)
cat(
  "Conditional objective-change difference:",
  format(native_change - ss3_change, digits = 12),
  "\n"
)
cat(
  "Print-input objective-change interval:",
  format(c(change_lo, change_hi), digits = 14),
  "\n"
)
cat(
  "584 common-point prediction/loss checks pass; native fit agrees with independent closed form.\n"
)
full <- file.path(root, "fit-full-ss3")
if (file.exists(file.path(full, "ss3.par"))) {
  stopifnot(any(grepl(
    "Run has completed",
    readLines(file.path(full, "run.log")),
    fixed = TRUE
  )))
  for (name in c(
    "starter.ss",
    "halibut.dat",
    "halibut.ctl",
    "forecast.ss",
    "wtatage.ss"
  )) {
    stopifnot(identical(
      readBin(
        file.path(full, name),
        "raw",
        n = file.info(file.path(full, name))$size
      ),
      readBin(
        file.path(root, "original", name),
        "raw",
        n = file.info(file.path(root, "original", name))$size
      )
    ))
  }
  reference <- par(file.path(full, "ss3.par"))
  stopifnot(
    grepl("Number of parameters = 559 ", reference$header, fixed = TRUE),
    reference$gradient < 1e-4
  )
  writeLines(reference$header, file.path(root, "full-ss3-reference.txt"))
  cat(
    "Full SS3 reference (559 parameters), objective:",
    format(reference$objective, digits = 15),
    "— not a native full-fit comparison.\n"
  )
}
