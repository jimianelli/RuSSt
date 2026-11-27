# Conditional Pacific cod verification. All parameter-dependent kernels that
# still come from SS3 are recorded explicitly; this is not a full native fit.
library(RuSSt)
source('scripts/ss3-report.R')
source('tests/testthat/helper-ss3-fished.R')
base <- '.local/external/ebspcod'
x <- readRDS(file.path(base, 'parsed.rds'))
d <- x$d
ctl <- x$c
read_point <- function(run) {
  lines <- readLines(file.path(run, 'Report.sso'), warn = FALSE)
  section <- function(prefix, header) {
    marker <- lines[startsWith(lines, prefix)]
    stopifnot(length(marker) == 1L)
    ss3_section(lines, marker, header)
  }
  n <- section('NUMBERS_AT_AGE report:35', 'Area Bio_Pattern Sex')
  sel <- section('AGE_SELEX report:32', 'Factor Fleet Yr')
  cat <- section('CATCH_AT_AGE report:40', 'Area Fleet Sex')
  idx <- section('INDEX_2 report:22 annual', 'Fleet Fleet_name')
  weights <- section('MEAN_BODY_WT(Begin) report:48', 'Morph Yr Seas')
  at <- which(startsWith(lines, 'Yr SpawnBio exp_recr'))
  stopifnot(length(at) == 1L)
  end <- which(!nzchar(trimws(lines)) & seq_along(lines) > at)[1]
  sr <- read.table(text = paste(lines[at:(end - 1L)], collapse = '\n'), header = TRUE, fill = TRUE)
  cb <- section('CATCH report:15', 'Fleet Fleet_Name')
  cstart <- match('Composition_Database', readLines(file.path(run, 'CompReport.sso')))
  clines <- readLines(file.path(run, 'CompReport.sso'), warn = FALSE)
  cc <- clines[(cstart + 1L):length(clines)]
  width <- length(strsplit(cc[1], '[[:space:]]+')[[1]])
  cc <- cc[lengths(strsplit(trimws(cc), '[[:space:]]+')) == width]
  bins <- read.table(text = paste(cc, collapse = '\n'), header = TRUE, check.names = FALSE)
  at <- match('AGE_AGE_KEY report:51', lines)
  agekeys <- lapply(1:2, function(key) {
    start <- which(seq_along(lines) > at & trimws(lines) == paste('KEY:', key))[1]
    t(as.matrix(read.table(text = paste(lines[start + 3L + 0:12], collapse = '\n'))[, -1]))[, 13:1]
  })
  at <- match('AGE_LENGTH_KEY report:50', lines)
  start <- which(seq_along(lines) > at & startsWith(lines, ' Seas: 1 Sub_Seas: 2'))[1]
  alk <- t(as.matrix(read.table(text = paste(lines[start + 2L + 0:120], collapse = '\n'))[, -1]))[, 121:1]
  lsel <- section('LEN_SELEX report:31', 'Factor Fleet Yr')
  # Numeric parameter file values without depending on a fitted model wrapper.
  plines <- readLines(file.path(run, 'ss3.par'))
  parval <- function(label) scan(text = plines[match(paste0('# ', label, ':'), plines) + 1L], quiet = TRUE)
  list(lines = lines, n = n, sel = sel, catch = cat, index = idx, weights = weights, sr = sr, cb = cb,
       bins = bins, agekeys = agekeys, alk = alk, lsel = lsel,
       m = parval('MGparm[1]'), q = parval('Q_parm[1]'), extra = parval('Q_parm[2]'))
}
ages <- as.character(0:14)
annual_replay <- function(point, chained = TRUE, iterations = ctl$F_iter) {
  years <- 1977:2026
  beginning <- point$n[point$n$Era == 'TIME' & point$n[['Beg/Mid']] == 'B' & point$n$Yr %in% years, ]
  beginning <- beginning[match(years, beginning$Yr), ]
  state <- matrix(as.numeric(beginning[1, ages]), 1)
  numbers <- matrix(0, 50, 15)
  rates <- caught <- spawn <- numeric(50)
  catches <- z <- end <- matrix(0, 50, 15)
  for (i in seq_along(years)) {
    y <- years[i]
    if (!chained) state <- matrix(as.numeric(beginning[i, ages]), 1)
    numbers[i, ] <- state
    s <- point$sel[point$sel$Yr == y & point$sel$Fleet == 1 & point$sel$Factor == 'Asel2', ages]
    w <- point$sel[point$sel$Yr == y & point$sel$Fleet == 1 & point$sel$Factor == 'bodywt', ages]
    s <- as.numeric(s)
    ret <- s * as.numeric(w)
    obs <- d$catch$catch[d$catch$year == y & d$catch$fleet == 1]
    next_r <- if (i < 50) beginning[i + 1L, '0'] else 0
    fec <- as.numeric(point$sel[point$sel$Yr == y & point$sel$Factor == 'Fecund', ages])
    o <- hybrid_step(state, matrix(point$m, 1, 15), array(ret, c(1, 15, 1)),
                     array(s, c(1, 15, 1)), obs, next_r,
                     max_f = ctl$maxF, iterations = iterations, spawning_weights = matrix(fec, 1, 15))
    rates[i] <- o$fishing_rates
    caught[i] <- o$retained_catch
    catches[i, ] <- o$catch_numbers
    z[i, ] <- o$total_mortality
    end[i, ] <- o$survivors
    spawn[i] <- o$spawning_output
    state <- o$next_numbers
  }
  list(numbers = numbers, rates = rates, retained_catch = caught, catches = catches,
       z = z, end = end, spawn = spawn, expected_numbers = as.matrix(beginning[, ages]))
}
metrics <- list()
record <- function(point, metric, native, expected, tolerance) {
  stopifnot(length(native) == length(expected), all(is.finite(native)), all(is.finite(expected)))
  relative <- abs(native - expected) / pmax(abs(expected), 1)
  metrics[[length(metrics) + 1L]] <<- data.frame(point, metric, values = length(native),
    max_absolute = max(abs(native - expected)), max_scaled = max(relative),
    stated_tolerance = tolerance, failures = if (is.finite(tolerance)) sum(relative > tolerance) else NA_integer_)
}
results <- list()
for (label in c('initial', 'full-ss3', 'conditional-ss3')) {
  pt <- read_point(file.path(base, label))
  comppt <- read_point(file.path(base, paste0(label, '-composition')))
  # Terminal live fecundity can also be overwritten by forecasting.
  pt$sel[pt$sel$Factor == 'Fecund' & pt$sel$Yr == 2026, ages] <-
    comppt$sel[comppt$sel$Factor == 'Fecund' & comppt$sel$Yr == 2026, ages]
  replay <- annual_replay(pt)
  independent <- annual_replay(pt, chained = FALSE)
  # Six-significant-digit input arrays propagate error: these are explicit
  # scaled replay tolerances, not single-value output-only printing bounds.
  record(label, 'chained_beginning_numbers', replay$numbers, replay$expected_numbers, 3e-5)
  mid <- pt$n[pt$n$Era == 'TIME' & pt$n[['Beg/Mid']] == 'M' & pt$n$Yr %in% 1977:2026, ]
  mid <- mid[match(1977:2026, mid$Yr), ]
  record(label, 'chained_midyear_numbers', replay$numbers * exp(-replay$z / 2), as.matrix(mid[, ages]), 3e-5)
  spawn <- pt$sr[match(as.character(1977:2026), pt$sr$Yr), ]
  record(label, 'conditional_spawning_output', replay$spawn, spawn$SpawnBio, 3e-5)
  cb <- pt$cb[match(as.character(1977:2026), pt$cb$Yr), ]
  record(label, 'retained_catch_biomass', replay$retained_catch, cb$Exp, 3e-5)
  c <- pt$catch[pt$catch$Era == 'TIME' & pt$catch$Yr %in% 1977:2026, ]
  c <- c[match(1977:2026, c$Yr), ]
  record(label, 'chained_catch_numbers', replay$catches, as.matrix(c[, ages]), 3e-5)
  expected_f <- vapply(1977:2026, function(y) {
    f <- as.numeric(pt$sel[pt$sel$Yr == y & pt$sel$Factor == 'F', ages])
    s <- as.numeric(pt$sel[pt$sel$Yr == y & pt$sel$Factor == 'Asel2' & pt$sel$Fleet == 1, ages])
    f[15] / s[15]
  }, numeric(1))
  record(label, 'chained_apical_F', replay$rates, expected_f, 3e-5)
  record(label, 'independent_year_apical_F', independent$rates, expected_f, 1e-5)
  # Original input observations; only positive fleets enter the likelihood.
  used <- which(d$CPUE$index == 2)
  idx <- d$CPUE[used, ]
  coef <- vapply(seq_len(nrow(idx)), function(j) {
    i <- match(idx$year[j], 1977:2026)
    s <- as.numeric(pt$sel[pt$sel$Yr == idx$year[j] & pt$sel$Fleet == 2 & pt$sel$Factor == 'Asel2', ages])
    sum(replay$numbers[i, ] * exp(-replay$z[i, ] * ((idx$seas[j] - 1) / 12)) * s) + 1e-6
  }, numeric(1))
  ix <- pt$index[pt$index$Use > 0, ]
  record(label, 'native_index_predictions', coef * exp(pt$q), ix$Exp, 3e-5)
  extra_fit <- fit_index_variance(coef, idx$obs, idx$se_log,
    start = ctl$Q_parms$INIT, lower = ctl$Q_parms$LO, upper = ctl$Q_parms$HI)
  # Common-point survey objective, not the complete original cod objective.
  index_nll <- sum(.5 * ((log(idx$obs) - log(coef) - pt$q) /
                         (idx$se_log + pt$extra))^2 + log(idx$se_log + pt$extra))
  record(label, 'index_objective', index_nll, sum(as.numeric(ix[['Like+log(s)']])), 3e-5)
  age_results <- list()
  for (j in which(d$agecomp$FltSvy > 0)) {
    row <- d$agecomp[j, ]
    i <- match(row$Yr, 1977:2026)
    s <- as.numeric(pt$sel[pt$sel$Yr == row$Yr & pt$sel$Fleet == row$FltSvy & pt$sel$Factor == 'Asel2', ages])
    abundance <- replay$numbers[i, ] * exp(-replay$z[i, ] * ((row$Seas - 1) / 12))
    # Age conditioning excludes lengths below 1.5. Current supplied age
    # selection is unconditioned; record this diagnostic mismatch explicitly.
    kernel <- pt$agekeys[[row$Ageerr]] * s
    o <- composition_projection(abundance, kernel, as.numeric(row[, -(1:9)]),
      add_to = 1e-6, sample_size = row$Nsamp * .485871)
    b <- pt$bins[pt$bins$Kind == 'AGE' & pt$bins$Yr == row$Yr &
                   pt$bins$Fleet == row$FltSvy & pt$bins$Nsamp_in == row$Nsamp & pt$bins$Lbin_lo == row$Lbin_lo, ]
    b <- b[order(b$Bin), ]
    stopifnot(nrow(b) == 13)
    age_results[[length(age_results) + 1L]] <- list(year = row$Yr, output = o, expected = b)
  }
  # SS3 leaves its live ALK in a forecast/benchmark state when those run.
  # A separate no-forecast/no-benchmark fixed-point report exposes endyear ALK.
  comppt <- read_point(file.path(base, paste0(label, '-composition')))
  # End-year ALK is available directly; do not apply it to other years.
  length_results <- list()
  for (j in which(d$lencomp$FltSvy > 0 & d$lencomp$Yr == 2026)) {
    row <- d$lencomp[j, ]
    sl <- pt$lsel[pt$lsel$Factor == 'Lsel' & pt$lsel$Fleet == row$FltSvy & pt$lsel$Yr <= 2026, ]
    sl <- sl[which.max(sl$Yr), ]
    sl <- as.numeric(sl[, -(1:5)])
    selected <- sweep(comppt$alk, 2, sl, '*')
    group <- pmax(1, findInterval(d$lbin_vector_pop, d$lbin_vector))
    kernel <- sapply(1:24, function(bin) rowSums(selected[, group == bin, drop = FALSE]))
    abundance <- if (row$FltSvy == 1) {
      replay$numbers[50, ] * (-expm1(-replay$z[50, ])) / replay$z[50, ]
    } else replay$numbers[50, ] * exp(-replay$z[50, ] * .5)
    factor <- if (row$FltSvy == 1) .445828 else .222384
    o <- composition_projection(abundance, kernel, as.numeric(row[, -(1:6)]),
      add_to = 1e-6, sample_size = row$Nsamp * factor)
    b <- pt$bins[pt$bins$Kind == 'LEN' & pt$bins$Yr == 2026 & pt$bins$Fleet == row$FltSvy, ]
    b <- b[order(b$Bin), ]
    stopifnot(nrow(b) == 24)
    record(label, paste0('endyear_length_prediction_fleet', row$FltSvy), o$prediction, b$Exp, 3e-5)
    record(label, paste0('endyear_length_loss_fleet', row$FltSvy), o$nll, sum(b$Like), 3e-5)
    length_results[[length(length_results) + 1L]] <- list(fleet = row$FltSvy, output = o, expected = b)
  }
  # Diagnostic age calculations remain separate until length conditioning is exact.
  ap <- unlist(lapply(age_results, function(a) a$output$prediction))
  ae <- unlist(lapply(age_results, function(a) a$expected$Exp))
  record(label, 'age_prediction_unconditioned_diagnostic', ap, ae, Inf)
  results[[label]] <- list(replay = replay, point = pt, index_fit = extra_fit,
                           coefficient = coef, observations = idx,
                           ages = age_results, lengths = length_results)
}
conditional <- results[['conditional-ss3']]
parameter_difference <- conditional$index_fit$par - c(conditional$point$q, conditional$point$extra)
stopifnot(max(abs(parameter_difference)) < 2e-6)
wrong_tuning <- annual_replay(results$initial$point, iterations = 1L)
controls <- data.frame(
  control = c('one hybrid iteration instead of five', 'one-year shift',
              'omit incoming plus-group survivors', 'constant apical F',
              'reuse all-active bias-adjusted population in conditional fit'),
  discrepancy = c(max(abs(wrong_tuning$rates - results$initial$replay$rates)),
    max(abs(results$initial$replay$numbers[-1, ] - results$initial$replay$numbers[-50, ])),
    max(results$initial$replay$end[, 14]), sd(results$initial$replay$rates),
    max(abs(results$initial$index_fit$par - conditional$index_fit$par))))
stopifnot(all(controls$discrepancy > 1e-4))
write.csv(controls, file.path(base, 'negative-controls.csv'), row.names = FALSE)
write.csv(data.frame(parameter = names(parameter_difference),
  start = ctl$Q_parms$INIT, native = conditional$index_fit$par,
  ss3 = c(conditional$point$q, conditional$point$extra), difference = parameter_difference),
  file.path(base, 'conditional-estimates.csv'), row.names = FALSE)
checks <- do.call(rbind, metrics)
print(checks, row.names = FALSE)
write.csv(checks, file.path(base, 'checks.csv'), row.names = FALSE)
saveRDS(results, file.path(base, 'native-results.rds'))
stopifnot(sum(checks$failures, na.rm = TRUE) == 0)

# Commit only aggregate discrepancies/controls, never full model vectors.
dir.create('docs/benchmarks/pacific-cod', recursive = TRUE, showWarnings = FALSE)
stopifnot(all(file.copy(file.path(base, c('checks.csv', 'negative-controls.csv')),
  'docs/benchmarks/pacific-cod', overwrite = TRUE)))
