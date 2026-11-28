library(RuSSt)
source('scripts/pacific-cod-analysis.R')
prepare_biology <- function(label) {
  run <- file.path(base, paste0(label, '-composition'))
  pt <- read_point(run)
  p <- readLines(file.path(run, 'ss3.par'))
  get <- function(name) scan(text = p[match(paste0('# ', name, ':'), p) + 1L], quiet = TRUE)
  mg <- vapply(1:19, function(j) get(paste0('MGparm[', j, ']')), numeric(1))
  sel <- vapply(1:16, function(j) get(paste0('selparm[', j, ']')), numeric(1))
  dev <- matrix(0, 50, 3)
  dev[match(2000:2026, 1977:2026), 1] <- get('parm_dev[1]')
  dev[match(2000:2026, 1977:2026), 2] <- get('parm_dev[2]')
  dev[match(1982:2026, 1977:2026), 3] <- get('parm_dev[3]')
  n <- pt$n[pt$n$Era == 'TIME' & pt$n[['Beg/Mid']] == 'B' & pt$n$Yr %in% 1977:2026, ]
  n <- as.matrix(n[match(1977:2026, n$Yr), as.character(0:14)])
  list(growth = mg, selection = sel, deviations = dev, numbers = n, point = pt)
}
biology_cases <- list()
biology_checks <- list()
add_biology <- function(point, metric, native, expected, tolerance = 1e-5) {
  stopifnot(length(native) == length(expected), all(is.finite(native)), all(is.finite(expected)))
  delta <- abs(native - expected)
  relative <- delta / pmax(abs(expected), 1)
  biology_checks[[length(biology_checks) + 1L]] <<- data.frame(point, metric,
    values = length(native), max_absolute = max(delta), max_scaled = max(relative),
    tolerance, failures = sum(relative > tolerance))
}
for (label in c('initial', 'full-ss3', 'conditional-ss3')) {
  x <- prepare_biology(label)
  o <- cod_biology(x$growth, x$selection, x$deviations, x$numbers)
  report <- x$point$lines
  sizes <- ss3_section(report, 'MEAN_SIZE_TIMESERIES report:49', 'Morph Yr Seas SubSeas')
  expected <- array(0, c(15, 2, 50))
  for (y in 1977:2026) for (t in 1:2) {
    r <- sizes[sizes$Yr == y & sizes$SubSeas == t, as.character(0:14)]
    stopifnot(nrow(r) == 1)
    expected[, t, y - 1976] <- as.numeric(r)
  }
  # Three terminal young-age means in the fitted Report table are reset
  # after their keys have been made. Test all other means directly and cross-
  # check these three against independently printed ALK SD / fixed CV_young.
  mask <- array(TRUE, dim(expected))
  if (label == 'full-ss3') {
    cells <- rbind(c(2, 1, 50), c(1, 2, 50), c(2, 2, 50))
    mask[cells] <- FALSE
    sd_lines <- report[startsWith(report, 'sdsize ')]
    printed_sd <- lapply(sd_lines, function(z) scan(text = sub('^sdsize ', '', z), quiet = TRUE))
    sd <- c(printed_sd[[1]][2], printed_sd[[2]][1:2])
    stopifnot(all(abs(o$length_mean[cells] - sd / x$growth[6]) <=
                    ss3_print_bound(sd) / x$growth[6]))
    add_biology(label, 'terminal_means_from_ALK_sd', o$length_mean[cells], sd / x$growth[6])
  }
  add_biology(label, 'mean_size_direct', o$length_mean[mask], expected[mask])
  stopifnot(all(abs(o$length_mean[mask] - expected[mask]) <= ss3_print_bound(expected[mask])))
  mg <- ss3_section(report, 'MGparm_By_Year_after_adjustments report:7', 'Yr')
  mg <- mg[match(1977:2026, mg$Yr), ]
  add_biology(label, 'annual_growth_parameters', o$growth_parameters,
    as.matrix(mg[, c('L_at_Amin_Fem_GP_1', 'L_at_Amax_Fem_GP_1',
                    'VonBert_K_Fem_GP_1', 'Richards_Fem_GP_1')]))
  w <- x$point$weights
  w <- as.matrix(w[match(1977:2026, w$Yr), as.character(0:14)])
  add_biology(label, 'beginning_weight', t(o$beginning_weight), w)
  for (f in 1:2) {
    s <- x$point$sel[x$point$sel$Factor == 'Asel2' & x$point$sel$Fleet == f, ]
    s <- as.matrix(s[match(1977:2026, s$Yr), as.character(0:14)])
    add_biology(label, paste0('age_selection_fleet', f), t(o$age_selection[, f, ]), s)
    w <- x$point$sel[x$point$sel$Factor == 'bodywt' & x$point$sel$Fleet == f, ]
    w <- as.matrix(w[match(1977:2026, w$Yr), as.character(0:14)])
    add_biology(label, paste0('selected_weight_fleet', f), t(o$selected_weight[, f, ]), w * s)
    sl <- x$point$lsel[x$point$lsel$Factor == 'Lsel' & x$point$lsel$Fleet == f, ]
    ls <- t(vapply(1977:2026, function(y) {
      i <- which.max(ifelse(sl$Yr <= y, sl$Yr, -Inf))
      as.numeric(sl[i, -(1:5)])
    }, numeric(121)))
    add_biology(label, paste0('length_selection_fleet', f), t(o$length_selection[, f, ]), ls)
  }
  fec <- x$point$sel[x$point$sel$Factor == 'Fecund', ]
  fec <- as.matrix(fec[match(1977:2026, fec$Yr), as.character(0:14)])
  add_biology(label, 'fecundity', t(o$fecundity), fec)
  add_biology(label, 'endyear_ALK', t(o$age_length_key[, , 2, 50]), x$point$alk)
  biology_cases[[label]] <- list(input = x, native = o, expected_mean = expected)
}
biology_checks <- do.call(rbind, biology_checks)
print(biology_checks, row.names = FALSE)
saveRDS(biology_cases, file.path(base, 'biology-results.rds'))
write.csv(biology_checks, file.path(base, 'biology-checks.csv'), row.names = FALSE)

stopifnot(sum(biology_checks$failures) == 0L)
file.copy(file.path(base, 'biology-checks.csv'), 'docs/benchmarks/pacific-cod/biology-checks.csv', overwrite = TRUE)

# Feed native numbers into the growth plus-group coupling. Starting future
# numbers at zero avoids using any reported age-13/14 ratios in this replay.
# The system is causal, so repeated passes stabilize one or more years at a
# time; fail if it has not settled within the full 50-year horizon.
replay_generated_biology <- function(input, recruitments, catches) {
  state_input <- matrix(0, 50, 15)
  state_input[1, ] <- input$numbers[1, ]
  for (pass in 1:51) {
    bio <- cod_biology(input$growth, input$selection, input$deviations, state_input)
    n <- z <- dead <- matrix(0, 50, 15)
    f <- spawn <- catch <- numeric(50)
    state <- matrix(input$numbers[1, ], 1)
    for (y in 1:50) {
      n[y, ] <- state
      next_r <- if (y < 50) recruitments[y + 1L] else 0
      o <- hybrid_step(state, matrix(input$growth[1], 1, 15),
        array(bio$selected_weight[, 1, y], c(1, 15, 1)),
        array(bio$age_selection[, 1, y], c(1, 15, 1)), catches[y], next_r,
        spawning_weights = matrix(bio$fecundity[, y], 1), max_f = 3, iterations = 5L)
      f[y] <- o$fishing_rates
      spawn[y] <- o$spawning_output
      catch[y] <- o$retained_catch
      z[y, ] <- o$total_mortality
      dead[y, ] <- o$catch_numbers
      state <- o$next_numbers
    }
    difference <- max(abs(n - state_input) / pmax(abs(n), 1))
    if (difference < 1e-13) break
    state_input <- n
  }
  stopifnot(difference < 1e-13)
  list(numbers = n, z = z, rates = f, catches = dead, spawn = spawn,
       retained_catch = catch, biology = bio, passes = pass)
}
new_checks <- list()
record_native <- function(point, metric, a, b, tolerance = 3e-5) {
  stopifnot(length(a) == length(b), all(is.finite(a)), all(is.finite(b)))
  delta <- abs(a - b)
  scaled <- delta / pmax(abs(b), 1)
  new_checks[[length(new_checks) + 1L]] <<- data.frame(point, metric,
    values = length(a), max_absolute = max(delta), max_scaled = max(scaled),
    tolerance, failures = sum(scaled > tolerance))
}
error_keys <- lapply(1:2, function(i) {
  means <- as.numeric(d$ageerror[2 * i - 1L, ])
  if (all(means == -1)) means <- 0:14 + .5
  normal_error_key(means, as.numeric(d$ageerror[2 * i, ]), d$agebin_vector[-1])
})
for (label in names(biology_cases)) {
  x <- biology_cases[[label]]$input
  pt <- x$point
  recruits <- x$numbers[, 1]
  catches <- vapply(1977:2026, function(y) d$catch$catch[d$catch$year == y & d$catch$fleet == 1], numeric(1))
  replay <- replay_generated_biology(x, recruits, catches)
  o <- replay$biology
  record_native(label, 'generated_biology_numbers', replay$numbers, x$numbers)
  record_native(label, 'generated_biology_F', replay$rates, results[[label]]$replay$rates)
  record_native(label, 'generated_biology_catch', replay$catches, results[[label]]$replay$catches)
  sr <- pt$sr[match(as.character(1977:2026), pt$sr$Yr), ]
  record_native(label, 'generated_biology_spawn', replay$spawn, sr$SpawnBio)
  record_native(label, 'native_age_error_keys', unlist(error_keys), unlist(pt$agekeys), 1e-6)
  lengths <- ages <- list()
  for (kind in c('LEN', 'AGE')) {
    data <- if (kind == 'LEN') d$lencomp else d$agecomp
    for (j in which(data$FltSvy > 0)) {
      row <- data[j, ]
      y <- row$Yr - 1976
      f <- row$FltSvy
      selected <- sweep(t(o$age_length_key[, , 2, y]), 2,
                        o$length_selection[, f, y], '*')
      if (kind == 'LEN') {
        group <- pmax(1, findInterval(d$lbin_vector_pop, d$lbin_vector))
        kernel <- sapply(1:24, function(bin) rowSums(selected[, group == bin, drop = FALSE]))
        observed <- as.numeric(row[, -(1:6)])
        factor <- if (f == 1) .445828 else .222384
        abundance <- if (f == 1) replay$numbers[y, ] * (-expm1(-replay$z[y, ])) / replay$z[y, ] else
          replay$numbers[y, ] * exp(-replay$z[y, ] * ((row$Seas - 1) / 12))
      } else {
        eligible <- d$lbin_vector_pop >= row$Lbin_lo & d$lbin_vector_pop <= row$Lbin_hi
        kernel <- error_keys[[row$Ageerr]] * rowSums(selected[, eligible, drop = FALSE])
        observed <- as.numeric(row[, -(1:9)])
        factor <- .485871
        abundance <- replay$numbers[y, ] * exp(-replay$z[y, ] * ((row$Seas - 1) / 12))
      }
      out <- composition_projection(abundance, kernel, observed, add_to = 1e-6,
                                     sample_size = row$Nsamp * factor)
      b <- pt$bins[pt$bins$Kind == kind & pt$bins$Yr == row$Yr &
                     pt$bins$Fleet == f & pt$bins$Nsamp_in == row$Nsamp, ]
      if (kind == 'AGE') b <- b[b$Lbin_lo == row$Lbin_lo & b$Lbin_hi == row$Lbin_hi, ]
      b <- b[order(b$Bin), ]
      stopifnot(nrow(b) == length(observed))
      if (kind == 'LEN') lengths[[length(lengths) + 1L]] <- list(year = row$Yr, fleet = f, output = out, expected = b) else
        ages[[length(ages) + 1L]] <- list(year = row$Yr, fleet = f, output = out, expected = b)
    }
  }
  for (kind in c('LEN', 'AGE')) {
    obs <- if (kind == 'LEN') lengths else ages
    record_native(label, paste0(kind, '_all_processed_predictions'),
      unlist(lapply(obs, function(z) z$output$prediction)), unlist(lapply(obs, function(z) z$expected$Exp)))
    record_native(label, paste0(kind, '_all_processed_observations'),
      unlist(lapply(obs, function(z) z$output$observed)), unlist(lapply(obs, function(z) z$expected$Obs)), 1e-6)
    record_native(label, paste0(kind, '_all_observation_losses'),
      vapply(obs, function(z) z$output$nll, numeric(1)), vapply(obs, function(z) sum(z$expected$Like), numeric(1)))
  }
  idx <- d$CPUE[d$CPUE$index == 2, ]
  coefficient <- vapply(seq_len(nrow(idx)), function(j) {
    y <- idx$year[j] - 1976
    sum(replay$numbers[y, ] * exp(-replay$z[y, ] * ((idx$seas[j] - 1) / 12)) *
          o$age_selection[, 2, y]) + 1e-6
  }, numeric(1))
  ix <- pt$index[pt$index$Use > 0, ]
  record_native(label, 'generated_biology_indices', coefficient * exp(pt$q), ix$Exp)
  biology_cases[[label]]$generated_replay <- replay
  biology_cases[[label]]$lengths <- lengths
  biology_cases[[label]]$ages <- ages
  biology_cases[[label]]$native_index_fit <- fit_index_variance(coefficient, idx$obs, idx$se_log,
    start = ctl$Q_parms$INIT, lower = ctl$Q_parms$LO, upper = ctl$Q_parms$HI)
}
new_checks <- do.call(rbind, new_checks)
print(new_checks, row.names = FALSE)
write.csv(new_checks, file.path(base, 'generated-biology-checks.csv'), row.names = FALSE)
saveRDS(biology_cases, file.path(base, 'biology-results.rds'))
stopifnot(sum(new_checks$failures) == 0)
file.copy(file.path(base, 'generated-biology-checks.csv'), 'docs/benchmarks/pacific-cod/generated-biology-checks.csv', overwrite = TRUE)

population_checks <- list()
for (label in names(biology_cases)) {
  x <- biology_cases[[label]]$input
  p <- readLines(file.path(base, paste0(label, '-composition'), 'ss3.par'))
  get <- function(name) scan(text = p[match(paste0('# ', name, ':'), p) + 1L], quiet = TRUE)
  sr <- vapply(1:6, function(j) get(paste0('SRparm[', j, ']')), numeric(1))
  rd <- c(get('recdev_early'), get('recdev1'))
  catches <- vapply(1977:2026, function(y) d$catch$catch[d$catch$year == y & d$catch$fleet == 1], numeric(1))
  native <- cod_population(x$growth, x$selection, x$deviations, sr, rd,
    catches, get('init_F[1]'), bias_active = rep(label != 'conditional-ss3', 2))
  # No report states enter cod_population. Every value below is output-only
  # compared with an independently evaluated pinned executable report.
  add <- function(metric, actual, expected) {
    bound <- ss3_print_bound(expected)
    stopifnot(length(actual) == length(expected))
    population_checks[[length(population_checks) + 1L]] <<- data.frame(point = label,
      metric, values = length(actual), max_absolute = max(abs(actual - expected)),
      max_print_fraction = max(abs(actual - expected) / bound),
      failures = sum(abs(actual - expected) > bound + 128 * .Machine$double.eps * pmax(abs(expected), 1)))
  }
  add('standalone_January_numbers', native$numbers, x$numbers)
  sr_table <- x$point$sr[match(as.character(1977:2026), x$point$sr$Yr), ]
  add('standalone_spawning_output', native$spawning_output, sr_table$SpawnBio)
  add('standalone_realized_recruitment', native$recruitment, sr_table$pred_recr)
  ni <- x$point$n[x$point$n$Era == 'INIT' & x$point$n[['Beg/Mid']] == 'B', as.character(0:14)]
  nv <- x$point$n[x$point$n$Era == 'VIRG' & x$point$n[['Beg/Mid']] == 'B', as.character(0:14)]
  add('standalone_initial_equilibrium', native$initial_equilibrium, as.numeric(ni))
  add('standalone_virgin_equilibrium', native$virgin_numbers, as.numeric(nv))
  cb <- x$point$cb[match(as.character(1977:2026), x$point$cb$Yr), ]
  add('standalone_retained_catches', native$retained_catch, cb$Exp)
  ca <- x$point$catch[x$point$catch$Era == 'TIME' & x$point$catch$Yr %in% 1977:2026, ]
  ca <- as.matrix(ca[match(1977:2026, ca$Yr), as.character(0:14)])
  add('standalone_catches_at_age', native$catch_numbers, ca)
  mids <- x$point$n[x$point$n$Era == 'TIME' & x$point$n[['Beg/Mid']] == 'M' & x$point$n$Yr %in% 1977:2026, ]
  mids <- as.matrix(mids[match(1977:2026, mids$Yr), as.character(0:14)])
  add('standalone_midyear_numbers', native$numbers * exp(-native$total_mortality / 2), mids)
  biology_cases[[label]]$standalone <- native
}
population_checks <- do.call(rbind, population_checks)
print(population_checks, row.names = FALSE)
write.csv(population_checks, file.path(base, 'standalone-population-checks.csv'), row.names = FALSE)
saveRDS(biology_cases, file.path(base, 'biology-results.rds'))
stopifnot(sum(population_checks$failures) == 0)
file.copy(file.path(base, 'standalone-population-checks.csv'), 'docs/benchmarks/pacific-cod/standalone-population-checks.csv', overwrite = TRUE)
