library(RuSSt)
source('scripts/pacific-cod-biology.R')
read_cod_parameters <- function(run) {
  lines <- readLines(file.path(run, 'ss3.par'))
  get <- function(label) scan(text = lines[match(paste0('# ', label, ':'), lines) + 1L], quiet = TRUE)
  family <- function(label, n) vapply(seq_len(n), function(i) get(paste0(label, '[', i, ']')), numeric(1))
  c(family('MGparm', 19), family('SRparm', 6), get('init_F[1]'),
    family('Q_parm', 2), family('selparm', 16), get('recdev_early'), get('recdev1'),
    get('parm_dev[1]'), get('parm_dev[2]'), get('parm_dev[3]'))
}
model <- read_pacific_cod(file.path(base, 'original'))
objective_checks <- list()
objective_results <- list()
observation_checks <- list()
for (label in c('initial', 'full-ss3', 'conditional-ss3')) {
  run <- file.path(base, label)
  m <- if (label == 'conditional-ss3') read_pacific_cod(run) else model
  p <- read_cod_parameters(run)
  if (label == 'initial') stopifnot(max(abs(p - m$start)) < 1e-10)
  out <- cod_objective(m, p)
  lines <- readLines(file.path(run, 'Report.sso'))
  marker <- lines[startsWith(lines, 'LIKELIHOOD report:2 ')]
  lk <- ss3_section(lines, marker, 'Component logL*Lambda')
  map <- c(catch = 'Catch', equilibrium_catch = 'Equil_catch', index = 'Survey',
    length = 'Length_comp', age = 'Age_comp', recruitment = 'Recruitment',
    initial_regime = 'InitEQ_Regime', parameter_deviations = 'Parm_devs',
    soft_bounds = 'Parm_softbounds', prior = 'Parm_priors', crash = 'Crash_Pen')
  # Soft bounds are absent (not merely zero) when disabled in starter.
  expected <- vapply(map, function(name) {
    i <- match(name, lk$Component)
    if (is.na(i) && name == 'Parm_softbounds') return(0)
    stopifnot(!is.na(i))
    as.numeric(lk[i, 2])
  }, numeric(1))
  actual <- out$components[names(map)]
  bound <- ss3_print_bound(expected)
  header <- readLines(file.path(run, 'ss3.par'), n = 1)
  total <- as.numeric(sub('.*Objective function value = ([^ ]+).*', '\\1', header))
  cat(label, 'native total:', sprintf('%.14g', out$value),
      'SS3:', sprintf('%.14g', total), 'difference:', out$value - total, '\n')
  objective_checks[[label]] <- data.frame(point = label, component = names(map),
    native = as.numeric(actual), ss3_printed = as.numeric(expected),
    absolute_difference = abs(actual - expected), print_bound = bound,
    failures = as.integer(abs(actual - expected) > bound + 1e-9))
  stopifnot(abs(out$value - total) < 2e-7,
            sum(objective_checks[[label]]$failures) == 0)
  # Independent R checks of native component equations at this parameter point.
  pars <- RuSSt:::.cod_parameters(p)
  pop <- biology_cases[[label]]$standalone
  sigma <- pars$recruitment[3]
  expected_rec <- sum(pars$recruitment_deviations^2) / (2 * sigma^2) +
    sum(pop$recruitment_bias) * log(sigma)
  expected_dev <- .5 * sum(pars$deviations^2)
  expected_regime <- .5 * ((pars$recruitment[4] + pars$recruitment[6]) *
                            (1 / pars$growth[1] - .5) / sigma)^2
  stopifnot(abs(out$components['recruitment'] - expected_rec) < 1e-11,
            abs(out$components['parameter_deviations'] - expected_dev) < 1e-11,
            abs(out$components['initial_regime'] - expected_regime) < 1e-11)
  add_observations <- function(metric, actual, expected, bound = ss3_print_bound(expected)) {
    stopifnot(length(actual) == length(expected))
    failures <- sum(abs(actual - expected) > bound + 1e-10)
    observation_checks[[length(observation_checks) + 1L]] <<- data.frame(point = label,
      metric, values = length(actual), max_absolute = max(abs(actual - expected)),
      max_print_fraction = max(abs(actual - expected) / bound), failures)
    stopifnot(failures == 0L)
  }
  lists <- biology_cases[[label]]
  for (kind in c('length', 'age')) {
    rows <- lists[[if (kind == 'length') 'lengths' else 'ages']]
    expected <- do.call(rbind, lapply(rows, function(z) z$expected$Exp))
    add_observations(paste0(kind, '_processed_bins'), out[[paste0(kind, '_prediction')]], expected)
    expected_loss <- vapply(rows, function(z) sum(z$expected$Like), numeric(1))
    bound <- vapply(rows, function(z) sum(ss3_print_bound(z$expected$Like)), numeric(1))
    add_observations(paste0(kind, '_observation_losses'), out[[paste0(kind, '_nll')]], expected_loss, bound)
  }
  indices <- lists$input$point$index
  add_observations('index_predictions', out$index, indices$Exp[indices$Use > 0])
  # Compare every used observation's predictions/loss with the earlier
  # independently orchestrated native kernels, now using the same full state.
  objective_results[[label]] <- list(model = m, parameters = p, objective = out,
    ss3_total = total, total_difference = out$value - total)
}
x <- do.call(rbind, objective_checks)
write.csv(x, file.path(base, 'objective-checks.csv'), row.names = FALSE)
write.csv(x, 'docs/benchmarks/pacific-cod/objective-checks.csv', row.names = FALSE)
saveRDS(objective_results, file.path(base, 'objective-results.rds'))
print(x, row.names = FALSE)

observations <- do.call(rbind, observation_checks)
write.csv(observations, 'docs/benchmarks/pacific-cod/native-objective-observations.csv', row.names = FALSE)
print(observations, row.names = FALSE)

# Explicit wrong-convention controls at the fitted common point.
x <- biology_cases[['full-ss3']]$input
pop <- biology_cases[['full-ss3']]$standalone
wrong_numbers <- pop$numbers * exp(-pop$total_mortality)
wrong_plus <- cod_biology(x$growth, x$selection, x$deviations, wrong_numbers)
wrong_initial <- cod_population(x$growth, x$selection, x$deviations,
  RuSSt:::.cod_parameters(objective_results[['full-ss3']]$parameters)$recruitment,
  RuSSt:::.cod_parameters(objective_results[['full-ss3']]$parameters)$recruitment_deviations,
  objective_results[['full-ss3']]$model$packet[3 + 1:50], 0)
controls <- data.frame(control = c('survivor weights instead of January weights for plus size',
                                  'omit initial fishing mortality'),
  maximum_absolute_difference = c(max(abs(wrong_plus$length_mean[15, , ] - pop$biology$length_mean[15, , ])),
    max(abs(wrong_initial$initial_equilibrium - pop$initial_equilibrium))))
stopifnot(controls$maximum_absolute_difference[1] > 1e-5,
          controls$maximum_absolute_difference[2] > 1e-3)
write.csv(controls, 'docs/benchmarks/pacific-cod/native-controls.csv', row.names = FALSE)
