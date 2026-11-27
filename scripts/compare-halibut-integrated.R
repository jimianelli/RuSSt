library(RuSSt)
source('scripts/ss3-report.R')
source('tests/testthat/helper-ss3-fished.R')
source('scripts/halibut-parameter-file.R')
root <- '.local/external/iphc-2019-cw-long'
model <- read_halibut(file.path(root, 'original'))
rows <- list()
add <- function(point, metric, pred, expected) {
  stopifnot(length(pred) == length(expected), all(is.finite(expected)))
  bound <- ss3_print_bound(expected)
  # Separate floating-point slack, not a fitted tolerance.
  slack <- 128 * .Machine$double.eps * pmax(abs(expected), 1)
  delta <- abs(pred - expected)
  rows[[length(rows) + 1L]] <<- data.frame(
    point,
    metric,
    n = length(pred),
    max_absolute = max(delta),
    max_bound_fraction = max(delta / pmax(bound, 1e-20)),
    failures = sum(delta > bound + slack)
  )
}
for (point in c('initial', 'ss3_fitted', 'native_fitted')) {
  run <- file.path(
    root,
    if (point == 'initial') {
      'run-v3.30.26'
    } else if (point == 'ss3_fitted') {
      'fit-full-ss3'
    } else {
      'native-point-ss3'
    }
  )
  par <- if (point == 'native_fitted') {
    readRDS(file.path(root, 'native-ad-joint-tight.rds'))$par
  } else if (point == 'initial') {
    model$start
  } else {
    halibut_parameter_file(file.path(run, 'ss3.par'))
  }
  if (point == 'initial') {
    stopifnot(
      max(abs(par - halibut_parameter_file(file.path(run, 'ss3.par')))) < 1e-12
    )
  }
  o <- halibut_objective(model, par)
  r <- readLines(file.path(run, 'Report.sso'), warn = FALSE)
  stopifnot(grepl('#V3.30.26.00;', r[1], fixed = TRUE))
  n <- ss3_section(r, 'NUMBERS_AT_AGE report:35', 'Area Bio_Pattern Sex')
  a <- ss3_section(r, 'AGE_SELEX report:32', 'Factor Fleet Yr')
  c <- ss3_section(r, 'CATCH_AT_AGE report:40', 'Area Fleet Sex')
  nn <- array(NA_real_, c(2, 31, 132))
  ss <- array(NA_real_, c(2, 31, 6, 132))
  cc <- array(NA_real_, c(2, 31, 5, 132))
  for (y in 1888:2019) {
    x <- n[n$Yr == y & n$Era == 'TIME' & n[['Beg/Mid']] == 'B', ]
    x <- x[order(x$Sex), ]
    stopifnot(nrow(x) == 2)
    nn[,, y - 1887] <- unname(as.matrix(x[, as.character(0:30)]))
    for (f in 1:6) {
      x <- a[a$Yr == y & a$Fleet == f & a$Factor == 'Asel2', ]
      x <- x[order(x$Sex), ]
      stopifnot(nrow(x) == 2)
      ss[,, f, y - 1887] <- unname(as.matrix(x[, as.character(0:30)]))
    }
    for (f in 1:5) {
      x <- c[c$Yr == y & c$Fleet == f & c$Era == 'TIME', ]
      x <- x[order(x$Sex), ]
      stopifnot(nrow(x) == 2)
      cc[,, f, y - 1887] <- unname(as.matrix(x[, as.character(0:30)]))
    }
  }
  add(point, 'January_numbers', o$numbers, nn)
  add(point, 'selection', o$selectivity, ss)
  add(point, 'dead_catch_numbers', o$catch_numbers, cc)
  at <- which(startsWith(r, 'Yr SpawnBio exp_recr'))
  rest <- r[at:length(r)]
  rest <- rest[seq_len(which(!nzchar(trimws(rest)))[1] - 1)]
  sr <- read.table(
    text = paste(rest, collapse = '\n'),
    header = TRUE,
    fill = TRUE
  )
  yr <- suppressWarnings(as.numeric(sr$Yr))
  sr <- sr[!is.na(yr) & yr >= 1888 & yr <= 2019, ]
  stopifnot(nrow(sr) == 132)
  add(point, 'spawning_biomass', o$spawning_biomass, sr$SpawnBio)
  add(point, 'realized_recruitment', o$recruitment, sr$pred_recr)
  idx <- ss3_section(r, 'INDEX_2 report:22 annual', 'Fleet Fleet_name')
  add(point, 'index_prediction', o$index, idx$Exp)
  comp <- readLines(file.path(run, 'CompReport.sso'), warn = FALSE)
  at <- match('Composition_Database', comp)
  header <- comp[at + 1]
  lines <- comp[(at + 2):length(comp)]
  lines <- lines[lengths(strsplit(trimws(lines), '[[:space:]]+')) == 27]
  bins <- read.table(
    text = paste(c(header, lines), collapse = '\n'),
    header = TRUE,
    check.names = FALSE
  )
  bins <- bins[bins$Kind == 'AGE', ]
  key <- function(y, f, s, e) paste(y, f, s, e, sep = '/')
  keys <- key(
    model$age$Yr,
    model$age$FltSvy,
    model$age$Gender,
    model$age$Ageerr
  )
  stopifnot(!anyDuplicated(keys))
  group <- match(key(bins$Yr, bins$Fleet, bins$Sexes, bins$Ageerr), keys)
  stopifnot(!anyNA(group))
  col <- bins$Bin - 1L + (bins$Sex - 1L) * 24L
  pred <- o$age_prediction[cbind(group, col)]
  add(point, 'processed_age_prediction', pred, bins$Exp)
  add(
    point,
    'processed_age_observed',
    o$age_observed[cbind(group, col)],
    bins$Obs
  )
  loss <- vapply(
    seq_len(nrow(model$age)),
    function(i) sum(bins$Like[group == i]),
    numeric(1)
  )
  # Sum of separately printed bin terms needs the sum of their print bounds.
  sum_bound <- vapply(
    seq_len(nrow(model$age)),
    function(i) sum(ss3_print_bound(bins$Like[group == i])),
    numeric(1)
  )
  rows[[length(rows) + 1L]] <- data.frame(
    point,
    metric = 'age_observation_loss',
    n = length(loss),
    max_absolute = max(abs(o$age_nll - loss)),
    max_bound_fraction = max(abs(o$age_nll - loss) / sum_bound),
    failures = sum(abs(o$age_nll - loss) > sum_bound + 1e-10)
  )
  likelihood <- ss3_section(
    r,
    paste(
      'LIKELIHOOD report:2',
      if (point == 'initial') '61152.2' else '-10.3384'
    ),
    'Component logL*Lambda'
  )
  expected <- as.numeric(likelihood[
    match(
      c(
        'Survey',
        'Age_comp',
        'Recruitment',
        'Parm_priors',
        'Crash_Pen',
        'Forecast_Recruitment'
      ),
      likelihood$Component
    ),
    2
  ])
  add(point, 'objective_components', o$components[1:6], expected)
  expected_total <- as.numeric(sub(
    '.*Objective function value = ([^ ]+).*',
    '\\1',
    readLines(file.path(run, 'ss3.par'), n = 1)
  ))
  cat(point, 'total discrepancy:', o$value - expected_total, '\n')
  stopifnot(abs(o$value - expected_total) < 2e-7)
}
x <- do.call(rbind, rows)
print(x, row.names = FALSE)
write.csv(x, file.path(root, 'integrated-checks.csv'), row.names = FALSE)
cat('Report-only printing-bound failures:', sum(x$failures), '\n')
stopifnot(sum(x$failures) == 0)
