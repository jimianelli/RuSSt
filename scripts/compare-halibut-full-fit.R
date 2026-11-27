library(RuSSt)
source('scripts/halibut-parameter-file.R')
root <- '.local/external/iphc-2019-cw-long'
m <- read_halibut(file.path(root, 'original'))
f <- readRDS(file.path(root, 'native-ad-joint-tight.rds'))
s <- halibut_parameter_file(file.path(root, 'fit-full-ss3/ss3.par'))
header <- readLines(file.path(root, 'fit-full-ss3/ss3.par'), n = 1)
ss3_objective <- as.numeric(sub(
  '.*Objective function value = ([^ ]+).*',
  '\\1',
  header
))
ss3_gradient <- as.numeric(sub(
  '.*Maximum gradient component = ([^ ]+).*',
  '\\1',
  header
))
active <- which(m$phase > 0)
stopifnot(
  length(active) == 559,
  identical(f$starting_parameters, m$start),
  f$convergence == 0L,
  f$projected_gradient <= 1e-6,
  ss3_gradient < 1e-4,
  grepl('Number of parameters = 559 ', header, fixed = TRUE),
  max(abs(f$par[active] - s[active])) < 1e-5,
  abs(f$value - ss3_objective) < 1e-7,
  abs(sum(f$par[508:596])) < 1e-10,
  all(f$par[m$phase <= 0] == m$start[m$phase <= 0])
)
common <- halibut_objective(m, s)
stopifnot(abs(common$value - ss3_objective) < 1e-7)
parameters <- data.frame(
  parameter = names(m$start),
  phase = m$phase,
  rust = f$par,
  ss3 = s,
  difference = f$par - s
)
write.csv(
  parameters,
  file.path(root, 'native-full-parameter-comparison.csv'),
  row.names = FALSE
)
summary <- data.frame(
  reported_parameters = 559,
  independent_coordinates = 558,
  native_convergence = f$convergence,
  native_projected_gradient = f$projected_gradient,
  native_objective = f$value,
  ss3_objective = ss3_objective,
  ss3_reported_gradient = ss3_gradient,
  maximum_parameter_difference = max(abs(f$par[active] - s[active])),
  objective_difference = f$value - ss3_objective,
  main_deviation_sum = sum(f$par[508:596]),
  iterations = f$iterations,
  development_seconds = f$elapsed
)
write.csv(
  summary,
  file.path(root, 'full-native-summary.csv'),
  row.names = FALSE
)
print(summary, row.names = FALSE)
cat(
  'Same original starting values and final objective; native simultaneous versus SS3 phased optimization.\n'
)
cat(
  'Gradient criteria have different coordinate scaling; no ADMB gradient parity claim.\n'
)
