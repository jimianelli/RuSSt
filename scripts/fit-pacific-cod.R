# Installed-package full native fit; original files are read without modification.
library(RuSSt)
args <- commandArgs(TRUE)
with_hessian <- '--hessian' %in% args
args <- args[args != '--hessian']
stopifnot(length(args) <= 3L)
input <- if(length(args)) args[1] else '.local/external/ebspcod/original'
output <- if(length(args)>1) args[2] else '.local/external/ebspcod/native-full-fit.rds'
model <- read_pacific_cod(input)
stopifnot(sum(model$phase>0)==178L)
tolerance <- .0001
lines <- readLines(file.path(input,'starter.ss'))
line <- grep('converge_criterion:',lines,fixed=TRUE)
stopifnot(length(line)==1L)
tolerance <- scan(text=sub('#.*','',lines[line]),quiet=TRUE)
controls <- list(model = model, tolerance = tolerance)
if (length(args) > 2L) controls$curvature_threads <- as.numeric(args[3])
timing <- system.time(fit <- do.call(fit_pacific_cod, controls))
fit$elapsed <- unname(timing['elapsed'])
fit$tolerance <- tolerance
fit$objective <- cod_objective(model,fit$parameters)
fit$gradient <- cod_gradient(model,fit$parameters)
if (with_hessian) {
  fit$hessian_seconds <- unname(system.time({
    fit$hessian <- cod_hessian(model, fit$parameters)
  })['elapsed'])
  stopifnot(fit$converged, fit$hessian$positive_definite,
    nrow(fit$hessian$hessian) == 177L, fit$hessian$max_scaled_asymmetry < 1e-4)
}

stopifnot(abs(fit$value-fit$objective$value)<1e-8,
          max(abs(fit$parameters[model$phase<=0]-model$start[model$phase<=0]))==0,
          abs(sum(fit$parameters[59:108]))<1e-10)
dir.create(dirname(output),recursive=TRUE,showWarnings=FALSE)
saveRDS(fit,output)
options(digits=15)
print(fit[c('value','initial_value','iterations','value_evaluations',
            'gradient_evaluations','max_internal_gradient','converged','elapsed','phases')])
if(!fit$converged) stop('Native fit did not meet the requested final gradient criterion; saved diagnostics are not a converged fit.')
