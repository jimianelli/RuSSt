# Sequential full-workflow timings: same original inputs/starts, active phases,
# bounds and final gradient criterion. No Hessian; optimizer/budgets/reporting differ.
args <- commandArgs(TRUE)
repetitions <- if(length(args))as.integer(args[1]) else 3L
stopifnot(is.finite(repetitions),repetitions>=1)
base <- normalizePath('.local/external/ebspcod')
rows <- list()
for(i in seq_len(repetitions)) {
  output <- file.path(base,paste0('native-full-fit-',i,'.rds'))
  log <- file.path(base,paste0('native-full-fit-',i,'.log'))
  elapsed <- system.time(status <- system2('Rscript',
    c('scripts/fit-pacific-cod.R',shQuote(file.path(base,'original')),shQuote(output)),
    stdout=log,stderr=log))[['elapsed']]
  stopifnot(status==0L)
  fit <- readRDS(output)
  rows[[length(rows)+1L]] <- data.frame(repetition=i,implementation='Rust through fresh R',
    elapsed_seconds=elapsed,fit_seconds=fit$elapsed,objective=fit$value,
    maximum_internal_gradient=fit$max_internal_gradient,converged=fit$converged)
  run <- file.path(base,paste0('full-ss3-timing-',i))
  dir.create(run,showWarnings=FALSE)
  files <- c('BSPcod26_14.dat','MODEL_26.1.ctl','starter.ss','forecast.ss','ss3')
  stopifnot(all(file.copy(file.path(base,'original',files),run,overwrite=TRUE)))
  elapsed <- local({old<-setwd(run);on.exit(setwd(old));
    t<-system.time(status<-system2('./ss3','-nohess',stdout='run.log',stderr='run-stderr.log'))
    stopifnot(status==0L);unname(t['elapsed'])})
  header <- readLines(file.path(run,'ss3.par'),n=1)
  objective <- as.numeric(sub('.*Objective function value = ([^ ]+).*','\\1',header))
  gradient <- as.numeric(sub('.*Maximum gradient component = ([^ ]+).*','\\1',header))
  stopifnot(is.finite(objective),is.finite(gradient),gradient<=fit$tolerance,
            abs(objective-fit$value)<1e-7)
  rows[[length(rows)+1L]] <- data.frame(repetition=i,implementation='SS3 executable',
    elapsed_seconds=elapsed,fit_seconds=NA_real_,objective=objective,
    maximum_internal_gradient=gradient,converged=TRUE)
  x<-do.call(rbind,rows)
  write.csv(x,'docs/benchmarks/pacific-cod/full-fit-raw.csv',row.names=FALSE)
  print(tail(x,2))
}
summary <- do.call(rbind,lapply(split(x,x$implementation),function(z)
  data.frame(implementation=z$implementation[1],repetitions=nrow(z),
    median_seconds=median(z$elapsed_seconds),minimum_seconds=min(z$elapsed_seconds),
    maximum_seconds=max(z$elapsed_seconds))))
write.csv(summary,'docs/benchmarks/pacific-cod/full-fit-summary.csv',row.names=FALSE)
print(summary)
file.copy(file.path(base,'native-full-fit-1.rds'),file.path(base,'native-full-fit.rds'),overwrite=TRUE)
