# Sequential paired workflows: old local checkpoint, optimized native, SS3.
# All inputs/starts/bounds/phases/final tolerance are unchanged. No Hessian.
args <- commandArgs(TRUE)
repetitions <- if(length(args))as.integer(args[1]) else 3L
stopifnot(is.finite(repetitions),repetitions>=1L)
base <- normalizePath('.local/external/ebspcod')
run_root <- tempfile('cache-timing-',tmpdir=base)
dir.create(run_root)
wrapper <- file.path(run_root,'baseline-fit.R')
writeLines(c(".libPaths(c('.local/performance-baseline-library',.libPaths()))",
             "source('scripts/fit-pacific-cod.R')"),wrapper)
rows <- list()
run_timed <- function(command,args,log,timefile) {
 t<-system.time(status<-system2('/usr/bin/time',
   c('-l','-o',shQuote(timefile),shQuote(command),args),stdout=log,stderr=log))
 stopifnot(status==0L)
 line<-grep('maximum resident set size',readLines(timefile),value=TRUE)
 stopifnot(length(line)==1L)
 list(elapsed=unname(t['elapsed']),rss=as.numeric(strsplit(trimws(line),'[[:space:]]+')[[1]][1]))
}
for(i in seq_len(repetitions)) {
 for(implementation in c('Baseline native (6f49549)','Cached native')) {
  label<-if(startsWith(implementation,'Baseline'))'baseline' else 'cached'
  output<-file.path(run_root,paste0(label,'-',i,'.rds'))
  script<-if(label=='baseline')wrapper else 'scripts/fit-pacific-cod.R'
  t<-run_timed('Rscript',c(shQuote(script),shQuote(file.path(base,'original')),shQuote(output)),
    file.path(run_root,paste0(label,'-',i,'.log')),file.path(run_root,paste0(label,'-',i,'.time')))
  fit<-readRDS(output)
  stopifnot(fit$converged)
  rows[[length(rows)+1L]]<-data.frame(repetition=i,implementation,
   elapsed_seconds=t$elapsed,fit_seconds=fit$elapsed,maximum_rss_bytes=t$rss,
   objective=fit$value,maximum_internal_gradient=fit$max_internal_gradient,
   native_iterations=fit$iterations,gradient_evaluations=fit$gradient_evaluations,converged=TRUE)
 }
 run<-file.path(run_root,paste0('ss3-',i));dir.create(run)
 files<-c('BSPcod26_14.dat','MODEL_26.1.ctl','starter.ss','forecast.ss','ss3')
 stopifnot(all(file.copy(file.path(base,'original',files),run)))
 t<-local({old<-setwd(run);on.exit(setwd(old));
   run_timed('./ss3','-nohess','run.log','elapsed.time')})
 header<-readLines(file.path(run,'ss3.par'),n=1)
 objective<-as.numeric(sub('.*Objective function value = ([^ ]+).*','\\1',header))
 gradient<-as.numeric(sub('.*Maximum gradient component = ([^ ]+).*','\\1',header))
 stopifnot(is.finite(objective),gradient<=fit$tolerance,abs(objective-fit$value)<1e-7)
 rows[[length(rows)+1L]]<-data.frame(repetition=i,implementation='SS3 executable',
  elapsed_seconds=t$elapsed,fit_seconds=NA_real_,maximum_rss_bytes=t$rss,
  objective=objective,maximum_internal_gradient=gradient,native_iterations=NA_real_,
  gradient_evaluations=NA_real_,converged=TRUE)
 x<-do.call(rbind,rows)
 write.csv(x,'docs/benchmarks/pacific-cod/cache-fit-raw.csv',row.names=FALSE)
 print(tail(x,3))
}
summary<-do.call(rbind,lapply(split(x,x$implementation),function(z)
 data.frame(implementation=z$implementation[1],repetitions=nrow(z),
  median_seconds=median(z$elapsed_seconds),minimum_seconds=min(z$elapsed_seconds),
  maximum_seconds=max(z$elapsed_seconds),median_maximum_rss_bytes=median(z$maximum_rss_bytes))))
write.csv(summary,'docs/benchmarks/pacific-cod/cache-fit-summary.csv',row.names=FALSE)
print(summary)
file.copy(file.path(run_root,'cached-1.rds'),file.path(base,'native-full-fit.rds'),overwrite=TRUE)
saveRDS(list(raw=x,summary=summary,run_root=run_root),file.path(base,'cache-benchmark.rds'))
