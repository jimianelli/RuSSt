# Sequential paired workflows from a selected local checkpoint, current native, and SS3.
# All inputs/starts/bounds/phases/final tolerance are unchanged. No Hessian.
args <- commandArgs(TRUE)
repetitions <- if(length(args))as.integer(args[1]) else 3L
stopifnot(is.finite(repetitions),repetitions>=1L)
variant <- if (length(args) > 1L) match.arg(args[2], c('cache','annual','composition')) else 'cache'
annual <- variant == 'annual'
composition <- variant == 'composition'
workers <- if (length(args) > 2L) as.integer(args[3]) else 4L
stopifnot(workers %in% 2:16)
if (composition) {
  native <- data.frame(
    implementation = c('Previous RuSSt', 'Parallel probes', 'Fused composition', 'Both changes'),
    library = c('.local/before-composition-library', '.local/probe-only-library', '', ''),
    threads = c(NA_integer_, workers, 1L, workers))
} else {
  native <- data.frame(
    implementation = if (annual) c('Cached native (be82a85)', 'Annual native')
      else c('Baseline native (6f49549)', 'Cached native'),
    library = c(if (annual) '.local/before-causal-library' else '.local/performance-baseline-library', ''),
    threads = c(NA_integer_, NA_integer_))
}
evidence_prefix <- paste0('docs/benchmarks/pacific-cod/', variant, '-fit-')
base <- normalizePath('.local/external/ebspcod')
run_root <- tempfile(paste0(variant, '-timing-'), tmpdir = base)
dir.create(run_root)
native$script <- vapply(seq_len(nrow(native)), function(j) {
  path <- native$library[j]
  if (!nzchar(path)) return('scripts/fit-pacific-cod.R')
  stopifnot(file.exists(file.path(path, 'RuSSt', 'DESCRIPTION')))
  wrapper <- file.path(run_root, paste0('fit-', j, '.R'))
  writeLines(c(sprintf(".libPaths(c('%s',.libPaths()))", path),
               "source('scripts/fit-pacific-cod.R')"), wrapper)
  wrapper
}, character(1))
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
 fits <- vector('list', nrow(native))
 # Rotate the native order across repetitions to spread warm-up effects.
 order <- (seq_len(nrow(native)) + i - 2L) %% nrow(native) + 1L
 for (j in order) {
  label <- paste0('native-', j, '-', i)
  output <- file.path(run_root, paste0(label, '.rds'))
  args <- shQuote(c(native$script[j], file.path(base, 'original'), output))
  if (!is.na(native$threads[j])) args <- c(args, native$threads[j])
  t <- run_timed('Rscript', args, file.path(run_root, paste0(label, '.log')),
    file.path(run_root, paste0(label, '.time')))
  fit <- readRDS(output)
  stopifnot(fit$converged)
  if (!is.na(native$threads[j])) stopifnot(fit$curvature_threads == native$threads[j])
  rows[[length(rows)+1L]]<-data.frame(repetition=i,implementation=native$implementation[j],
   elapsed_seconds=t$elapsed,fit_seconds=fit$elapsed,maximum_rss_bytes=t$rss,
   objective=fit$value,maximum_internal_gradient=fit$max_internal_gradient,
   native_iterations=fit$iterations,gradient_evaluations=fit$gradient_evaluations,
   curvature_threads=if(is.null(fit$curvature_threads)) 1L else fit$curvature_threads,
   curvature_evaluations=if(is.null(fit$curvature_evaluations)) NA_real_ else fit$curvature_evaluations,
   curvature_seconds=if(is.null(fit$curvature_seconds)) NA_real_ else fit$curvature_seconds,
   converged=TRUE)
 }
 if (composition) {
  fields <- c('parameters', 'value', 'phases', 'value_evaluations', 'gradient_evaluations')
  stopifnot(identical(fits[[1]][fields], fits[[2]][fields]),
            identical(fits[[3]][fields], fits[[4]][fields]))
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
  gradient_evaluations=NA_real_,curvature_threads=NA_integer_,
  curvature_evaluations=NA_real_,curvature_seconds=NA_real_,converged=TRUE)
 x<-do.call(rbind,rows)
 write.csv(x,paste0(evidence_prefix,'raw.csv'),row.names=FALSE)
 print(tail(x,nrow(native)+1L))
}
summary<-do.call(rbind,lapply(split(x,x$implementation),function(z)
 data.frame(implementation=z$implementation[1],repetitions=nrow(z),
  median_seconds=median(z$elapsed_seconds),minimum_seconds=min(z$elapsed_seconds),
  maximum_seconds=max(z$elapsed_seconds),median_maximum_rss_bytes=median(z$maximum_rss_bytes))))
write.csv(summary,paste0(evidence_prefix,'summary.csv'),row.names=FALSE)
print(summary)
file.copy(file.path(run_root,paste0('native-',nrow(native),'-1.rds')),file.path(base,'native-full-fit.rds'),overwrite=TRUE)
saveRDS(list(raw=x,summary=summary,run_root=run_root),file.path(base,paste0(variant,'-benchmark.rds')))
