library(RuSSt)
base <- '.local/external/ebspcod'
results <- readRDS(file.path(base, 'objective-results.rds'))
# Request an initial-point gradient, not optimization. maxfn=0 gives all-zero
# gradients in this executable; one evaluation and a huge criterion retains
# the starts and produces the actual derivative vector.
run <- file.path(base,'gradient-initial')
dir.create(run, showWarnings=FALSE)
files <- c('BSPcod26_14.dat','MODEL_26.1.ctl','starter.ss','forecast.ss','ss3')
stopifnot(all(file.copy(file.path(base,'original',files),run,overwrite=TRUE)))
status <- local({old<-setwd(run);on.exit(setwd(old));
  system2('./ss3',c('-nohess','-phase','10','-crit','1e100','-maxfn','1'),
    stdout='run.log',stderr='run-stderr.log')})
stopifnot(status==0L)
run <- file.path(base,'gradient-full-ss3')
dir.create(run,showWarnings=FALSE)
files <- c('BSPcod26_14.dat','MODEL_26.1.ctl','starter.ss','forecast.ss','ss3')
stopifnot(all(file.copy(file.path(base,'original',files),run,overwrite=TRUE)))
file.copy(file.path(base,'full-ss3/ss3.par'),run,overwrite=TRUE)
s<-readLines(file.path(run,'starter.ss'));i<-grep('init_values_src:',s,fixed=TRUE);stopifnot(length(i)==1);s[i]<-sub('^0','1',s[i]);writeLines(s,file.path(run,'starter.ss'))
local({old<-setwd(run);on.exit(setwd(old));stopifnot(system2('./ss3',c('-nohess','-phase','10','-crit','1e100','-maxfn','1'),stdout='run.log',stderr='run-stderr.log')==0)})


rows <- list()
for (label in c('initial', 'full-ss3')) {
  x <- results[[label]]; m <- x$model; p <- x$parameters
  g <- cod_gradient(m, p)
  stopifnot(abs(g$value - cod_objective(m, p)$value) < 1e-8)
  active <- which(m$phase > 0)
  for (j in active) {
    d <- numeric(207); d[j] <- 1
    if (j %in% 59:108) d[59:108] <- d[59:108] - mean(d[59:108])
    for (relative_step in c(1e-6, 3e-7, 1e-7)) {
      h <- relative_step * (1 + abs(p[j]))
      fd <- (cod_objective(m, p+h*d)$value-cod_objective(m, p-h*d)$value)/(2*h)
      ad <- sum(g$unconstrained_gradient*d)
      rows[[length(rows)+1L]] <- data.frame(point=label, slot=j,
        step=h, reverse=ad, centered=fd, scaled_error=abs(ad-fd)/(1+abs(ad)))
    }
  }
}
x <- do.call(rbind, rows)
# Require the finer check in every active direction to agree; near a stationary
# point absolute cancellation dominates the printed tiny derivatives.
write.csv(x, file.path(base, "native-gradient-checks.csv"),row.names=FALSE)
print(head(x[order(-x$scaled_error),],20))
stopifnot(max(x$scaled_error[x$step == ave(x$step, x$point, x$slot, FUN=min)]) < 2e-5)
write.csv(x, file.path(base, 'native-gradient-checks.csv'),row.names=FALSE)
finest <- x[x$step == ave(x$step,x$point,x$slot,FUN=min),]
summary <- aggregate(scaled_error~point,finest,max)
print(summary)
write.csv(summary,'docs/benchmarks/pacific-cod/gradient-native-summary.csv',row.names=FALSE)

# Executable gradients are in ADMB's internal sine-bounded coordinates.
ss3_rows <- list()
points <- c(initial='gradient-initial', 'full-ss3'='gradient-full-ss3')
if(file.exists(file.path(base,'native-full-fit.rds')) &&
   file.exists(file.path(base,'native-full-point-ss3/Report.sso'))) {
  results[['native-fit']] <- list(model=results[['initial']]$model,
    parameters=readRDS(file.path(base,'native-full-fit.rds'))$parameters)
  points <- c(points,'native-fit'='native-full-point-ss3')
}
for (label in names(points)) {
  run <- file.path(base,points[[label]])
  lines <- readLines(file.path(run,'Report.sso'))
  i <- grep('^Num Label Value Active_Cnt ',lines)
  stopifnot(length(i)==1L)
  raw <- strsplit(trimws(lines[(i+1):(i+222)]),'[[:space:]]+')
  stopifnot(length(raw)==222, identical(vapply(raw, function(z) as.integer(z[1]),integer(1)),1:222))
  map <- c(1:25,105:107,108:123,26:89,124:222)
  raw <- raw[map]
  z <- results[[label]]; p <- z$parameters; m <- z$model
  g <- cod_gradient(m,p)$gradient
  active <- which(m$phase>0)
  expected <- vapply(raw[active],function(z)as.numeric(z[12]),numeric(1))
  internal <- g[active]*pi/2*sqrt((p[active]-m$lower[active])*(m$upper[active]-p[active]))
  # ADMB's boundp also differentiates its Bard boundary barrier. It is absent
  # from SS3's reported scientific objective, but present in printed gradients.
  # Source: ADMB13.2 linad99/boundfun.cpp, pen=1e-6/(hi-lo).
  barrier <- 1e-6/(m$upper[active]-m$lower[active]) *
    (1/(m$upper[active]-p[active])-1/(p[active]-m$lower[active]))
  corrected <- internal + barrier*pi/2*
    sqrt((p[active]-m$lower[active])*(m$upper[active]-p[active]))
  # Six significant digit print bound plus an explicit 2e-8 absolute allowance
  # for cancellation/serialization near stationarity. Retain uncorrected data.
  bound <- .5*10^(floor(log10(pmax(abs(expected),1e-300)))-5)
  compare <- data.frame(point=label,slot=active,reverse_internal=internal,
    SS3=expected,absolute_difference=abs(internal-expected),
    with_ADMB_barrier=corrected,corrected_difference=abs(corrected-expected),print_bound=bound)
  ss3_rows[[label]] <- compare
}
compare <- do.call(rbind,ss3_rows)
write.csv(compare,file.path(base,'executable-gradient-checks.csv'),row.names=FALSE)
print(aggregate(absolute_difference~point,compare,max))
print(head(compare[order(-compare$absolute_difference/(1+abs(compare$SS3))),],10))
stopifnot(all(compare$corrected_difference <= compare$print_bound + 2e-8))
summary <- do.call(rbind,lapply(split(compare,compare$point),function(z)
  data.frame(point=z$point[1],entries=nrow(z),
    maximum_uncorrected_difference=max(z$absolute_difference),
    maximum_corrected_difference=max(z$corrected_difference),
    outside_print_bound=sum(z$corrected_difference>z$print_bound),
    outside_print_plus_2e8=sum(z$corrected_difference>z$print_bound+2e-8))))
write.csv(summary,'docs/benchmarks/pacific-cod/gradient-executable-summary.csv',row.names=FALSE)

z<-results[['initial']];g<-cod_gradient(z$model,z$parameters)
j<-59:108;chain<-pi/2*sqrt((z$parameters[j]-z$model$lower[j])*(z$model$upper[j]-z$parameters[j]))
controls<-data.frame(control=c('omit recruitment zero-sum tangent','omit sine-bound scale',
  'omit ADMB barrier at fitted point'),maximum_difference=c(
  max(abs((g$unconstrained_gradient[j]-g$gradient[j])*chain)),
  max(abs(g$gradient[z$model$phase>0]-ss3_rows[['initial']]$with_ADMB_barrier)),
  max(ss3_rows[['full-ss3']]$absolute_difference)))
stopifnot(controls$maximum_difference[1]>1,controls$maximum_difference[2]>1,
          controls$maximum_difference[3]>1e-7)
write.csv(controls,'docs/benchmarks/pacific-cod/gradient-controls.csv',row.names=FALSE)
