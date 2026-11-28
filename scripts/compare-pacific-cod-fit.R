library(RuSSt)
base <- '.local/external/ebspcod'
m <- read_pacific_cod(file.path(base,'original'))
fit <- readRDS(file.path(base,'native-full-fit.rds'))
stopifnot(fit$converged)
reference <- readRDS(file.path(base,'objective-results.rds'))[['full-ss3']]
p <- fit$parameters
run <- file.path(base,'native-full-point-ss3')
dir.create(run,showWarnings=FALSE)
files <- c('BSPcod26_14.dat','MODEL_26.1.ctl','starter.ss','forecast.ss','ss3')
stopifnot(all(file.copy(file.path(base,'original',files),run,overwrite=TRUE)))
s <- readLines(file.path(run,'starter.ss'));i<-grep('init_values_src:',s,fixed=TRUE)
stopifnot(length(i)==1L);s[i]<-sub('^0','1',s[i]);writeLines(s,file.path(run,'starter.ss'))
par <- readLines(file.path(base,'full-ss3/ss3.par'))
set <- function(name,value) {
  i<-match(paste0('# ',name,':'),par);stopifnot(!is.na(i))
  par[i+1L]<<-paste(sprintf('%.17g',value),collapse=' ')
}
family <- function(name,values) for(j in seq_along(values))set(paste0(name,'[',j,']'),values[j])
family('MGparm',p[1:19]);family('SRparm',p[20:25]);set('init_F[1]',p[26])
family('Q_parm',p[27:28]);family('selparm',p[29:44])
set('recdev_early',p[45:58]);set('recdev1',p[59:108])
set('parm_dev[1]',p[109:135]);set('parm_dev[2]',p[136:162]);set('parm_dev[3]',p[163:207])
writeLines(par,file.path(run,'ss3.par'))
local({old<-setwd(run);on.exit(setwd(old));stopifnot(system2('./ss3',
  c('-nohess','-phase','10','-crit','1e100','-maxfn','1'),
  stdout='run.log',stderr='run-stderr.log')==0L)})
header<-readLines(file.path(run,'ss3.par'),n=1)
ss3_at_native<-as.numeric(sub('.*Objective function value = ([^ ]+).*','\\1',header))
# Confirm that the diagnostic call made no parameter updates. ADMB's report
# counts two framework iterations even though the optimization trace is iter=0.
returned <- readLines(file.path(run,'ss3.par'))
get <- function(name) scan(text=returned[match(paste0('# ',name,':'),returned)+1L],quiet=TRUE)
family_read <- function(name,n) vapply(seq_len(n),function(i)get(paste0(name,'[',i,']')),numeric(1))
roundtrip <- c(family_read('MGparm',19),family_read('SRparm',6),get('init_F[1]'),
 family_read('Q_parm',2),family_read('selparm',16),get('recdev_early'),get('recdev1'),
 get('parm_dev[1]'),get('parm_dev[2]'),get('parm_dev[3]'))
print_bound <- .5*10^(floor(log10(pmax(abs(p),1e-100)))-11)+2e-12
stopifnot(length(roundtrip)==207L,all(abs(roundtrip-p)<=print_bound))
ss3_gradient<-as.numeric(sub('.*Maximum gradient component = ([^ ]+).*','\\1',header))
# ADMB adds a Bard boundary derivative to printed internal gradients. The native
# fit minimizes the reported historical objective and excludes this tiny
# optimizer barrier; quantify both convergence diagnostics at the native point.
g<-cod_gradient(m,p)
j<-which(m$phase>0)
barrier<-1e-6/(m$upper[j]-m$lower[j])*(1/(m$upper[j]-p[j])-1/(p[j]-m$lower[j]))
internal<-(g$gradient[j]+barrier)*pi/2*sqrt((p[j]-m$lower[j])*(m$upper[j]-p[j]))
comparison<-data.frame(metric=c('native_objective','SS3_at_native_parameters',
  'SS3_fitted_objective','native_minus_SS3_at_same_point','native_fit_minus_SS3_fit',
  'max_parameter_difference','native_internal_gradient','SS3_internal_gradient_at_native',
  'native_with_ADMB_barrier_internal_gradient'),value=c(fit$value,ss3_at_native,
  reference$ss3_total,fit$value-ss3_at_native,fit$value-reference$ss3_total,
  max(abs(p-reference$parameters)),fit$max_internal_gradient,ss3_gradient,max(abs(internal))))
stopifnot(abs(fit$value-ss3_at_native)<1e-7,
  abs(fit$value-reference$ss3_total)<1e-7,
  max(abs(p-reference$parameters))<1e-3,ss3_gradient<=fit$tolerance)
write.csv(comparison,'docs/benchmarks/pacific-cod/full-fit-comparison.csv',row.names=FALSE)
print(comparison,digits=15)
# Compare all reported objective components at the native fit point.
s<-readLines(file.path(run,'Report.sso'));i<-grep('^Component logL\\*Lambda',s)
stopifnot(length(i)==1L)
block<-strsplit(trimws(s[(i+1):(i+30)]),'[[:space:]]+')
map<-c(catch='Catch',equilibrium_catch='Equil_catch',index='Survey',length='Length_comp',
 age='Age_comp',recruitment='Recruitment',initial_regime='InitEQ_Regime',
 parameter_deviations='Parm_devs',soft_bounds='Parm_softbounds',prior='Parm_priors',crash='Crash_Pen')
components<-cod_objective(m,p)$components
expected<-vapply(map,function(n){r<-which(vapply(block,function(z)z[1]==n,logical(1)));stopifnot(length(r)==1);as.numeric(block[[r]][2])},numeric(1))
bound<-.5*10^(floor(log10(pmax(abs(expected),1e-300)))-5)
component_checks<-data.frame(component=names(map),native=components[names(map)],SS3=expected,
 absolute_difference=abs(components[names(map)]-expected),print_bound=bound)
stopifnot(all(component_checks$absolute_difference<=bound+1e-9))
write.csv(component_checks,'docs/benchmarks/pacific-cod/full-fit-components.csv',row.names=FALSE)
a<-cod_predict(m,p);b<-cod_predict(m,reference$parameters)
metrics<-c('numbers','retained_catch','spawning_output','recruitment','fishing_rates')
checks<-lapply(metrics,function(n)data.frame(metric=n,values=length(a[[n]]),
 max_absolute=max(abs(a[[n]]-b[[n]])),max_scaled=max(abs(a[[n]]-b[[n]])/pmax(1,abs(b[[n]])))))
checks<-do.call(rbind,checks)
stopifnot(max(checks$max_scaled)<1e-4)
write.csv(checks,'docs/benchmarks/pacific-cod/full-fit-predictions.csv',row.names=FALSE)
# Detailed parameter/observation comparisons remain private.
saveRDS(list(model=m,native=fit,reference=reference,prediction=a,reference_prediction=b),
 file.path(base,'full-fit-comparison.rds'))
print(checks)
