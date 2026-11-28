.libPaths(c('.local/performance-baseline-library',.libPaths()))
library(RuSSt)
x <- readRDS('.local/external/ebspcod/objective-results.rds')
x[['native-fit']] <- list(model=x[['initial']]$model,
  parameters=readRDS('.local/external/ebspcod/native-full-fit.rds')$parameters)
set.seed(33026)
for(i in 1:3){
 p<-x[['initial']]$parameters; m<-x[['initial']]$model
 j<-which(m$phase>0);p[j]<-p[j]+rnorm(length(j))*1e-4
 p[59:108]<-p[59:108]-mean(p[59:108])
 x[[paste0('perturbed-',i)]]<-list(model=m,parameters=p)
}
baseline<-lapply(x,function(z)list(model=z$model,parameters=z$parameters,
  objective=cod_objective(z$model,z$parameters),prediction=cod_predict(z$model,z$parameters),
  derivative=cod_gradient(z$model,z$parameters)))
stopifnot(baseline[[1]]$derivative$nodes==13699494)
saveRDS(baseline,'.local/external/ebspcod/performance-baseline.rds')
cat('Baseline points:',length(baseline),'nodes:',baseline[[1]]$derivative$nodes,'\n')
