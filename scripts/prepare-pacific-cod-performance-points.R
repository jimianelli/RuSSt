args <- commandArgs(TRUE)
variant <- if (length(args)) match.arg(args[1], c('cache','annual','composition')) else 'cache'
library_path <- switch(variant, cache = '.local/performance-baseline-library',
  annual = '.local/before-causal-library', composition = '.local/before-composition-library')
stopifnot(file.exists(file.path(library_path, 'RuSSt', 'DESCRIPTION')))
.libPaths(c(library_path,.libPaths()))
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
expected_nodes <- switch(variant, cache = 13699494, annual = 4043050, composition = 1896124)
stopifnot(baseline[[1]]$derivative$nodes == expected_nodes)
file <- switch(variant, cache = 'performance-baseline.rds', annual = 'before-causal.rds',
  composition = 'before-composition.rds')
saveRDS(baseline,file.path('.local/external/ebspcod',file))
cat('Baseline points:',length(baseline),'nodes:',baseline[[1]]$derivative$nodes,'\n')
