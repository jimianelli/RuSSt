# A baseline built at 6f49549 and seven private common parameter points are
# prepared before changing the evaluator. No reference states feed the model.
library(RuSSt)
base <- '.local/external/ebspcod'
reference <- readRDS(file.path(base,'performance-baseline.rds'))
rows <- lapply(names(reference),function(point){
  x<-reference[[point]];m<-x$model;p<-x$parameters
  objective<-cod_objective(m,p);prediction<-cod_predict(m,p);g<-cod_gradient(m,p)
  active<-cod_gradient(m,p,active_only=TRUE)
  j<-which(m$phase>0)
  active_error<-max(abs(g$gradient[j]-x$derivative$gradient[j]))
  scaled_error<-max(abs(g$unconstrained_gradient-x$derivative$unconstrained_gradient)/
                     (1+abs(x$derivative$unconstrained_gradient)))
  stopifnot(identical(objective,x$objective),identical(prediction,x$prediction),
            scaled_error<1e-9,g$nodes<x$derivative$nodes,
            abs(active$value-g$value)<1e-9,
            max(abs(active$gradient[j]-g$gradient[j]))<1e-7,
            all(active$unconstrained_gradient[m$phase<=0]==0))
  data.frame(point,objective_difference=objective$value-x$objective$value,
    prediction_max_absolute=max(abs(unlist(prediction)-unlist(x$prediction))),
    active_gradient_max_absolute=active_error,all_gradient_max_scaled=scaled_error,
    baseline_nodes=x$derivative$nodes,cached_nodes=g$nodes,active_nodes=active$nodes,
    active_recording_max_difference=max(abs(active$gradient[j]-g$gradient[j])))
})
x<-do.call(rbind,rows)
write.csv(x,'docs/benchmarks/pacific-cod/cache-equivalence.csv',row.names=FALSE)
print(x,digits=12)
