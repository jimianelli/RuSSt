# Run each recording strategy in a fresh R process; prepare both libraries first.
args <- commandArgs(TRUE)
variant <- if(length(args))args[1] else 'cached'
stopifnot(variant %in% c('baseline','cached','before-annual','annual'))
if(variant=='baseline').libPaths(c('.local/performance-baseline-library',.libPaths()))
if(variant=='before-annual').libPaths(c('.local/before-causal-library',.libPaths()))
library(RuSSt)
m<-read_pacific_cod('.local/external/ebspcod/original')
rows<-list()
for(stage in c(1L,2L,3L,6L,7L,10L)) {
 point<-m;point$phase[point$phase>stage]<- -1L
 evaluate<-if(variant=='baseline')function()cod_gradient(point) else
   function()cod_gradient(point,active_only=TRUE)
 g<-evaluate()
 timing<-replicate(3,system.time(for(i in 1:10)g<-evaluate())[['elapsed']]/10)
 rows[[length(rows)+1L]]<-data.frame(variant,phase=stage,active_entries=sum(point$phase>0),
   nodes=g$nodes,median_seconds=median(timing),minimum_seconds=min(timing),maximum_seconds=max(timing))
}
x<-do.call(rbind,rows)
write.csv(x,paste0('docs/benchmarks/pacific-cod/gradient-profile-',variant,'.csv'),row.names=FALSE)
print(x)
