# Freeze the population/growth/selection at original starts; estimate only q/SD.
x <- readRDS('.local/external/ebspcod/parsed.rds')
c <- x$c
for (key in c('MG_parms','MG_parms_tv','SR_parms','SR_parms_tv',
              'size_selex_parms','size_selex_parms_tv','init_F')) {
  c[[key]]$PHASE <- -abs(c[[key]]$PHASE)
  if ('dev_PH' %in% names(c[[key]])) c[[key]]$dev_PH <- -1
}
c$recdev_phase <- c$recdev_early_phase <- c$Fcast_recr_phase <- -1
c$Q_parms$PHASE <- 1
run <- '.local/external/ebspcod/conditional-ss3'
dir.create(run,showWarnings=FALSE)
files <- c('BSPcod26_14.dat','starter.ss','forecast.ss','ss3')
stopifnot(all(file.copy(file.path('.local/external/ebspcod/original',files),run,overwrite=TRUE)))
r4ss::SS_writectl(c,file.path(run,'MODEL_26.1.ctl'),overwrite=TRUE)
s <- readLines(file.path(run,'starter.ss'))
i <- grep('soft_bounds:',s,fixed=TRUE)
s[i] <- sub('^1','0',s[i])
writeLines(s,file.path(run,'starter.ss'))
