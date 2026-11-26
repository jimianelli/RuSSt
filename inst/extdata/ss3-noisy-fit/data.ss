#V3.30
#C RuSSt fixed F fixture; derived from pinned SS3 Simple; CC0
#
2000 #_styr
2010 #_endyr
1 #_nseas
12 #_months_per_seas
2 #_Nsubseasons
7 #_spawn_month
1 #_Nsexes
40 #_Nages
1 #_N_areas
2 #_Nfleets
#_fleetinfo
#_type	surveytiming	area	units	need_catch_mult	fleetname
1	-1	1	1	0	FISHERY	#_1
3	 1	1	1	0	SURVEY1	#_2
#_Catch data
#_year	season	fleet	catch	catch_se
2000 1 1 544.01789835190812 0.2
2001 1 1 1548.57479804528134 0.2
2002 1 1 2517.83608811319755 0.2
2003 1 1 826.29073990516247 0.2
2004 1 1 2153.77274245024137 0.2
2005 1 1 343.01422168717443 0.2
2006 1 1 1205.71577362851031 0.2
2007 1 1 1038.76207735351591 0.2
2008 1 1 745.82413439047082 0.2
2009 1 1 726.25548833709627 0.2
2010 1 1 172.13109250810052 0.2
-9999	0	0	   0	  0	#_terminator
#_CPUE_and_surveyabundance_observations
#_Units:  0=numbers; 1=biomass; 2=F; >=30 for special types
#_Errtype:  -1=normal; 0=lognormal; >0=T
#_SD_Report: 0=no sdreport; 1=enable sdreport
#_Fleet	Units	Errtype	SD_Report
1	1	0	0	#_FISHERY
2	1	0	0	#_SURVEY1
#
#_CPUE_data
#_year	seas	index	obs	se_log
2000 7 2 4919.12300947330641 0.2
2001 7 2 3336.81336335062861 0.2
2002 7 2 4739.78118014603842 0.2
2003 7 2 2182.81940389273404 0.2
2004 7 2 1666.52832517827164 0.2
2005 7 2 2580.83526568196476 0.2
2006 7 2 1330.36071493981331 0.2
2007 7 2 1607.47357079042354 0.2
2008 7 2 1529.83506945356157 0.2
2009 7 2 757.20779776647043 0.2
2010 7 2 791.80849886089220 0.2
-9999	0	0	   0	  0	#_terminator
0 #_N_discard_fleets
#_discard_units (1=same_as_catchunits(bio/num); 2=fraction; 3=numbers)
#_discard_errtype:  >0 for DF of T-dist(read CV below); 0 for normal with CV; -1 for normal with se; -2 for lognormal
#
#_discard_fleet_info
#
#_discard_data
#
#_meanbodywt
0 #_use_meanbodywt
 #_DF_for_meanbodywt_T-distribution_like
#
#_population_length_bins
2 # length bin method: 1=use databins; 2=generate from binwidth,min,max below; 3=read vector
2 # binwidth for population size comp
10 # minimum size in the population (lower edge of first bin and size at age 0.00)
94 # maximum size in the population (lower edge of last bin)
0 #_use_lencomp
0 #_N_agebins
#
#_MeanSize_at_Age_obs
0 #_use_MeanSize_at_Age_obs
0 #_N_environ_variables
0 #_N_sizefreq_methods
0 #_do_tags
0 #_morphcomp_data
0 #_use_selectivity_priors
#
999
