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
2000 1 1 1000 0.2
2001 1 1 1000 0.2
2002 1 1 1000 0.2
2003 1 1 1000 0.2
2004 1 1 1000 0.2
2005 1 1 1000 0.2
2006 1 1 1000 0.2
2007 1 1 1000 0.2
2008 1 1 1000 0.2
2009 1 1 1000 0.2
2010 1 1 1000 0.2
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
2000 7 2 1000 0.2
2001 7 2 1000 0.2
2002 7 2 1000 0.2
2003 7 2 1000 0.2
2004 7 2 1000 0.2
2005 7 2 1000 0.2
2006 7 2 1000 0.2
2007 7 2 1000 0.2
2008 7 2 1000 0.2
2009 7 2 1000 0.2
2010 7 2 1000 0.2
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
4 #_N_agebins
1 3 6 10
1 #_N_ageerror_definitions
0.75 1.75 2.75 3.75 4.75 5.75 6.75 7.75 8.75 9.75 10.75 11.75 12.75 13.75 14.75 15.75 16.75 17.75 18.75 19.75 20.75 21.75 22.75 23.75 24.75 25.75 26.75 27.75 28.75 29.75 30.75 31.75 32.75 33.75 34.75 35.75 36.75 37.75 38.75 39.75 40.75
1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2 1.2
# mintail addtocomp combsex compress error parm minN
0 0.02 1 0 0 0 75
0 0 1 0 0 0 1
1 # Lbin_method
2000 7 1 1 0 1 1 -1 100 .1 .2 .4 .3
-9999 0 0 0 0 0 0 0 0 0 0 0 0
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
