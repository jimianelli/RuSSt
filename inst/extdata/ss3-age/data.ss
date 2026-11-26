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
2 #_N_agebins
2 3 # age bins; lower and upper tails accumulate
1 #_N_ageerror_definitions
0.5 1.5 2.5 3.5 4.5 5.5 6.5 7.5 8.5 9.5 10.5 11.5 12.5 13.5 14.5 15.5 16.5 17.5 18.5 19.5 20.5 21.5 22.5 23.5 24.5 25.5 26.5 27.5 28.5 29.5 30.5 31.5 32.5 33.5 34.5 35.5 36.5 37.5 38.5 39.5 40.5
0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001
# mintail addtocomp combsex compress error parm minN
0 0 1 0 0 0 1
0 0 1 0 0 0 1
1 # Lbin_method
2000 7 1 1 0 1 1 -1 100 0.6 0.4
-9999 0 0 0 0 0 0 0 0 0 0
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
