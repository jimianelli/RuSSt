#V3.30
#C RuSSt fixed F fixture; derived from pinned SS3 Simple; CC0
#
1 # 0 means do not read wtatage.ss; 1 means read and usewtatage.ss and also read and use growth parameters
1 #_N_Growth_Patterns
1 #_N_platoons_Within_GrowthPattern
4 # recr_dist_method for parameters
1 # not yet implemented; Future usage:Spawner-Recruitment; 1=global; 2=by area
1 # number of recruitment settlement assignments
0 # unused option
# for each settlement assignment:
#_GPattern	month	area	age
1	1	1	0	#_recr_dist_pattern1
#
#_Cond 0 # N_movement_definitions goes here if N_areas > 1
#_Cond 1.0 # first age that moves (real age at begin of season, not integer) also cond on do_migration>0
#_Cond 1 1 1 2 4 10 # example move definition for seas=1, morph=1, source=1 dest=2, age1=4, age2=10
#
1 #_Nblock_Patterns
1 #_blocks_per_pattern
#_begin and end years of blocks
2000 2000
#
# controls for all timevary parameters
1 #_env/block/dev_adjust_method for all time-vary parms (1=warn relative to base parm bounds; 3=no bound check)
#
# AUTOGEN
0 0 0 0 0 # autogen: 1st element for biology, 2nd for SR, 3rd for Q, 4th reserved, 5th for selex
# where: 0 = autogen all time-varying parms; 1 = read each time-varying parm line; 2 = read then autogen if parm min==-12345
#
# setup for M, growth, maturity, fecundity, recruitment distibution, movement
#
0 #_natM_type:_0=1Parm; 1=N_breakpoints;_2=Lorenzen;_3=agespecific;_4=agespec_withseasinterpolate
#_no additional input for selected M option; read 1P per morph
1 # GrowthModel: 1=vonBert with L1&L2; 2=Richards with L1&L2; 3=age_specific_K_incr; 4=age_specific_K_decr;5=age_specific_K_each; 6=NA; 7=NA; 8=growth cessation
0 #_Age(post-settlement)_for_L1;linear growth below this
25 #_Growth_Age_for_L2 (999 to use as Linf)
-999 #_exponential decay for growth above maxage (value should approx initial Z; -999 replicates 3.24; -998 to not allow growth above maxage)
0 #_placeholder for future growth feature
#
0 #_SD_add_to_LAA (set to 0.1 for SS2 V1.x compatibility)
0 #_CV_Growth_Pattern:  0 CV=f(LAA); 1 CV=F(A); 2 SD=F(LAA); 3 SD=F(A); 4 logSD=F(A)
5 #_maturity_option:  1=length logistic; 2=age logistic; 3=read age-maturity matrix by growth_pattern; 4=read age-fecundity; 5=read fecundity from wtatage.ss; 6=read length-maturity
3 #_First_Mature_Age
1 #_fecundity option:(1)eggs=Wt*(a+b*Wt);(2)eggs=a*L^b;(3)eggs=a*Wt^b; (4)eggs=a+b*L; (5)eggs=a+b*W
0 #_hermaphroditism option:  0=none; 1=female-to-male age-specific fxn; -1=male-to-female age-specific fxn
1 #_parameter_offset_approach (1=none, 2= M, G, CV_G as offset from female-GP1, 3=like SS2 V1.x)
#
#_growth_parms
#_LO	HI	INIT	PRIOR	PR_SD	PR_type	PHASE	env_var&link	dev_link	dev_minyr	dev_maxyr	dev_PH	Block	Block_Fxn
 0.05	    0.15	     0.1	     0.1	0.8	0	-99	0	0	0	0	0	0	0	#_NatM_p_1_Fem_GP_1
   10	      45	 21.6591	      36	 10	0	-99	0	0	0	0	0	0	0	#_L_at_Amin_Fem_GP_1
   40	      90	  71.654	      70	 10	0	-99	0	0	0	0	0	0	0	#_L_at_Amax_Fem_GP_1
 0.05	    0.25	 0.14724	    0.15	0.8	0	-99	0	0	0	0	0	0	0	#_VonBert_K_Fem_GP_1
 0.05	    0.25	     0.1	     0.1	0.8	0	-99	0	0	0	0	0	0	0	#_CV_young_Fem_GP_1
 0.05	    0.25	     0.1	     0.1	0.8	0	-99	0	0	0	0	0	0	0	#_CV_old_Fem_GP_1
   -3	       3	2.44e-06	2.44e-06	0.8	0	-99	0	0	0	0	0	0	0	#_Wtlen_1_Fem_GP_1
   -3	       4	 3.34694	 3.34694	0.8	0	-99	0	0	0	0	0	0	0	#_Wtlen_2_Fem_GP_1
   50	      60	      55	      55	0.8	0	-99	0	0	0	0	0	0	0	#_Mat50%_Fem_GP_1
   -3	       3	   -0.25	   -0.25	0.8	0	-99	0	0	0	0	0	0	0	#_Mat_slope_Fem_GP_1
   -3	       3	       1	       1	0.8	0	-99	0	0	0	0	0	0	0	#_Eggs/kg_inter_Fem_GP_1
   -3	       3	       0	       0	0.8	0	-99	0	0	0	0	0	0	0	#_Eggs/kg_slope_wt_Fem_GP_1
  0.1	      10	       1	       1	  1	0	-99	0	0	0	0	0	0	0	#_CohortGrowDev
1e-06	0.999999	     0.5	     0.5	0.5	0	-99	0	0	0	0	0	0	0	#_FracFemale_GP_1
#_no timevary MG parameters
#
#_seasonal_effects_on_biology_parms
0 0 0 0 0 0 0 0 0 0 #_femwtlen1,femwtlen2,mat1,mat2,fec1,fec2,Malewtlen1,malewtlen2,L1,K
#_ LO HI INIT PRIOR PR_SD PR_type PHASE
#_Cond -2 2 0 0 -1 99 -2 #_placeholder when no seasonal MG parameters
#
3 #_Spawner-Recruitment; 2=Ricker; 3=std_B-H; 4=SCAA;5=Hockey; 6=B-H_flattop; 7=survival_3Parm;8=Shepard_3Parm
1 # 0/1 to use steepness in initial equ recruitment calculation
0 # future feature: 0/1 to make realized sigmaR a function of SR curvature
#_LO	HI	INIT	PRIOR	PR_SD	PR_type	PHASE	env-var	use_dev	dev_mnyr	dev_mxyr	dev_PH	Block	Blk_Fxn # parm_name
  3	31	       7	10.3	  10	0	-99	0	0	0	0	0	0	0	#_SR_LN(R0)
0.2 1 0.65 0.7 0.05 0 -99 0 0 0 0 0 0 0 #_SR_BH_steep
  0	 2	     0.6	 0.8	 0.8	0	-99	0	0	0	0	0	0	0	#_SR_sigmaR
 -5	 5	       0	   0	   1	0	-99	0	0	0	0	0	0	0	#_SR_regime
  0	 0	       0	   0	   0	0	-99	0	0	0	0	0	0	0	#_SR_autocorr
#_no timevary SR parameters
1 #do_recdev: supplied zero-sum devvector
2000 # first main dev
2099 # last main dev
-1 # fixed recdev phase
1 # read 13 advanced options
0 # no early devs
-4 # early phase
-4 # forecast phase
1 # forecast lambda
2000 # last no bias
2010 # first full bias
2089 # last full bias
2099 # first recent no bias
.8 # max bias
0 # no cycle
-5 # lower dev
5 # upper dev
100 # supplied deviations
2000 -0.40000000000000002
2001 0.20000000000000001
2002 0.59999999999999998
2003 -0.10000000000000001
2004 -0.29999999999999999
2005 -0.40000000000000002
2006 0.20000000000000001
2007 0.59999999999999998
2008 -0.10000000000000001
2009 -0.29999999999999999
2010 -0.40000000000000002
2011 0.20000000000000001
2012 0.59999999999999998
2013 -0.10000000000000001
2014 -0.29999999999999999
2015 -0.40000000000000002
2016 0.20000000000000001
2017 0.59999999999999998
2018 -0.10000000000000001
2019 -0.29999999999999999
2020 -0.40000000000000002
2021 0.20000000000000001
2022 0.59999999999999998
2023 -0.10000000000000001
2024 -0.29999999999999999
2025 -0.40000000000000002
2026 0.20000000000000001
2027 0.59999999999999998
2028 -0.10000000000000001
2029 -0.29999999999999999
2030 -0.40000000000000002
2031 0.20000000000000001
2032 0.59999999999999998
2033 -0.10000000000000001
2034 -0.29999999999999999
2035 -0.40000000000000002
2036 0.20000000000000001
2037 0.59999999999999998
2038 -0.10000000000000001
2039 -0.29999999999999999
2040 -0.40000000000000002
2041 0.20000000000000001
2042 0.59999999999999998
2043 -0.10000000000000001
2044 -0.29999999999999999
2045 -0.40000000000000002
2046 0.20000000000000001
2047 0.59999999999999998
2048 -0.10000000000000001
2049 -0.29999999999999999
2050 -0.40000000000000002
2051 0.20000000000000001
2052 0.59999999999999998
2053 -0.10000000000000001
2054 -0.29999999999999999
2055 -0.40000000000000002
2056 0.20000000000000001
2057 0.59999999999999998
2058 -0.10000000000000001
2059 -0.29999999999999999
2060 -0.40000000000000002
2061 0.20000000000000001
2062 0.59999999999999998
2063 -0.10000000000000001
2064 -0.29999999999999999
2065 -0.40000000000000002
2066 0.20000000000000001
2067 0.59999999999999998
2068 -0.10000000000000001
2069 -0.29999999999999999
2070 -0.40000000000000002
2071 0.20000000000000001
2072 0.59999999999999998
2073 -0.10000000000000001
2074 -0.29999999999999999
2075 -0.40000000000000002
2076 0.20000000000000001
2077 0.59999999999999998
2078 -0.10000000000000001
2079 -0.29999999999999999
2080 -0.40000000000000002
2081 0.20000000000000001
2082 0.59999999999999998
2083 -0.10000000000000001
2084 -0.29999999999999999
2085 -0.40000000000000002
2086 0.20000000000000001
2087 0.59999999999999998
2088 -0.10000000000000001
2089 -0.29999999999999999
2090 -0.40000000000000002
2091 0.20000000000000001
2092 0.59999999999999998
2093 -0.10000000000000001
2094 -0.29999999999999999
2095 -0.40000000000000002
2096 0.20000000000000001
2097 0.59999999999999998
2098 -0.10000000000000001
2099 -0.29999999999999999
#
#Fishing Mortality info
0.3 # F ballpark
-2000 # F ballpark year (neg value to disable)
2 # F_Method:  1=Pope; 2=instan. F; 3=hybrid (hybrid is recommended)
2.95 # max F or harvest rate, depends on F_Method
#_overall start F value; overall phase; N detailed inputs to read
0.3 -1 100 #_F_setup
1 2000 1 0.025 0.2 -1
1 2001 1 0.075 0.2 -1
1 2002 1 0.15 0.2 -1
1 2003 1 0.06 0.2 -1
1 2004 1 0.225 0.2 -1
1 2005 1 0.04 0.2 -1
1 2006 1 0.125 0.2 -1
1 2007 1 0.175 0.2 -1
1 2008 1 0.09 0.2 -1
1 2009 1 0.2 0.2 -1
1 2010 1 0.025 0.2 -1
1 2011 1 0.075 0.2 -1
1 2012 1 0.15 0.2 -1
1 2013 1 0.06 0.2 -1
1 2014 1 0.225 0.2 -1
1 2015 1 0.04 0.2 -1
1 2016 1 0.125 0.2 -1
1 2017 1 0.175 0.2 -1
1 2018 1 0.09 0.2 -1
1 2019 1 0.2 0.2 -1
1 2020 1 0.025 0.2 -1
1 2021 1 0.075 0.2 -1
1 2022 1 0.15 0.2 -1
1 2023 1 0.06 0.2 -1
1 2024 1 0.225 0.2 -1
1 2025 1 0.04 0.2 -1
1 2026 1 0.125 0.2 -1
1 2027 1 0.175 0.2 -1
1 2028 1 0.09 0.2 -1
1 2029 1 0.2 0.2 -1
1 2030 1 0.025 0.2 -1
1 2031 1 0.075 0.2 -1
1 2032 1 0.15 0.2 -1
1 2033 1 0.06 0.2 -1
1 2034 1 0.225 0.2 -1
1 2035 1 0.04 0.2 -1
1 2036 1 0.125 0.2 -1
1 2037 1 0.175 0.2 -1
1 2038 1 0.09 0.2 -1
1 2039 1 0.2 0.2 -1
1 2040 1 0.025 0.2 -1
1 2041 1 0.075 0.2 -1
1 2042 1 0.15 0.2 -1
1 2043 1 0.06 0.2 -1
1 2044 1 0.225 0.2 -1
1 2045 1 0.04 0.2 -1
1 2046 1 0.125 0.2 -1
1 2047 1 0.175 0.2 -1
1 2048 1 0.09 0.2 -1
1 2049 1 0.2 0.2 -1
1 2050 1 0.025 0.2 -1
1 2051 1 0.075 0.2 -1
1 2052 1 0.15 0.2 -1
1 2053 1 0.06 0.2 -1
1 2054 1 0.225 0.2 -1
1 2055 1 0.04 0.2 -1
1 2056 1 0.125 0.2 -1
1 2057 1 0.175 0.2 -1
1 2058 1 0.09 0.2 -1
1 2059 1 0.2 0.2 -1
1 2060 1 0.025 0.2 -1
1 2061 1 0.075 0.2 -1
1 2062 1 0.15 0.2 -1
1 2063 1 0.06 0.2 -1
1 2064 1 0.225 0.2 -1
1 2065 1 0.04 0.2 -1
1 2066 1 0.125 0.2 -1
1 2067 1 0.175 0.2 -1
1 2068 1 0.09 0.2 -1
1 2069 1 0.2 0.2 -1
1 2070 1 0.025 0.2 -1
1 2071 1 0.075 0.2 -1
1 2072 1 0.15 0.2 -1
1 2073 1 0.06 0.2 -1
1 2074 1 0.225 0.2 -1
1 2075 1 0.04 0.2 -1
1 2076 1 0.125 0.2 -1
1 2077 1 0.175 0.2 -1
1 2078 1 0.09 0.2 -1
1 2079 1 0.2 0.2 -1
1 2080 1 0.025 0.2 -1
1 2081 1 0.075 0.2 -1
1 2082 1 0.15 0.2 -1
1 2083 1 0.06 0.2 -1
1 2084 1 0.225 0.2 -1
1 2085 1 0.04 0.2 -1
1 2086 1 0.125 0.2 -1
1 2087 1 0.175 0.2 -1
1 2088 1 0.09 0.2 -1
1 2089 1 0.2 0.2 -1
1 2090 1 0.025 0.2 -1
1 2091 1 0.075 0.2 -1
1 2092 1 0.15 0.2 -1
1 2093 1 0.06 0.2 -1
1 2094 1 0.225 0.2 -1
1 2095 1 0.04 0.2 -1
1 2096 1 0.125 0.2 -1
1 2097 1 0.175 0.2 -1
1 2098 1 0.09 0.2 -1
1 2099 1 0.2 0.2 -1
#
#_initial_F_parms; count = 0
#
#_Q_setup for fleets with cpue or survey data
#_fleet	link	link_info	extra_se	biasadj	float  #  fleetname
    2	1	0	0	0	0	#_SURVEY1
-9999	0	0	0	0	0	#_terminator
#_Q_parms(if_any);Qunits_are_ln(q)
#_LO	HI	INIT	PRIOR	PR_SD	PR_type	PHASE	env-var	use_dev	dev_mnyr	dev_mxyr	dev_PH	Block	Blk_Fxn  #  parm_name
-7	5	-1	0	1	0	-99	0	0	0	0	0	0	0	#_LnQ_base_SURVEY1(2)
#_no timevary Q parameters
#
#_size_selex_patterns
#_Pattern	Discard	Male	Special
0	0	0	0	#_1 FISHERY
0	0	0	0	#_2 SURVEY1
#
#_age_selex_patterns
#_Pattern	Discard	Male	Special
11	0	0	0	#_1 FISHERY
11	0	0	0	#_2 SURVEY1
#
#_SizeSelex
#_No size_selex_parm
#_AgeSelex
0	40	 2	5	99	0	-99	0	0	0	0	0	0	0	#_AgeSel_P_1_FISHERY(1)
0	40	40	6	99	0	-99	0	0	0	0	0	0	0	#_AgeSel_P_2_FISHERY(1)
0	40	 2	5	99	0	-99	0	0	0	0	0	0	0	#_AgeSel_P_1_SURVEY1(2)
0	40	40	6	99	0	-99	0	0	0	0	0	0	0	#_AgeSel_P_2_SURVEY1(2)
#_no timevary selex parameters
#
0 #  use 2D_AR1 selectivity(0/1):  experimental feature
#_no 2D_AR1 selex offset used
# Tag loss and Tag reporting parameters go next
0 # TG_custom:  0=no read; 1=read if tags exist
#_Cond -6 6 1 1 2 0.01 -4 0 0 0 0 0 0 0  #_placeholder if no parameters
#
# Input variance adjustments factors:
#_Factor Fleet Value
-9999 1 0 # terminator
#
4 #_maxlambdaphase
1 #_sd_offset; must be 1 if any growthCV, sigmaR, or survey extraSD is an estimated parameter
# read 0 changes to default Lambdas (default value is 1.0)
-9999 0 0 0 0 # terminator
#
0 # 0/1 read specs for more stddev reporting
#
999
