********************************************************************************
* RDROBUST STATA PACKAGE -- rdbwselect
* Authors: Sebastian Calonico, Matias D. Cattaneo, Max H. Farrell, Rocio Titiunik
********************************************************************************
*! version 11.1.3 21dec2026

capture program drop rdbwselect
program define rdbwselect, eclass
	version 16.0
	syntax anything [if] [in] [, c(real 0) fuzzy(string) deriv(real 0) p(string) q(real 0) covs(string) covs_drop(string) kernel(string) weights(string) bwselect(string) vce(string) scaleregul(real 1) all nochecks masspoints(string) bwcheck(real 0) bwrestrict(string) stdvars(string) PRECision(string)]

	marksample touse
	capture mata: mata describe rdrobust_bw()
	if _rc quietly mata: mata mlib index

	* Snapshot Mata externals so we can drop only the variables WE create,
	* leaving the user's Mata workspace and rdrobust Mata functions untouched.
	mata: _mtx = direxternal("*"); st_local("_mata_before", rows(_mtx) ? invtokens(_mtx') : "")
	mata: mata drop _mtx

	tokenize "`anything'"
	local y `1'
	local x `2'

	******************** Set PRECision *********************
	if ("`precision'"=="") local precision = "double"
	else {
		local precision = lower("`precision'")
		if ("`precision'"!="double" & "`precision'"!="single") {
			di as err `"precision(): incorrectly specified: options(single, double)"'
			exit 198
		}
	}
	local storage_type = "double"
	if ("`precision'"=="single") local storage_type = "float"

	local kernel   = lower("`kernel'")
	local bwselect = lower("`bwselect'")

	* Normalize the remaining string options here, before anything branches on
	* them (same treatment as rdrobust.ado). Empty values stay empty so the
	* DEFAULTS block below still fires.
	local masspoints = lower("`masspoints'")
	local stdvars    = lower("`stdvars'")
	local bwrestrict = lower("`bwrestrict'")
	local covs_drop  = lower("`covs_drop'")
	
	******************** Set VCE ***************************
	local nnmatch = 3
	local cr_method = ""
	tokenize `vce'
	* Normalize the vce TYPE (first token) only -- later tokens are a cluster
	* variable name and an nnmatch count, and variable names are case sensitive.
	local _w : word count `vce'
	if `_w' >= 1 local 1 = lower(`"`1'"')
	local w : word count `vce'
	if `w' == 1 {
		local vce_select `"`1'"'
	}
	if `w' == 2 {
		local vce_select `"`1'"'
		if ("`vce_select'"=="nn") local nnmatch `"`2'"'
		if inlist("`vce_select'","cluster","nncluster","cr1","cr2","cr3","hc0","hc1","hc2","hc3") local clustvar `"`2'"'
	}
	if `w' == 3 {
		local vce_select `"`1'"'
		local clustvar   `"`2'"'
		local nnmatch    `"`3'"'
		if !inlist("`vce_select'","cluster","nncluster","cr1","cr2","cr3") {
			di as error "{err}{cmd:vce()} incorrectly specified"
			exit 125
		}
	}
	if `w' > 3 {
		di as error "{err}{cmd:vce()} incorrectly specified"
		exit 125
	}
	* nnmatch must be a number before it reaches an expression or Mata: with
	* vce(nn cl) the token "cl" used to die inside Mata with "cl not found".
	capture confirm number `nnmatch'
	if _rc {
		di as error "{err}{cmd:vce()} incorrectly specified: nnmatch should be a positive integer"
		exit 125
	}

	* Disallow vce(nncluster ...): warn and shift to cr1
	if ("`vce_select'"=="nncluster") {
		di as text "Warning: vce(nncluster) is not supported. Switching to vce(cr1) (the default when clusters)."
		local vce_select = "cr1"
	}

	* With a cluster variable, map hc0/hc1/hc2/hc3 to cr1/cr1/cr2/cr3.
	* Per cluster_validation design: hc0+cluster is a silent remap to cr1
	* (the default); hc1/2/3 produce a warning so the user knows their
	* requested HC variant is being upgraded to its cluster analogue.
	if ("`clustvar'"!="") {
		if ("`vce_select'"=="hc0") local vce_select = "cr1"
		if ("`vce_select'"=="hc1") {
			di as text "Warning: vce(hc1 `clustvar') is not a cluster option. Switching to vce(cr1 `clustvar')."
			local vce_select = "cr1"
		}
		if ("`vce_select'"=="hc2") {
			di as text "Warning: vce(hc2 `clustvar') is not a cluster option. Switching to vce(cr2 `clustvar')."
			local vce_select = "cr2"
		}
		if ("`vce_select'"=="hc3") {
			di as text "Warning: vce(hc3 `clustvar') is not a cluster option. Switching to vce(cr3 `clustvar')."
			local vce_select = "cr3"
		}
		if ("`vce_select'"=="cluster") local vce_select = "cr1"
	}

	* Preserve the raw vce option for e(vce_select) before internal remapping
	local vce_raw = "`vce_select'"
	if ("`vce_raw'"=="") local vce_raw = "nn"

	* Display label
	local vce_type = "NN"
	if ("`vce_select'"=="hc0")        local vce_type = "HC0"
	if ("`vce_select'"=="hc1")        local vce_type = "HC1"
	if ("`vce_select'"=="hc2")        local vce_type = "HC2"
	if ("`vce_select'"=="hc3")        local vce_type = "HC3"
	if ("`vce_select'"=="cr1")        local vce_type = "CR1"
	if ("`vce_select'"=="cr2")        local vce_type = "CR2"
	if ("`vce_select'"=="cr3")        local vce_type = "CR3"

	* Cluster / CR mapping
	if inlist("`vce_select'","cr1","cr2","cr3") {
		if ("`clustvar'"=="") {
			di as error "{err}{cmd:vce(`vce_select' clustervar)} requires a cluster variable"
			exit 125
		}
		local cluster = "cluster"
	}
	if ("`vce_select'"=="cr1") local cr_method = "cr1"
	if ("`vce_select'"=="cr2") local cr_method = "crv2"
	if ("`vce_select'"=="cr3") local cr_method = "crv3"
	if inlist("`vce_select'","cr1","cr2","cr3") local vce_select = "hc0"
	if ("`vce_select'"=="")          local vce_select = "nn"
	
	******************** Set Fuzzy***************************
	tokenize `fuzzy'	
	local w : word count `fuzzy'
	if `w' == 1 {
		local fuzzyvar `"`1'"'
	}
	if `w' == 2 {
		local fuzzyvar `"`1'"'
		local sharpbw  `"`2'"'
		if `"`2'"' != "sharpbw" {
			di as error  "{err}fuzzy() only accepts sharpbw as a second input" 
			exit 125
		}
	}
	if `w' >= 3 {
		di as error "{err}{cmd:fuzzy()} only accepts two inputs"  
		exit 125
	}
	************************************************************

	**** DROP MISSINGS ******************************************
	if ("`covs'"!="") {
		qui ds `covs', alpha
		local covs_list = r(varlist)
		local ncovs: word count `covs_list'
	}
	* Mark the full analytic sample before copying it to the work frame.
	markout `touse' `y' `x' `covs_list' `fuzzyvar' `clustvar' `weights', strok
	if ("`weights'"!="") qui replace `touse' = 0 if `weights' <= 0

	local _orig_frame `c(frame)'
	tempname _work_frame
	capture frame drop `_work_frame'
	frame put * if `touse', into(`_work_frame')

	nobreak {
	cwf `_work_frame'
	capture noisily {

	**** Convert string clustvar to numeric ************************
	* vce(cluster var) traditionally accepts string/categorical clusters in
	* Stata. rdbwselect's Mata path uses st_data(), which is numeric-only,
	* so map a string clustvar to an integer factor via egen group() in a
	* tempvar used only by the Mata call. The original `clustvar' is kept
	* unchanged so display and ereturn report the user's variable name.
	local clustvar_num "`clustvar'"
	if ("`cluster'"!="") {
		cap confirm numeric variable `clustvar'
		if (_rc) {
			tempvar _clustvar_num
			qui egen `storage_type' `_clustvar_num' = group(`clustvar')
			local clustvar_num "`_clustvar_num'"
		}
	}


	
	**** CHECK colinearity ******************************************
	local covs_drop_coll = 0	
	if ("`covs_drop'"=="") local covs_drop = "pinv"	
	if ("`covs'"!="") {	
		
	if ("`covs_drop'"=="invsym")  local covs_drop_coll = 1
	if ("`covs_drop'"=="pinv")    local covs_drop_coll = 2
	
	if ("`covs_drop'"!="off") {	
		
		qui _rmcoll `covs_list'
		local nocoll_controls_cat `r(varlist)'
		local nocoll_controls ""
		foreach myString of local nocoll_controls_cat {
			if ~strpos("`myString'", "o."){
				if ~strpos("`myString'", "MYRUNVAR"){
					local nocoll_controls "`nocoll_controls' `myString'"
				}
				}
			}			
		local covs_new `nocoll_controls'
		qui ds `covs_new', alpha
		local covs_list_new = r(varlist)
		local ncovs_new: word count `covs_list_new'
		
		if (`ncovs_new'<`ncovs') {
				local ncovs = "`ncovs_new'"
				local covs_list = "`covs_list_new'"
				di as error  "{err}Multicollinearity issue detected in {cmd:covs}. Redundant covariates were removed." 				
			}	
		}	
	}
	
	
		
	**** DEFAULTS ***************************************
	if ("`masspoints'"=="") local masspoints = "adjust"
	if ("`stdvars'"=="")    local stdvars    = "on"
	if ("`bwrestrict'"=="") local bwrestrict = "on"

	* Validate the on/off-style options; an unrecognized value used to fall
	* through to the "not on" branch and be silently treated as off.
	if !inlist("`masspoints'","adjust","check","off") {
		di as error "{err}{cmd:masspoints()} incorrectly specified (received '`masspoints''); allowed: adjust, check, off."
		exit 198
	}
	if !inlist("`stdvars'","on","off") {
		di as error "{err}{cmd:stdvars()} incorrectly specified (received '`stdvars''); allowed: on, off."
		exit 198
	}
	if !inlist("`bwrestrict'","on","off") {
		di as error "{err}{cmd:bwrestrict()} incorrectly specified (received '`bwrestrict''); allowed: on, off."
		exit 198
	}
	if !inlist("`covs_drop'","off","invsym","pinv") {
		di as error "{err}{cmd:covs_drop()} incorrectly specified (received '`covs_drop''); allowed: off, invsym, pinv."
		exit 198
	}	
	*****************************************************************
	
			qui su `x', d
			local x_min = r(min)
			local x_max = r(max)
			local N = r(N)
			local x_iq = r(p75)-r(p25)
			local x_sd = r(sd)
			
			if (`deriv'>0 & "`p'"=="" & `q'==0)  local p = (`deriv'+1)
			if ("`p'"=="") local p = 1
			if ("`q'"=="0")                              local q = (`p'+1)
			
			**************************** BEGIN ERROR CHECKING ************************************************
			if ("`checks'"=="") {
			
			if (`c'<=`x_min' | `c'>=`x_max'){
			 di as error "{err}{cmd:c()} should be set within the range of `x'"  
			 exit 125
			}
			
			if (`N'<20){
			 di as error "{err}Not enough observations to perform bandwidth calculations"  
			 exit 2001
			}
			
			if (!inlist("`kernel'","uni","uniform","tri","triangular","epa","epanechnikov","")){
			 di as error "{err}{cmd:kernel()} incorrectly specified"
			 exit 7
			}

			if (inlist("`bwselect'","CCT","IK","CV","cct","ik","cv")){
				di as error "{err}{cmd:bwselect()} options IK, CCT and CV have been deprecated. Please see help for new options"
				exit 7
			}

			if (!inlist("`bwselect'","mserd","msetwo","msesum","msecomb1","msecomb2") & !inlist("`bwselect'","cerrd","certwo","cersum","cercomb1","cercomb2") & "`bwselect'"!=""){
				di as error  "{err}{cmd:bwselect()} incorrectly specified"
				exit 7
			}

			if (!inlist("`vce_select'","nn","","cluster","nncluster") & !inlist("`vce_select'","cr1","cr2","cr3") & !inlist("`vce_select'","hc0","hc1","hc2","hc3")){
			 di as error  "{err}{cmd:vce()} incorrectly specified"
			 exit 7
			}

			if (`p'<0 | `q'<=0 | `deriv'<0 | `nnmatch'<=0){
			 di as error  "{err}{cmd:p()}, {cmd:q()}, {cmd:deriv()}, {cmd:nnmatch()} should be positive"
			 exit 411
			}

			if (`p'>=`q' & `q'>0){
			 di as error  "{err}{cmd:q()} should be higher than {cmd:p()}"
			 exit 125
			}

			if (`deriv'>`p' & `deriv'>0){
			 di as error  "{err}{cmd:deriv()} can not be higher than {cmd:p()}"
			 exit 125
			}

			if (`p'>0) {
				local p_round = round(`p')/`p'
				local q_round = round(`q')/`q'
				local d_round = round(`deriv'+1)/(`deriv'+1)
				local m_round = round(`nnmatch')/`nnmatch'

				if (`p_round'!=1 | `q_round'!=1 |`d_round'!=1 |`m_round'!=1 ){
				 di as error  "{err}{cmd:p()}, {cmd:q()}, {cmd:deriv()} and {cmd:nnmatch()} should be integers"
				 exit 126
				}
			}
			if (`bwcheck' < 0 | (`bwcheck' != round(`bwcheck'))) {
			 di as error  "{err}{cmd:bwcheck()} must be a non-negative integer (0 = unset)"
			 exit 125
			}
			if ("`masspoints'" != "" & ///
			    !inlist("`masspoints'", "check", "adjust", "off")) {
			 di as error  "{err}{cmd:masspoints()} must be one of check, adjust, off"
			 exit 125
			}
		}
	}
	* End of validation-only capture block. Splitting validation from the
	* Mata-work block sidesteps a Stata quirk where `exit N` inside an `if{}`
	* inside `capture noisily { ... }` does NOT halt the noisily block when
	* later `mata { ... }` blocks exist at the same scope; control jumps past
	* the first mata block and lands in the second, leaking transient Mata
	* externals and surfacing a misleading rc=3499 instead of the real
	* validation error. See rdrobust.ado for the same pattern.
	local _rc = _rc
	if `_rc' {
		cwf `_orig_frame'
		frame drop `_work_frame'
		exit `_rc'
	}
	capture noisily {

	if ("`kernel'"=="epanechnikov" | "`kernel'"=="epa") {
		local kernel_type = "Epanechnikov"
		local C_c = 2.34
	}
	else if ("`kernel'"=="uniform" | "`kernel'"=="uni") {
		local kernel_type = "Uniform"
		local C_c = 1.843
	}
	else {
		local kernel_type = "Triangular"
		local C_c = 2.576
	}
	
	if ("`vce_select'"=="nn" | "`masspoints'"=="check" | "`masspoints'"=="adjust") {
		sort `x', stable
		if ("`vce_select'"=="nn") {
			tempvar dups dupsid
			* Use the TEMPVAR macros, not the literal names: `gen dups = _N`
			* created a permanent variable called `dups`, so a user variable of
			* that name broke every default vce(nn) run (and the rc=110 was
			* masked into a misleading rc=3499 by the capture-noisily+mata path).
			by `x': gen `storage_type' `dups' = _N
			by `x': gen `storage_type' `dupsid' = _n
		}
	}	
	
	
	
	
	
	
*************************************************************************************************************************************
	mata{
	c = `c'
	p = `p'
	q = `q'
	covs_drop_coll = `covs_drop_coll'
	nnmatch =  strtoreal("`nnmatch'")
		
	Y = st_data(.,("`y'"), 0);	X = st_data(.,("`x'"), 0)
	
	BWp = min((`x_sd',`x_iq'/1.349))
	x_sd = y_sd = 1
	if  ("`stdvars'"=="on")  {	
		y_sd = sqrt(variance(Y))
		x_sd = sqrt(variance(X))
		Y = Y/y_sd
		X = X/x_sd
		c = c/x_sd
		BWp = min((1, (`x_iq'/x_sd)/1.349))
	}

	ind_r = X:>=c
	ind_l = abs(1:-ind_r)
	
	X_l = select(X,ind_l);	X_r = select(X,ind_r)
	Y_l = select(Y,ind_l);	Y_r = select(Y,ind_r)
	
	N   = length(X);	N_l = length(X_l);	N_r = length(X_r)
	// Fail early, and say why, when one side cannot support the polynomial fits.
	M0_l = rows(uniqrows(X_l)); M0_r = rows(uniqrows(X_r))
	if (min((M0_l, M0_r)) < p+1) {
		display("{err}Not enough distinct running-variable values on the " + (M0_l < p+1 ? "left" : "right") + " side of the cutoff (" + strofreal(min((M0_l, M0_r))) + ") to fit a polynomial of order p = `p'.")
		exit(2001)
	}
	
	x_l_min = min(X_l);	x_l_max = max(X_l)
	x_r_min = min(X_r);	x_r_max = max(X_r)
	
	range_l = c - x_l_min
	range_r = x_r_max - c  
	
	dZ=Z_l=Z_r=T_l=T_r=Cind_l=Cind_r=g_l=g_r=dups_l=dups_r=dupsid_l=dupsid_r=0

	if ("`vce_select'"=="nn") {
		dups      = st_data(.,("`dups'"), 0); dupsid    = st_data(.,("`dupsid'"), 0)
		dups_l    = select(dups,ind_l);    dups_r    = select(dups,ind_r)
		dupsid_l  = select(dupsid,ind_l);  dupsid_r  = select(dupsid,ind_r)
	}
	
	if ("`covs'"!="") {
		Z   = st_data(.,tokens("`covs_list'"), 0)
		dZ  = cols(Z)
		Z_l = select(Z,ind_l);	Z_r = select(Z,ind_r)
	}
	
	if ("`fuzzy'"!="") {
		T   = st_data(.,("`fuzzyvar'"), 0)
		T_l = select(T,ind_l);	T_r = select(T,ind_r)
		// Reject fully degenerate first stage (no variation, no jump).
		// One-sided non-compliance falls through to the perf_comp branch.
		if (variance(T_l)==0 & variance(T_r)==0 & abs(mean(T_l) - mean(T_r)) < sqrt(epsilon(1))) {
			_error("Fuzzy RD: first-stage variable has no variation and no jump at the cutoff. The fuzzy estimator is not identified.")
		}
		if (variance(T_l)==0 | variance(T_r)==0){
			T_l = T_r =0
			st_local("perf_comp","perf_comp")
		}
		if ("`sharpbw'"!=""){
			T_l = T_r =0
			st_local("sharpbw","sharpbw")
		}
	}
	
	C_l=C_r=0
	if ("`cluster'"!="") {
		C  = st_data(.,("`clustvar_num'"), 0)
		C_l  = select(C,ind_l); C_r  = select(C,ind_r)
		indC_l = order(C_l,1);  indC_r = order(C_r,1) 
		g_l = rows(panelsetup(C_l[indC_l],1));	g_r = rows(panelsetup(C_r[indC_r],1))
		st_numscalar("g_l",  g_l);     st_numscalar("g_r",   g_r)
	}
	
	fw_l = fw_r = 0
	if ("`weights'"!="") {
		fw = st_data(.,("`weights'"), 0)
		fw_l = select(fw,ind_l);	fw_r = select(fw,ind_r)
	}
	
	mN = N
	bwcheck = `bwcheck'
	masspoints_found = 0
	// Always compute unique-value vectors so bwcheck has them available
	// even when masspoints=="off".
	X_uniq_l = sort(uniqrows(X_l),-1)
	X_uniq_r = uniqrows(X_r)
	M_l = length(X_uniq_l)
	M_r = length(X_uniq_r)
	M = M_l + M_r
	if ("`masspoints'"=="check" | "`masspoints'"=="adjust") {
		st_numscalar("M_l", M_l); st_numscalar("M_r", M_r)
		mass_l = 1-M_l/N_l
		mass_r = 1-M_r/N_r
		if (mass_l>=0.2 | mass_r>=0.2){
			masspoints_found = 1
			display("{err}Mass points detected in the running variable.")
			if ("`masspoints'"=="adjust" & "`bwcheck'"=="0") bwcheck = 10
			if ("`masspoints'"=="check") display("{err}Try using option {cmd:masspoints(adjust)}")
		}
	}
	

	***********************************************************************
	******** Computing bandwidth selector *********************************
	***********************************************************************					
	c_bw = `C_c'*BWp*mN^(-1/5)
	if ("`masspoints'"=="adjust") c_bw = `C_c'*BWp*M^(-1/5)
	
	if  ("`bwrestrict'"=="on")  {	
		bw_max = max((range_l,range_r))
		c_bw = min((c_bw, bw_max))
	}
	
	if (bwcheck > 0) {
		bwcheck_l = min((bwcheck, M_l))
		bwcheck_r = min((bwcheck, M_r))
		bw_min_l = abs(X_uniq_l:-c)[bwcheck_l]*(1+sqrt(epsilon(1)))
		bw_min_r = abs(X_uniq_r:-c)[bwcheck_r]*(1+sqrt(epsilon(1)))
		c_bw = max((c_bw, bw_min_l, bw_min_r))
	}	
		
	c_bw_l = c_bw_r = c_bw

	// T1: per-side V-fit caches reused across all pilot calls.
	vcache_l = asarray_create("string")
	vcache_r = asarray_create("string")
	// Set when any pilot fit is not identified (rdrobust_bw returns missing).
	bw_undef = 0

	// Combinations of the covariates for the pilot fits of order q+1, q and p.
	Qd_l = rdrobust_covs_pilot(Z_l, X_l, fw_l, c, c_bw_l, "`kernel'", q+1, covs_drop_coll)
	Qd_r = rdrobust_covs_pilot(Z_r, X_r, fw_r, c, c_bw_r, "`kernel'", q+1, covs_drop_coll)
	Qb_l = rdrobust_covs_pilot(Z_l, X_l, fw_l, c, c_bw_l, "`kernel'", q, covs_drop_coll)
	Qb_r = rdrobust_covs_pilot(Z_r, X_r, fw_r, c, c_bw_r, "`kernel'", q, covs_drop_coll)
	Qh_l = rdrobust_covs_pilot(Z_l, X_l, fw_l, c, c_bw_l, "`kernel'", p, covs_drop_coll)
	Qh_r = rdrobust_covs_pilot(Z_r, X_r, fw_r, c, c_bw_r, "`kernel'", p, covs_drop_coll)

	*** Step 1: d_bw
	C_d_l = rdrobust_bw(Y_l, X_l, T_l, Z_l*Qd_l, C_l, fw_l, c=c, o=q+1, nu=q+1, o_B=q+2, h_V=c_bw_l, h_B=range_l*(1+sqrt(epsilon(1))), 0, "`vce_select'", nnmatch, "`kernel'", dups_l, dupsid_l, covs_drop_coll, "`cr_method'", vcache_l)
	bw_undef = max((bw_undef, hasmissing(C_d_l[1..3])))
	C_d_r = rdrobust_bw(Y_r, X_r, T_r, Z_r*Qd_r, C_r, fw_r, c=c, o=q+1, nu=q+1, o_B=q+2, h_V=c_bw_r, h_B=range_r*(1+sqrt(epsilon(1))), 0, "`vce_select'", nnmatch, "`kernel'", dups_r, dupsid_r, covs_drop_coll, "`cr_method'", vcache_r)
	bw_undef = max((bw_undef, hasmissing(C_d_r[1..3])))
	
	if (C_d_l[1]==. | C_d_l[2]==. | C_d_l[3]==. |C_d_r[1]==. | C_d_r[2]==. | C_d_r[3]==.) printf("{err}Invertibility problem in the computation of preliminary bandwidth. Try checking for mass points with option {cmd:masspoints(check)}.\n")  
	if (C_d_l[1]==0 | C_d_l[2]==0 | C_d_r[1]==0 | C_d_r[2]==0)                            printf("{err}Not enough variability to compute the preliminary bandwidth. Consider using option {cmd:stdvars(on)} (now the default) to standardize the running variable; or check for mass points with {cmd:masspoints(check)}.\n")
			
	*** TWO
	if  ("`bwselect'"=="msetwo" |  "`bwselect'"=="certwo" | "`bwselect'"=="msecomb2" | "`bwselect'"=="cercomb2"  | "`all'"!="")  {		
		d_bw_l = (  (C_d_l[1]              /   C_d_l[2]^2))^C_d_l[4]
		d_bw_r = (  (C_d_r[1]              /   C_d_r[2]^2))^C_d_r[4]
		if  ("`bwrestrict'"=="on")  {		
			d_bw_l = min((d_bw_l, range_l))
			d_bw_r = min((d_bw_r, range_r))
		}
		if (bwcheck > 0) {
			d_bw_l = max((d_bw_l, bw_min_l))
			d_bw_r = max((d_bw_r, bw_min_r))
		}
		C_b_l  = rdrobust_bw(Y_l, X_l, T_l, Z_l*Qb_l, C_l, fw_l, c=c, o=q, nu=p+1, o_B=q+1, h_V=c_bw_l, h_B=d_bw_l, `scaleregul', "`vce_select'", nnmatch, "`kernel'", dups_l, dupsid_l, covs_drop_coll, "`cr_method'", vcache_l)
		bw_undef = max((bw_undef, hasmissing(C_b_l[1..3])))
		b_bw_l = (  (C_b_l[1]              /   (C_b_l[2]^2 + `scaleregul'*C_b_l[3])))^C_b_l[4]
		C_b_r  = rdrobust_bw(Y_r, X_r, T_r, Z_r*Qb_r, C_r, fw_r, c=c, o=q, nu=p+1, o_B=q+1, h_V=c_bw_r, h_B=d_bw_r, `scaleregul', "`vce_select'", nnmatch, "`kernel'", dups_r, dupsid_r, covs_drop_coll, "`cr_method'", vcache_r)
		bw_undef = max((bw_undef, hasmissing(C_b_r[1..3])))
		b_bw_r = (  (C_b_r[1]              /   (C_b_r[2]^2 + `scaleregul'*C_b_r[3])))^C_b_r[4]
		if  ("`bwrestrict'"=="on")  {	
			b_bw_l = min((b_bw_l, range_l))
			b_bw_r = min((b_bw_r, range_r))
		}

		C_h_l  = rdrobust_bw(Y_l, X_l, T_l, Z_l*Qh_l, C_l, fw_l, c=c, o=p, nu=`deriv', o_B=q, h_V=c_bw_l, h_B=b_bw_l, `scaleregul', "`vce_select'", nnmatch, "`kernel'", dups_l, dupsid_l, covs_drop_coll, "`cr_method'", vcache_l)
		bw_undef = max((bw_undef, hasmissing(C_h_l[1..3])))
		h_bw_l = (  (C_h_l[1]              /   (C_h_l[2]^2 + `scaleregul'*C_h_l[3])))^C_h_l[4]
		C_h_r  = rdrobust_bw(Y_r, X_r, T_r, Z_r*Qh_r, C_r, fw_r, c=c, o=p, nu=`deriv', o_B=q, h_V=c_bw_r, h_B=b_bw_r, `scaleregul', "`vce_select'", nnmatch, "`kernel'", dups_r, dupsid_r, covs_drop_coll, "`cr_method'", vcache_r)
		bw_undef = max((bw_undef, hasmissing(C_h_r[1..3])))
		h_bw_r = (  (C_h_r[1]              /   (C_h_r[2]^2 + `scaleregul'*C_h_r[3])))^C_h_r[4]
		
		if  ("`bwrestrict'"=="on")  {	
			h_bw_l = min((h_bw_l, range_l))
			h_bw_r = min((h_bw_r, range_r))
		}

	}
	
	*** SUM
	if  ("`bwselect'"=="msesum" | "`bwselect'"=="cersum" |  "`bwselect'"=="msecomb1" | "`bwselect'"=="msecomb2" |  "`bwselect'"=="cercomb1" | "`bwselect'"=="cercomb2"  |  "`all'"!="")  {
		d_bw_s = ( ((C_d_l[1] + C_d_r[1])  /  (C_d_r[2] + C_d_l[2])^2))^C_d_l[4]
		if  ("`bwrestrict'"=="on")  d_bw_s = min((d_bw_s, bw_max))
		if (bwcheck > 0) d_bw_s = max((d_bw_s, bw_min_l, bw_min_r))		
		C_b_l  = rdrobust_bw(Y_l, X_l, T_l, Z_l*Qb_l, C_l, fw_l, c=c, o=q, nu=p+1, o_B=q+1, h_V=c_bw_l, h_B=d_bw_s, `scaleregul', "`vce_select'", nnmatch, "`kernel'", dups_l, dupsid_l, covs_drop_coll, "`cr_method'", vcache_l)
		bw_undef = max((bw_undef, hasmissing(C_b_l[1..3])))
		C_b_r  = rdrobust_bw(Y_r, X_r, T_r, Z_r*Qb_r, C_r, fw_r, c=c, o=q, nu=p+1, o_B=q+1, h_V=c_bw_r, h_B=d_bw_s, `scaleregul', "`vce_select'", nnmatch, "`kernel'", dups_r, dupsid_r, covs_drop_coll, "`cr_method'", vcache_r)
		bw_undef = max((bw_undef, hasmissing(C_b_r[1..3])))
		b_bw_s = ( ((C_b_l[1] + C_b_r[1])  /  ((C_b_r[2] + C_b_l[2])^2 + `scaleregul'*(C_b_r[3]+C_b_l[3]))))^C_b_l[4]
		if  ("`bwrestrict'"=="on")  b_bw_s = min((b_bw_s, bw_max))
		C_h_l  = rdrobust_bw(Y_l, X_l, T_l, Z_l*Qh_l, C_l, fw_l, c=c, o=p, nu=`deriv', o_B=q, h_V=c_bw_l, h_B=b_bw_s, `scaleregul', "`vce_select'", nnmatch, "`kernel'", dups_l, dupsid_l, covs_drop_coll, "`cr_method'", vcache_l)
		bw_undef = max((bw_undef, hasmissing(C_h_l[1..3])))
		C_h_r  = rdrobust_bw(Y_r, X_r, T_r, Z_r*Qh_r, C_r, fw_r, c=c, o=p, nu=`deriv', o_B=q, h_V=c_bw_r, h_B=b_bw_s, `scaleregul', "`vce_select'", nnmatch, "`kernel'", dups_r, dupsid_r, covs_drop_coll, "`cr_method'", vcache_r)
		bw_undef = max((bw_undef, hasmissing(C_h_r[1..3])))
		h_bw_s = ( ((C_h_l[1] + C_h_r[1])  /  ((C_h_r[2] + C_h_l[2])^2 + `scaleregul'*(C_h_r[3] + C_h_l[3]))))^C_h_l[4]
		if  ("`bwrestrict'"=="on")  h_bw_s = min((h_bw_s, bw_max))
	}
	
	*** RD
	if  ("`bwselect'"=="mserd" | "`bwselect'"=="cerrd" | "`bwselect'"=="msecomb1" | "`bwselect'"=="msecomb2" | "`bwselect'"=="cercomb1" | "`bwselect'"=="cercomb2" | "`bwselect'"=="" | "`all'"!="" ) {
		d_bw_d = ( ((C_d_l[1] + C_d_r[1])  /  (C_d_r[2] - C_d_l[2])^2))^C_d_l[4]
		if  ("`bwrestrict'"=="on")  d_bw_d = min((d_bw_d, bw_max))
		if (bwcheck > 0) d_bw_d = max((d_bw_d, bw_min_l, bw_min_r))		
		C_b_l  = rdrobust_bw(Y_l, X_l, T_l, Z_l*Qb_l, C_l, fw_l, c=c, o=q, nu=p+1, o_B=q+1, h_V=c_bw_l, h_B=d_bw_d, `scaleregul', "`vce_select'", nnmatch, "`kernel'", dups_l, dupsid_l, covs_drop_coll, "`cr_method'", vcache_l)
		bw_undef = max((bw_undef, hasmissing(C_b_l[1..3])))
		C_b_r  = rdrobust_bw(Y_r, X_r, T_r, Z_r*Qb_r, C_r, fw_r, c=c, o=q, nu=p+1, o_B=q+1, h_V=c_bw_r, h_B=d_bw_d, `scaleregul', "`vce_select'", nnmatch, "`kernel'", dups_r, dupsid_r, covs_drop_coll, "`cr_method'", vcache_r)
		bw_undef = max((bw_undef, hasmissing(C_b_r[1..3])))
		b_bw_d = ( ((C_b_l[1] + C_b_r[1])  /  ((C_b_r[2] - C_b_l[2])^2 + `scaleregul'*(C_b_r[3] + C_b_l[3]))))^C_b_l[4]
		if  ("`bwrestrict'"=="on")  b_bw_d = min((b_bw_d, bw_max))
		C_h_l  = rdrobust_bw(Y_l, X_l, T_l, Z_l*Qh_l, C_l, fw_l, c=c, o=p, nu=`deriv', o_B=q, h_V=c_bw_l, h_B=b_bw_d, `scaleregul', "`vce_select'", nnmatch, "`kernel'", dups_l, dupsid_l, covs_drop_coll, "`cr_method'", vcache_l)
		bw_undef = max((bw_undef, hasmissing(C_h_l[1..3])))
		C_h_r  = rdrobust_bw(Y_r, X_r, T_r, Z_r*Qh_r, C_r, fw_r, c=c, o=p, nu=`deriv', o_B=q, h_V=c_bw_r, h_B=b_bw_d, `scaleregul', "`vce_select'", nnmatch, "`kernel'", dups_r, dupsid_r, covs_drop_coll, "`cr_method'", vcache_r)
		bw_undef = max((bw_undef, hasmissing(C_h_r[1..3])))
		h_bw_d = ( ((C_h_l[1] + C_h_r[1])  /  ((C_h_r[2] - C_h_l[2])^2 + `scaleregul'*(C_h_r[3] + C_h_l[3]))))^C_h_l[4]
		if  ("`bwrestrict'"=="on")  h_bw_d = min((h_bw_d, bw_max))
		
	}	
	
	
	mat_h   = J(1, 2, .)
	mat_b   = J(1, 2, .)
	
	if (C_b_l[1]==0 | C_b_l[2]==0 | C_b_r[1]==0 | C_b_r[2]==0 |C_b_l[1]==. | C_b_l[2]==. | C_b_l[3]==. | C_b_r[1]==. | C_b_r[2]==. | C_b_r[3]==.) printf("{err}Not enough variability to compute the bias bandwidth (b). Consider using option {cmd:stdvars(on)} (now the default) to standardize the running variable; or check for mass points with {cmd:masspoints(check)}.\n")
	if (C_h_l[1]==0 | C_h_l[2]==0 | C_h_r[1]==0 | C_h_r[2]==0 |C_h_l[1]==. | C_h_l[2]==. | C_h_l[3]==. | C_h_r[1]==. | C_h_r[2]==. | C_h_r[3]==.) printf("{err}Not enough variability to compute the loc. poly. bandwidth (h). Consider using option {cmd:stdvars(on)} (now the default) to standardize the running variable; or check for mass points with {cmd:masspoints(check)}.\n")
	if (bw_undef) {
		display("{err}Not enough variability in the running variable to compute the bandwidth. Check for mass points with option {cmd:masspoints(check)}; if the running variable is discrete, an RD design may not be identified at this sample size.")
		exit(2001)
	}
			
	st_numscalar("N", N)
	st_numscalar("N_l", N_l)
	st_numscalar("N_r", N_r)
	st_numscalar("x_l_min", x_sd*x_l_min)
	st_numscalar("x_l_max", x_sd*x_l_max)
	st_numscalar("x_r_min", x_sd*x_r_min)
	st_numscalar("x_r_max", x_sd*x_r_max)
	st_numscalar("masspoints_found", masspoints_found)
	
	if  ("`bwselect'"=="mserd" | "`bwselect'"=="cerrd" | "`bwselect'"=="msecomb1" | "`bwselect'"=="msecomb2" | "`bwselect'"=="cercomb1" | "`bwselect'"=="cercomb2" | "`bwselect'"=="" | "`all'"!="" ) {
		h_mserd = x_sd*h_bw_d
		b_mserd = x_sd*b_bw_d
		st_numscalar("h_mserd", h_mserd); st_numscalar("b_mserd", b_mserd)
		mat_h[1, 1] = h_mserd
		mat_h[1, 2] = h_mserd
		mat_b[1, 1] = b_mserd
		mat_b[1, 2] = b_mserd
		
	}	
	if  ("`bwselect'"=="msesum" | "`bwselect'"=="cersum" |  "`bwselect'"=="msecomb1" | "`bwselect'"=="msecomb2" |  "`bwselect'"=="cercomb1" | "`bwselect'"=="cercomb2"  |  "`all'"!="")  {
		h_msesum = x_sd*h_bw_s
		b_msesum = x_sd*b_bw_s
		st_numscalar("h_msesum", h_msesum); st_numscalar("b_msesum", b_msesum)
		mat_h[1, 1] = h_msesum
		mat_h[1, 2] = h_msesum
		mat_b[1, 1] = b_msesum
		mat_b[1, 2] = b_msesum
		}
	if  ("`bwselect'"=="msetwo" |  "`bwselect'"=="certwo" | "`bwselect'"=="msecomb2" | "`bwselect'"=="cercomb2"  | "`all'"!="")  {		
		h_msetwo_l = x_sd*h_bw_l
		h_msetwo_r = x_sd*h_bw_r
		b_msetwo_l = x_sd*b_bw_l
		b_msetwo_r = x_sd*b_bw_r
		st_numscalar("h_msetwo_l", h_msetwo_l); st_numscalar("h_msetwo_r", h_msetwo_r)
		st_numscalar("b_msetwo_l", b_msetwo_l); st_numscalar("b_msetwo_r", b_msetwo_r)
		mat_h[1, 1] = h_msetwo_l
		mat_h[1, 2] = h_msetwo_r
		mat_b[1, 1] = b_msetwo_l
		mat_b[1, 2] = b_msetwo_r		
		}
	if  ("`bwselect'"=="msecomb1" | "`bwselect'"=="cercomb1" | "`all'"!="" ) {
		h_msecomb1 = min((h_mserd,h_msesum))
		b_msecomb1 = min((b_mserd,b_msesum))
		st_numscalar("h_msecomb1", h_msecomb1);  st_numscalar("b_msecomb1", b_msecomb1) 
		mat_h[1, 1] = h_msecomb1
		mat_h[1, 2] = h_msecomb1
		mat_b[1, 1] = b_msecomb1
		mat_b[1, 2] = b_msecomb1
		}
	if  ("`bwselect'"=="msecomb2" | "`bwselect'"=="cercomb2" |  "`all'"!="" ) {
		h_msecomb2_l = (sort((h_mserd,h_msesum,h_msetwo_l)',1))[2]
		h_msecomb2_r = (sort((h_mserd,h_msesum,h_msetwo_r)',1))[2]
		b_msecomb2_l = (sort((b_mserd,b_msesum,b_msetwo_l)',1))[2]
		b_msecomb2_r = (sort((b_mserd,b_msesum,b_msetwo_r)',1))[2]
		st_numscalar("h_msecomb2_l", h_msecomb2_l); st_numscalar("h_msecomb2_r", h_msecomb2_r);
		st_numscalar("b_msecomb2_l", b_msecomb2_l); st_numscalar("b_msecomb2_r", b_msecomb2_r);
		mat_h[1, 1] = h_msecomb2_l
		mat_h[1, 2] = h_msecomb2_r
		mat_b[1, 1] = b_msecomb2_l
		mat_b[1, 2] = b_msecomb2_r
	}
	
	cer_h = N^(-(`p'/((3+`p')*(3+2*`p'))))
	if ("`cluster'"!="") cer_h = (g_l+g_r)^(-(`p'/((3+`p')*(3+2*`p'))))
	cer_b = 1
	
	if  ("`bwselect'"=="cerrd" | "`all'"!="" ){
		h_cerrd = h_mserd*cer_h
		b_cerrd = b_mserd*cer_b
		st_numscalar("h_cerrd", h_cerrd); st_numscalar("b_cerrd", b_cerrd)
		mat_h[1, 1] = h_cerrd
		mat_h[1, 2] = h_cerrd
		mat_b[1, 1] = b_cerrd
		mat_b[1, 2] = b_cerrd
		}
	if  ("`bwselect'"=="cersum" | "`all'"!="" ){
		h_cersum = h_msesum*cer_h
		b_cersum=  b_msesum*cer_b
		st_numscalar("h_cersum", h_cersum); st_numscalar("b_cersum", b_cersum)
		mat_h[1, 1] = h_cersum
		mat_h[1, 2] = h_cersum
		mat_b[1, 1] = b_cersum
		mat_b[1, 2] = b_cersum
		}
	if  ("`bwselect'"=="certwo" | "`all'"!="" ){
		h_certwo_l   = h_msetwo_l*cer_h
		h_certwo_r   = h_msetwo_r*cer_h
		b_certwo_l   = b_msetwo_l*cer_b
		b_certwo_r   = b_msetwo_r*cer_b
		st_numscalar("h_certwo_l", h_certwo_l); st_numscalar("h_certwo_r", h_certwo_r);
		st_numscalar("b_certwo_l", b_certwo_l); st_numscalar("b_certwo_r", b_certwo_r);
		mat_h[1, 1] = h_certwo_l
		mat_h[1, 2] = h_certwo_r
		mat_b[1, 1] = b_certwo_l
		mat_b[1, 2] = b_certwo_r
		}
	if  ("`bwselect'"=="cercomb1" | "`all'"!="" ){
		h_cercomb1 = h_msecomb1*cer_h
		b_cercomb1 = b_msecomb1*cer_b
		st_numscalar("h_cercomb1", h_cercomb1);	st_numscalar("b_cercomb1", b_cercomb1)
		mat_h[1, 1] = h_cercomb1
		mat_h[1, 2] = h_cercomb1
		mat_b[1, 1] = b_cercomb1
		mat_b[1, 2] = b_cercomb1
		}
	if  ("`bwselect'"=="cercomb2" | "`all'"!="" ){
		h_cercomb2_l = h_msecomb2_l*cer_h
		h_cercomb2_r = h_msecomb2_r*cer_h
		b_cercomb2_l = b_msecomb2_l*cer_b
		b_cercomb2_r = b_msecomb2_r*cer_b
		st_numscalar("h_cercomb2_l", h_cercomb2_l); st_numscalar("h_cercomb2_r", h_cercomb2_r);
		st_numscalar("b_cercomb2_l", b_cercomb2_l); st_numscalar("b_cercomb2_r", b_cercomb2_r);
		mat_h[1, 1] = h_cercomb2_l
		mat_h[1, 2] = h_cercomb2_r
		mat_b[1, 1] = b_cercomb2_l
		mat_b[1, 2] = b_cercomb2_r
	}
	
	
		st_matrix("mat_h", mat_h)
		st_matrix("mat_b", mat_b)

}
* close mata




	*******************************************************************************
	disp ""
	if ("`fuzzy'"=="") {
		if ("`covs'"=="") {
			if      ("`deriv'"=="0") disp in yellow "Bandwidth estimators for sharp RD local polynomial regression." 
			else if ("`deriv'"=="1") disp in yellow "Bandwidth estimators for sharp kink RD local polynomial regression."	
			else                     disp in yellow "Bandwidth estimators for sharp RD local polynomial regression. Derivative of order " `deriv' "."	
		}
		else {
			if      ("`deriv'"=="0") disp in yellow "Bandwidth estimators for covariate-adjusted sharp RD local polynomial regression." 
			else if ("`deriv'"=="1") disp in yellow "Bandwidth estimators for covariate-adjusted sharp kink RD local polynomial regression."	
			else                     disp in yellow "Bandwidth estimators for covariate-adjusted sharp RD local polynomial regression. Derivative of order " `deriv' "."	
		}
	}
	else {
		if ("`covs'"=="") {
			if      ("`deriv'"=="0") disp in yellow "Bandwidth estimators for fuzzy RD local polynomial regression." 
			else if ("`deriv'"=="1") disp in yellow "Bandwidth estimators for fuzzy kink RD local polynomial regression."	
			else                     disp in yellow "Bandwidth estimators for fuzzy RD local polynomial regression. Derivative of order " `deriv' "."	
		}
		else {
			if      ("`deriv'"=="0") disp in yellow "Bandwidth estimators for covariate-adjusted fuzzy RD local polynomial regression." 
			else if ("`deriv'"=="1") disp in yellow "Bandwidth estimators for covariate-adjusted fuzzy kink RD local polynomial regression."	
			else                     disp in yellow "Bandwidth estimators for covariate-adjusted fuzzy RD local polynomial regression. Derivative of order " `deriv' "."	
		}
	}
	disp ""

	* `c_orig' was never defined, so the header printed a BLANK cutoff on every
	* run. rdrobust displays the option macro `c' directly; do the same.
	disp in smcl in gr "{ralign 18: Cutoff c = `c'}"  _col(19) " {c |} " _col(21) in gr "Left of " in yellow "c"  _col(33) in gr "Right of " in yellow "c" _col(55) in gr "Number of obs = "  in yellow %10.0f scalar(N)
	disp in smcl in gr "{hline 19}{c +}{hline 22}"                                                                                                              _col(55) in gr "Kernel        = "  in yellow "{ralign 10:`kernel_type'}" 
	disp in smcl in gr "{ralign 18:Number of obs}"         _col(19) " {c |} " _col(21) as result %9.0f scalar(N_l)      _col(34) %9.0f  scalar(N_r)                         _col(55) in gr "VCE method    = "  in yellow "{ralign 10:`vce_type'}" 
	disp in smcl in gr "{ralign 18:Min of `x'}"            _col(19) " {c |} " _col(21) as result %9.3f scalar(x_l_min)  _col(34) %9.3f  scalar(x_r_min)  
	disp in smcl in gr "{ralign 18:Max of `x'}"            _col(19) " {c |} " _col(21) as result %9.3f scalar(x_l_max)  _col(34) %9.3f  scalar(x_r_max)  
	disp in smcl in gr "{ralign 18:Order est. (p)}"        _col(19) " {c |} " _col(21) as result %9.0f `p'        _col(34) %9.0f  `p'                              
	disp in smcl in gr "{ralign 18:Order bias (q)}"        _col(19) " {c |} " _col(21) as result %9.0f `q'        _col(34) %9.0f  `q'  
	if ("`masspoints'"=="check" | masspoints_found==1) disp in smcl in gr "{ralign 18:Unique obs}"     _col(19) " {c |} " _col(21) as result %9.0f scalar(M_l)           _col(34) %9.0f  scalar(M_r)                    
	if ("`cluster'"!="") disp in smcl in gr "{ralign 18:Number of clusters}" _col(19) " {c |} " _col(21) as result %9.0f scalar(g_l)       _col(34) %9.0f  scalar(g_r)                         
				
			
	disp ""
	if ("`fuzzy'"=="") disp           "Outcome: `y'. Running variable: `x'."
	else               disp in yellow "Outcome: `y'. Running variable: `x'. Treatment Status: `fuzzyvar'."	
	disp in smcl in gr "{hline 19}{c TT}{hline 30}{c TT}{hline 29}"
	disp in smcl in gr _col(19) " {c |} "             _col(30) "BW est. (h)"    _col(50) " {c |} " _col(60) "BW bias (b)"  
	disp in smcl in gr "{ralign 18:Method}"        _col(19) " {c |} " _col(22) "Left of " in yellow "c" _col(40) in green "Right of " in yellow "c"  in green _col(50) " {c |} " _col(53)  "Left of " in yellow "c" _col(70) in green "Right of " in yellow "c" 
	disp in smcl in gr "{hline 19}{c +}{hline 30}{c +}{hline 29}" 
		
	if  ("`bwselect'"=="mserd" | "`bwselect'"=="" | "`all'"!="" ) {
		disp in smcl in gr "{ralign 18:mserd}"    _col(19) " {c |} " _col(22) as result %9.3f scalar(h_mserd)  _col(41) %9.3f  scalar(h_mserd)  in green _col(50) " {c |} " _col(51) as result %9.3f scalar(b_mserd)  _col(71) %9.3f  scalar(b_mserd)                                
	}
	if  ("`bwselect'"=="msetwo"  | "`all'"!="")  {		
		disp in smcl in gr "{ralign 18:msetwo}"   _col(19) " {c |} " _col(22) as result %9.3f scalar(h_msetwo_l) _col(41) %9.3f  scalar(h_msetwo_r) in green _col(50) " {c |} " _col(51) as result %9.3f scalar(b_msetwo_l)           _col(71) %9.3f  scalar(b_msetwo_r)                                
	}
	if  ("`bwselect'"=="msesum"  |  "`all'"!="")  {
		disp in smcl in gr "{ralign 18:msesum}"   _col(19) " {c |} " _col(22) as result %9.3f scalar(h_msesum) _col(41) %9.3f  scalar(h_msesum)  in green _col(50) " {c |} " _col(51) as result %9.3f scalar(b_msesum)           _col(71) %9.3f  scalar(b_msesum)                             
	}
	if  ("`bwselect'"=="msecomb1" | "`all'"!="" ) {
		disp in smcl in gr "{ralign 18:msecomb1}" _col(19) " {c |} " _col(22) as result %9.3f scalar(h_msecomb1) _col(41) %9.3f  scalar(h_msecomb1) in green _col(50) " {c |} " _col(51) as result %9.3f scalar(b_msecomb1)           _col(71) %9.3f  scalar(b_msecomb1)                                 
	}
	if  ("`bwselect'"=="msecomb2" |  "`all'"!="" ) {
		disp in smcl in gr "{ralign 18:msecomb2}" _col(19) " {c |} " _col(22) as result %9.3f scalar(h_msecomb2_l) _col(41) %9.3f  scalar(h_msecomb2_r) in green _col(50) " {c |} " _col(51) as result %9.3f scalar(b_msecomb2_l)           _col(71) %9.3f  scalar(b_msecomb2_r)                                  
	}
	if  ("`all'"!="" ) disp in smcl in gr "{hline 19}{c +}{hline 30}{c +}{hline 29}"
	if  ("`bwselect'"=="cerrd" | "`all'"!="" ){
		disp in smcl in gr "{ralign 18:cerrd}"    _col(19) " {c |} " _col(22) as result %9.3f scalar(h_cerrd) _col(41) %9.3f  scalar(h_cerrd) in green _col(50) " {c |} " _col(51) as result %9.3f scalar(b_cerrd)           _col(71) %9.3f  scalar(b_cerrd)                                
	}
	if  ("`bwselect'"=="certwo" | "`all'"!="" ){
		disp in smcl in gr "{ralign 18:certwo}"   _col(19) " {c |} " _col(22) as result %9.3f scalar(h_certwo_l) _col(41) %9.3f  scalar(h_certwo_r) in green _col(50) " {c |} " _col(51) as result %9.3f scalar(b_certwo_l)           _col(71) %9.3f  scalar(b_certwo_r)                                
	}
	if  ("`bwselect'"=="cersum" | "`all'"!="" ){
		disp in smcl in gr "{ralign 18:cersum}"   _col(19) " {c |} " _col(22) as result %9.3f scalar(h_cersum) _col(41) %9.3f  scalar(h_cersum) in green _col(50) " {c |} " _col(51) as result %9.3f scalar(b_cersum)           _col(71) %9.3f  scalar(b_cersum)                                
	}
	if  ("`bwselect'"=="cercomb1" | "`all'"!="" ){
		disp in smcl in gr "{ralign 18:cercomb1}" _col(19) " {c |} " _col(22) as result %9.3f scalar(h_cercomb1) _col(41) %9.3f  scalar(h_cercomb1) in green _col(50) " {c |} " _col(51) as result %9.3f scalar(b_cercomb1)           _col(71) %9.3f  scalar(b_cercomb1)                              
	}
	if  ("`bwselect'"=="cercomb2" | "`all'"!="" ){
		disp in smcl in gr "{ralign 18:cercomb2}" _col(19) " {c |} " _col(22) as result %9.3f scalar(h_cercomb2_l) _col(41) %9.3f  scalar(h_cercomb2_r) in green _col(50) " {c |} " _col(51) as result %9.3f scalar(b_cercomb2_l)           _col(71) %9.3f  scalar(b_cercomb2_r)                              
	}
	disp in smcl in gr "{hline 19}{c BT}{hline 30}{c BT}{hline 29}" 
   	if ("`covs'"!="")        di "Covariate-adjusted estimates. Additional covariates included: `ncovs'"
	if ("`masspoints'"=="check")  di "Running variable checked for mass points."
	if ("`masspoints'"=="adjust" &  masspoints_found==1) di "Estimates adjusted for mass points in the running variable."  	 	

	if ("`cluster'"!="")     di "Std. Err. adjusted for clusters in " "`clustvar'"
	if ("`scaleregul'"!="1") di "Scale regularization: " `scaleregul'
	if ("`sharpbw'"!="")   	 di in red "WARNING: bandwidths automatically computed for sharp RD estimation."
	if ("`perf_comp'"!="")   di in red "WARNING: bandwidths automatically computed for sharp RD estimation because perfect compliance was detected on at least one side of the threshold."

	}
	local _rc = _rc
	cwf `_orig_frame'
	frame drop `_work_frame'
	if `_rc' {
		* Error path: best-effort per-name Mata cleanup before reraising.
		capture mata: _mtx = direxternal("*"); st_local("_mata_after", rows(_mtx) ? invtokens(_mtx') : "")
		capture mata: mata drop _mtx
		local _mata_new : list _mata_after - _mata_before
		foreach _mname of local _mata_new {
			capture mata mata drop `_mname'
		}
		error `_rc'
	}
	}

	ereturn clear
	ereturn scalar N   = scalar(N)
	ereturn scalar N_l = scalar(N_l)
	ereturn scalar N_r = scalar(N_r)
	ereturn scalar c = `c'
	ereturn scalar p = `p'
	ereturn scalar q = `q'
	if ("`cluster'"!="") ereturn scalar n_clust = scalar(g_l) + scalar(g_r)
	ereturn local kernel = "`kernel_type'"
	ereturn local bwselect = "`bwselect'"
	ereturn local vce_select = "`vce_raw'"
	ereturn local vce_type   = "`vce_type'"
	if ("`covs'"!="")    ereturn local covs "`covs'"
	if ("`cluster'"!="") ereturn local clustvar "`clustvar'"
	ereturn local runningvar "`x'"
	ereturn local depvar "`y'"
	* Title for estimates replay / estimates table
	if ("`fuzzy'"=="") local _rd_title "RD bandwidth selection (sharp)"
	else                local _rd_title "RD bandwidth selection (fuzzy)"
	if ("`covs'"!="")   local _rd_title "`_rd_title', covariate-adjusted"
	ereturn local title   "`_rd_title'"
	ereturn local cmdline "rdbwselect `0'"
	ereturn local cmd     "rdbwselect"
	ereturn local precision "`precision'"

	ereturn matrix mat_h = mat_h
	ereturn matrix mat_b = mat_b
	
	if  ("`bwselect'"=="mserd" | "`bwselect'"=="" | "`all'"!="" ) {
		ereturn scalar h_mserd = scalar(h_mserd)
		ereturn scalar b_mserd = scalar(b_mserd)
		}
	if  ("`bwselect'"=="msesum"  |  "`all'"!="")  {
		ereturn scalar h_msesum = scalar(h_msesum)
		ereturn scalar b_msesum = scalar(b_msesum)
		}
	if  ("`bwselect'"=="msetwo"  | "`all'"!="")  {	
		ereturn scalar h_msetwo_l = scalar(h_msetwo_l)
		ereturn scalar h_msetwo_r = scalar(h_msetwo_r)
		ereturn scalar b_msetwo_l = scalar(b_msetwo_l)
		ereturn scalar b_msetwo_r = scalar(b_msetwo_r)
		}
	if  ("`bwselect'"=="msecomb1" | "`all'"!="" ) {
		ereturn scalar h_msecomb1 = scalar(h_msecomb1)
		ereturn scalar b_msecomb1 = scalar(b_msecomb1)
		}
	if  ("`bwselect'"=="msecomb2" | "`all'"!="" ) {
		ereturn scalar h_msecomb2_l = scalar(h_msecomb2_l)
		ereturn scalar h_msecomb2_r = scalar(h_msecomb2_r)
		ereturn scalar b_msecomb2_l = scalar(b_msecomb2_l)
		ereturn scalar b_msecomb2_r = scalar(b_msecomb2_r)
		}
	if  ("`bwselect'"=="cerrd" | "`all'"!="") {
		ereturn scalar h_cerrd = scalar(h_cerrd)
		ereturn scalar b_cerrd = scalar(b_cerrd)
		}
	if  ("`bwselect'"=="cersum" | "`all'"!="") {
		ereturn scalar h_cersum = scalar(h_cersum)
		ereturn scalar b_cersum = scalar(b_cersum)
		}
	if  ("`bwselect'"=="certwo" | "`all'"!="") {
		ereturn scalar h_certwo_l = scalar(h_certwo_l)
		ereturn scalar h_certwo_r = scalar(h_certwo_r)
		ereturn scalar b_certwo_l = scalar(b_certwo_l)
		ereturn scalar b_certwo_r = scalar(b_certwo_r)
		}
	if  ("`bwselect'"=="cercomb1" | "`all'"!="") {
		ereturn scalar h_cercomb1 = scalar(h_cercomb1)
		ereturn scalar b_cercomb1 = scalar(b_cercomb1)
		}
	if  ("`bwselect'"=="cercomb2" | "`all'"!="") { 
		ereturn scalar h_cercomb2_l = scalar(h_cercomb2_l)
		ereturn scalar h_cercomb2_r = scalar(h_cercomb2_r)
		ereturn scalar b_cercomb2_l = scalar(b_cercomb2_l)
		ereturn scalar b_cercomb2_r = scalar(b_cercomb2_r)
	}

	* Drop only the Mata externals we created (set difference vs the
	* entry-time snapshot). Library functions stay loaded; the user's
	* own Mata variables are preserved.
	mata: _mtx = direxternal("*"); st_local("_mata_after", rows(_mtx) ? invtokens(_mtx') : "")
	mata: mata drop _mtx
	local _mata_new : list _mata_after - _mata_before
	if `"`_mata_new'"' != "" mata mata drop `_mata_new'

end

* Covariates. The functions with the same names in rdrobust.ado and rdplot.ado are the same.
mata:
// Residuals of the columns of D from the polynomial R, times the square root of the
// weights. The second pass takes out what rounding left in the first.
real matrix rdrobust_covs_net(real matrix D, real matrix R, real colvector W, real matrix invG)
{
	real scalar i
	real matrix E

	E = D
	for (i=1; i<=2; i++) E = E - R*(invG*quadcross(R, W, E))
	return(E:*sqrt(W))
}

// Combinations T of the covariates Z that a fit can use: E*T is orthonormal, where E is
// rdrobust_covs_net() of Z. Each covariate is divided by its size, the root mean square
// of its values other than 0, so that none is left out because of its units. A
// combination is not used if its mean square net of the polynomial is up to 1e-15. With
// collinear covariates rounding leaves far less than that there, but more in Z'WZ net of
// the polynomial.
real matrix rdrobust_covs_comb(real matrix E, real matrix Z, real colvector W)
{
	real rowvector size
	real colvector s, k
	real matrix A, U, Vt

	size = editmissing(sqrt(quadcolsum(W:*Z:^2):/quadcolsum(W:*(Z:!=0))), 1)
	size = size + (size:==0)
	A = E:/size
	if (rows(A)<cols(A)) A = A \ J(cols(A)-rows(A), cols(A), 0)
	svd(A, U, s, Vt)
	k = selectindex(s:^2:>1e-15*quadsum(W))
	return(length(k) ? Vt[k,]':/size':/s[k]' : J(cols(Z), 1, 0))
}

// Combinations of the covariates for rdrobust_bw(), which finds their coefficients in
// the window h with a polynomial of order o. With covs_drop(pinv), those that this fit
// can use; otherwise, the covariates as they are.
real matrix rdrobust_covs_pilot(real matrix Z, real colvector X, real colvector fw, real scalar c, real scalar h, string scalar kernel, real scalar o, real scalar drop)
{
	real scalar j
	real colvector W, i, u
	real matrix R, G

	if (rows(Z)==1 | drop!=2) return(I(cols(Z)))
	W = rdrobust_kweight(X, c, h, kernel)
	if (length(fw)>1) W = fw:*W
	i = selectindex(W:>0)
	W = W[i]
	u = (X[i]:-c)/h
	R = J(length(i), o+1, 1)
	for (j=2; j<=o+1; j++) R[,j] = R[,j-1]:*u
	G = cholinv(quadcross(R, W, R))
	if (hasmissing(G)) G = pinv(quadcross(R, W, R))
	return(rdrobust_covs_comb(rdrobust_covs_net(Z[i,], R, W, G), Z[i,], W))
}
end
