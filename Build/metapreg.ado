/*
CREATED:	8 Sep 2017
AUTHOR:		Victoria N Nyaga
PURPOSE: 	Generalized linear fixed, mixed & random effects modelling of binomial data.

VERSION: 	5.0.0

NOTES
1. Variable names and group names should not contain underscore(_)
2. Data should be sorted and no duplicates
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
UPDATES
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
DATE:						DETAILS:
24.08.2020
							grid: Grid lines between studies
							noveral in help file changed to noOVerall
							Print full matrix of rr when data is not repeated
							Print # of studies
							Correct the tick & axis position for sp
							Correct computation of the I2
							graphsave(filename) option included
03.09.2020					Change paired to comparative
14.19.2020					Correct way of counting the distinct groups in the meta-analysis
							Check to ensure variable names do no contain underscore.
12.02.2021					paired data: a b c d comparator index covariates, by(byvar)
							comparator, index, byvar need to be string
							Need to test more with more covariates!!!
09.07.2021					cimodel > cimethod
							Overal isq not showing with dp>2
01.02.2022					Change paired to matched
							paired data: n1 n2 N comparator index covariates, by(byvar)
							Subgroup analysis with superimposed graphs; stratify option
							stratify not an option for paired, matched or network
15.03.2022					design(independent|matched|paired|comparative|network, baselevel(string))
						    network data: n N Assignment covariates ....repeated measurements per study	
27.05.2022					Corrections on absoutp
							stratify + comparative + outplot(RR) 
11.02.2023					change network to abnetwork, paired to pcbnetwork, matched to mcbnetwork							
							Work on: hetout, stratify marginal results with 1 study
07.03.2023					change independent to general
21.03.2023					Compute weights from the maximized log likelihood
							Exact inference in few studies
18.04.2023					Use t-distribution for summaries
05.06.2023					Simulate posterior distributions
							smooth:Option to generate smooth estimates							
26.07.2023 					if version 16; use melogit instead of meqrlogit	
20.09.2023					Include outplot(OR)	
23.10.2023					nsims;how many times to simulate the posterior distributions	
31.10.2023					cloglog ink (might be better if p > .9)	loglog ink (might be better if p < .1)	
10.01.2024					Fit FE/Hexact if RE fails.
							If isq = ., suppress the text in the graph
01.02.2024					Introduce beta-binomial regression :cbbetabin - common beta beta-binomial, crbetabin - common rho beta-binomial	
05.02.2024					Introduce catterpillar plot	
							seperate forest and catterpillar plot options
26.02.2024					Introduce Bayesian in version >16.1
							inference(frequentist|bayesian)
							More options for rr ci's; katz, bailey, noether, asihn
28.03.2024					popstat(median|mean)
11.04.2024					cov(commonint|commonslope)
18.04.2024					Request for working directory if bayesian and inform the user to delete the datasets afterwards	
19.04.2024					Introduce outplot(lor|lrr)	
04.05.2024					aliasdesign; for abnetwork/general processing as comparative
24.05.2024					link(log); only for fixed|mixed and frequentist
							cov(freeint) - each study has its own intercept aka stratified intercepts
04.06.2024					outplot(rd)	
24.06.2024					Print all table unless otherwise
02.07.2024					Generate graphs in all scales	
25.10.2024					Regresss a b c d data when there is one test, i.e simplified mcbnetwork.matched-pair, introduce design(mpair)	
25.02.2025					Do not print marginal estimates of logits, p, rd and rr if cov(freeint) since they are irrelevant.	
28.04.2025					Work with encoded variables as well as string as categorical
09.05.2025					popstat(median|mean) ------> stat(median|mean)	
15.05.2025					ocimethod ------>scimethod summary CI method
20.05.2025					Remove prediction					
25.11.2026					metapreg: ipd option - individual patient data (0/1 outcome clustered in study).
							General design, frequentist, logit link. Collapse to Events/Total when there are no 
							patient-level continuous covariates; otherwise Bernoulli melogit with within/between split,
							rslope(varlist), study-level presentation (observed + smooth), metapplot forest plot.
26.11.2026					Study-effect simulation from the exact conditional posterior (Mata); 
							summary weights 1 per row;
							degenerate-fit warning; 
							heterogeneity table per covariance structure (I2tau/I2sigma note).
27.11.2026					IPD collapsed to covariate patterns (nocollapse); 
							at(var = (numlist)); 
							comparative with several rows per study arm (check_arms, conditional study rows, standardized simulation).
28.11.2026					Conditional summary: one row at the means of the continuous covariates (before Overall).
29.11.2026					prediction: new-study distribution (median, 50% and level% limits), frequentist and Bayesian
							(pseudo-study in bayesmh), all designs; 
							own row "Prediction (new study)" in itable and plot.
							Fixes: study count (studies, not rows); 
							exit codes; 
							per-stratum model in scimethod/hetout;
							Comparator in the reduced models; 
							abnetwork/network tests on design(); 
							bwd paths with "/";
							dead program postsim removed.
30.11.2026					design(comparative|mpair, coding(centred|indicator)): coding of the arm in the random
							treatment effect (study slope). 
							Default centred (-0.5/+0.5; Riley et al. 2020): equal random-effect
							variance in both arms. coding(indicator) = 0/1 as 
							before (reproduces earlier results). The fixed
							part keeps 0/1, so mu, the summary log OR and the summaries keep their meaning; 
							tausq is then the variance of the arm-average study effect. 
							Applies to cov(independent|unstructured|freeint|commonint)
							(commonslope has no random slope; unstructured is the same model under both codings).
01.12.2026					e(ic): the full information-criteria table (frequentist: N ll0 ll df AIC BIC from estat ic;
							Bayesian: DIC log(ML) log(BF) from bayesstats ic). e(gof) unchanged (AIC BIC | log(ML) log(BF)).
02.12.2026					Fix crbetabin rc111: popabsouti was never created for crbetabin but copied into popabsout.
							IPD: split(varlist) - only the listed covariates split into within/between parts.
							Bayesian: hierarchical centring of study-level covariates (default; nohcentre).
							standardize: standardized population-averaged rows (default: by observed level).
03.12.2026					tauprior(halfnormal # | halfcauchy # | igamma): prior of the between-study SD(s);
							default half-normal(1) when available (Stata 19 StataNow), otherwise igamma.
							Comparative rows labelled "treat yes vs no"; ib#. natural order in the tables.
04.12.2026					Bayesian cov(independent), centred coding: treatment effect as the free parameter
							{events:b_varx} (factor-variable parameters are not allowed in prior expressions).
07.12.2026					Bayesian starting values also after the meqrlogit fallback (equation eq1); 
							cov(unstructured): starting values for the study effects and Sigma in all chains.
09.12.2026					margins ..., noestimcheck (rows "not estimable" when a collinear term is dropped).
							nsims() capped at the largest matrix dimension of the edition.
							NOTE for arm-specific covariates (constant in one arm); companion command armcentre.
							Saving/loading the results never stops metapreg; a locked file gets a new name.
10.12.2026					Heterogeneity: tau2share/sigma2share; latent-scale variance partition table (ICC).
							Notes per table numbered (NOTES: 1., 2.); model description spaced, coding stated.
10.12.2026					Version 5.0.0 released (was metapreg_beta); version 4.0.0 archived as metapreg1.
15.12.2026					Forest plot, comparative: lcols()/rcols() columns split by arm get a two-row heading, the variable
							centred over its two arm columns (Total over No | Yes) instead of total_no total_yes.
							outplot(abs), comparative: study CIs, points and arrows in the colour of their arm, as the diamonds
							and the legend (the arm-coloured CIs were built but not drawn); a colour given in ciopts()
							or pointopts() is used for both arms.
							arrowopts() is now read (the syntax said arrowopt): arrows of the CIs beyond the axis.
							ipd: variable labels kept through collapse, which relabels them "(first) ..." (headings of lcols()/rcols()).
							smooth: the axis range (no xlabel()) covers the smooth CIs too, and smooth CIs beyond the axis get an
							arrow in the colour of their line; legend: observed (thick line), model-based (thin line).
							A legend() given by the user now takes precedence over the default legend.
							CIs (observed, smooth) entirely outside the axis: arrow head at the edge of the axis (nothing was shown).
							Column titles never lose words; the title of the study column uses fewer lines.
							studyid() numeric with a value label: the studies are shown by their label (was: the number).
							Forest plot: estimates and limits kept in double; an upper limit that is missing or too large to draw
							(> 1e37) goes to the edge of the axis: smooth CIs with an arrow, legend drawn, diamond cut at the axis
							(smooth CIs and legend were missing, and half of the diamond).
							stratify: "Number of observations" of all strata no longer counts the empty simulation rows (was 800).
							Stata 14-15: every run stopped with "c(max_matdim) undefined"; matsize raised to nsims if needed;
							inference(bayesian) before Stata 16.1: clear error. Also: number of levels without r(r) of levelsof,
							and no syntax statement or call with more than 70 options. melogit in every version (was meqrlogit
							in Stata 14-15). ipd works from Stata 14 (was limited to 16+).
							lmetapreg.mlib missing, old or built in a newer Stata: clear error at the start.
							New options: noheader (no model description), nohet (no heterogeneity test and variance partition;
							with sumtable(none) also no within/between table). nohet was silently ignored before.
							melogit fails: other starting values, 15 integration points, then Laplace, instead of the quadrature of
							meqrlogit, whose log likelihood (AIC, BIC, LR tests) was off with large studies.
16.12.2026					sumtable(): conabs conrd conrr conlrr conor conlor = conditional summary only; popabs poprd poprr poplrr
							popor poplor = population-averaged only; abs rd rr or still show both. lrr and lor show the log
							ratios (were the RR and OR tables). Unknown words are an error, tables that do not exist for the
							model are named in a NOTE. Base level of the population-averaged log ratios is 0 (was 1).
							model(hexact) with a categorical covariate: the exact OR was WRONG since 17.06.2024 (v3.0.2): the
							group totals did not reach exlogistic (total() twice in the syntax of freqestr), which then used
							event > 0 (yes/no) per study arm as the outcome. e(exactorout) and the plotted exact OR were affected.
							The exact OR is computed in Mata (lmetapreg.mlib), same results as exlogistic, also for large datasets.
							model(hexact, exlogistic [memory(#)]): the same from exlogistic itself, for small datasets.
							NOTE on zero events: the number of studies per arm and double-zero, instead of their names.
							model(hexact), design(comparative): the exact OR is now conditional on the study;
							model(hexact, pooled) gives the OR of the arms pooled over the studies (the model until now).
							model(hexact), general design with a categorical covariate: stopped with "varlist required".
*/

/*++++++++++++++++++++++	METAPREG +++++++++++++++++++++++++++++++++++++++++++
						WRAPPER FUNCTION
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
cap program drop metapreg
program define metapreg, eclass sortpreserve byable(recall)

	version 14.1
	
	if _caller() >= 16 {
		version 16.1
	}
	
	//Replay: tables and plots from the saved results of an earlier run, without refitting
	//  metapreg, replay [using(filename)] [display options]
	gettoken mpfirst : 0, parse(" ,")
	if `"`mpfirst'"' == "," {
		metapreg_show `0'
		exit
	}
	
	//the varlist as typed (syntax may drop a c. prefix): the factor-variable prefixes are read from it
	gettoken mpvarsraw : 0, parse(",")
	
	//split(varlist): with ipd, only these covariates are split into within/between. Read here, before syntax, because
	//the option name clashes with nosplit (factor-variable prefixes, e.g. i.smoke, are dropped)
	global metapreg_splitvars
	if ustrregexm(`"`0'"', "([, ])split\(([^)]*)\)") {
		local mpsplitpre = ustrregexs(1)
		local mpsplitraw = ustrregexs(2)
		local 0 = ustrregexrf(`"`0'"', "([, ])split\([^)]*\)", "`mpsplitpre'")
		foreach w of local mpsplitraw {
			if strpos("`w'", ".") local w = substr("`w'", strpos("`w'", ".") + 1, .)
			global metapreg_splitvars "$metapreg_splitvars `w'"
		}
		global metapreg_splitvars = strtrim("$metapreg_splitvars")
		if "$metapreg_splitvars" == "" {
			di as error "split(): specify the covariates to split"
			exit 198
		}
	}
	
	// SECTION 1: Load input syntax
	#delimit ;
	syntax varlist(min=1 fv) [if] [in], 
		STudyid(varname) [
		SAVing(string) /*file (without extension) for the results state: filename.dta + filename.mpr; default c(tmpdir)/metapreg_last_<session id>*/
		
		/*IPD options (beta)*/
		IPD /*individual participant data (one row per individual): varlist = y(0/1) covariates*/
		RSLope(varlist) /*random slopes by study for continuous covariates*/
		noSPLit /*do not split patient-level covariates (continuous and categorical) into within/between*/
		noHCentre /*bayesian: no hierarchical centring of continuous study-level covariates*/
		TAUPrior(string) /*bayesian: halfnormal [#] | halfcauchy [#] (Stata 19) | igamma; default halfnormal 1 in Stata 19, igamma before*/
		BETWEENpct(real 10) /*ipd: between-study OR of a categorical covariate per # percentage points of study proportion*/
		STANDardize /*ipd, general design: population-averaged rows of categorical covariates standardized (counterfactual) instead of by observed level*/
		noCOLlapse /*ipd, patient-level route: do not collapse the patients to covariate patterns (same likelihood)*/
		
		/*Model options*/
		Model(string) //model(random|mixed|fixed|hexact|cbbetabin|crbetabin, options)
		INFerence(string) //inference(FREQuentist|BAYesian)
		BWD(string asis) /*working directory to save bayesian estimates*/
		link(string) /*logit|cloglog|loglog|log*/
		DESign(string asis) //design(general|mpair|mcbnetwork|paired-pcbnetwork|comparative|network-abnetwork, baselevel(string) | cov(commonslope|commonint|freeint|inde|unstr))
		ALIASdesign(string) //aliasdesign(comparative)
		MC /*Model comparison - Saves time*/
		PROGress /*See the model fitting*/
		by(varname)
		STRatify  /*Stratified analysis, requires byvar()*/	
		ALphasort
		INTeraction
		SMooth nsims(integer 800) //max dim in stata ic
		PREDiction /*prediction interval for a new study (random-effects models)*/
		AT(string asis) /*summaries at values of covariates, e.g. at(age = (20(2)30))*/
		
		/*Display options*/
		CImethod(string asis) //i=[wald, exact, score], s=[wald, exact, score, t]
		GOF //Goodness of fit
		DOWNload(string asis) 
		DP(integer 2)
		POwer(integer 0)		
		Level(integer 95) 
		LABEL(string) 

		outplot(string) //abs|rr|or|lor|lrr|rd
		SUMTable(string asis) //none|all|logit|abs|rd|rr|lrr|or|lor, con<metric>, pop<metric>
		SUMMARYonly
		SUMStat(string asis)
		STAt(string) //median|mean ; median is default
		
		/*options that go to the forest plot*/
		FOptions(string asis) /*Options specific to the forest plot*/
		COptions(string asis) /*Options specific to the catterpilar plot*/

		noGRaph //Synonym with nofplot
		noFPlot
		CATPplot
		noSUBgroup 
		noOVerall 
		noITAble
		noWT
		
		noOVLine 
		noSTats 
		noBox
		DOUBLE 
		AStext(integer 50) 
		CIOpts(passthru) 
		DIAMopts(passthru) 
		OLineopts(passthru) 
		POINTopts(passthru) 
		BOXopts(passthru) 
		RCols(string asis) /*variables; with ipd also computed columns newname=fn(var)*/
		SORtby(string asis)
		LCols(string asis) 		
		SUBLine
		TEXts(real 1.0) 
		XLAbel(string asis)
		PXlabel(string asis)  //proportions labels
		RXlabel(string asis)  //Ratios labels
		XLIne(passthru)	/*silent option*/	
		XTick(passthru)  
		graphsave(passthru)
		logscale		
		*] ;
	#delimit cr

	//noheader, nohet: read from the remaining options (the syntax above has the 70 options Stata 14 allows)
	mp_tabopts, `options'
	//sumtable(): known words only (stops before the fit)
	mp_sumtable `"`sumtable'"'

	//Factor-variable notation in the varlist: i.var (categorical), c.var (continuous), ib#.var / ib(first).var /
	//ib(last).var (categorical with base level #). Stripped here; applied to the working copy below (value labels)
	local fvcat
	local fvcont
	local fvbase
	local fvplain
	//prefixes as typed (up to if/in); names from the parsed varlist
	local fvtyped
	foreach t of local mpvarsraw {
		if inlist(`"`t'"', "if", "in") continue, break
		if strpos(`"`t'"', ".") local fvtyped `"`fvtyped' `t'"'
	}
	local fvnames
	foreach t of local varlist {
		local dot = strrpos("`t'", ".")
		local fvnames "`fvnames' `=substr("`t'", `dot' + 1, .)'"
	}
	foreach t of local fvtyped {
		if strpos("`t'", "#") continue
		local dot = strrpos("`t'", ".")
		local v = substr("`t'", `dot' + 1, .)
		cap unab vfull : `v', max(1)
		if _rc == 0 local v "`vfull'"
		local t = substr("`t'", 1, `dot') + "`v'"
		if !`: list v in fvnames' continue
		local fvkeep
		foreach u of local varlist {
			local udot = strrpos("`u'", ".")
			if substr("`u'", `udot' + 1, .) == "`v'" local fvkeep "`fvkeep' `t'"
			else local fvkeep "`fvkeep' `u'"
		}
		local varlist "`fvkeep'"
	}
	foreach t of local varlist {
		if strpos("`t'", "#") {
			di as error "`t': interactions with # are not supported; use the option interaction"
			exit 198
		}
		local dot = strpos("`t'", ".")
		if `dot' == 0 {
			local fvplain "`fvplain' `t'"
			continue
		}
		local pre = substr("`t'", 1, `dot' - 1)
		local v = substr("`t'", `dot' + 1, .)
		if "`pre'" == "i" local fvcat "`fvcat' `v'"
		else if "`pre'" == "c" local fvcont "`fvcont' `v'"
		else if ustrregexm("`pre'", "^ib([0-9]+)$") {
			local fvcat "`fvcat' `v'"
			local fvbase "`fvbase' `v' `=ustrregexs(1)'"
		}
		else if inlist("`pre'", "ib(first)", "ib(last)") {
			local fvcat "`fvcat' `v'"
			local fvbase "`fvbase' `v' `=substr("`pre'", 4, strlen("`pre'") - 4)'"
		}
		else {
			di as error "`t': only the prefixes i., c., ib#., ib(first). and ib(last). are allowed"
			exit 198
		}
		local fvplain "`fvplain' `v'"
	}
	local varlist : list retokenize fvplain
	local fvboth : list fvcat & fvcont
	if "`fvboth'" != "" {
		di as error "`fvboth': specified both as categorical (i.) and continuous (c.)"
		exit 198
	}
		
	//  Handle and validate user inputs
	
	//Validate model option
	validate_model , model(`model') 
		local model = r(model)
		if "`r(modelopts)'" != "" local modelopts = r(modelopts)
		
	//The Mata library: a missing, old or too new lmetapreg.mlib gave misleading errors later on
	local mplibok
	cap mata: st_local("mplibok", strofreal(metapreg_libversion() >= 20261216))
	if "`mplibok'" != "1" {
		cap mata: mata mlib index
		cap mata: st_local("mplibok", strofreal(metapreg_libversion() >= 20261216))
	}
	if "`mplibok'" != "1" {
		di as error "metapreg: the Mata functions in lmetapreg.mlib cannot be used: the library is missing, belongs to an older"
		di as error "metapreg or was built in a newer Stata. Reinstall metapreg and restart Stata."
		exit 3499
	}

	// Validate inference
	validate_inference, inference(`inference') modelopts(`modelopts') model(`model') bwd(`bwd')
		local inference = r(inference)
		local model = r(model)
		if "`r(modelopts)'" != "" local modelopts = r(modelopts)
		if "`r(nsims)'" != "" local nsims = r(nsims)
		if "`r(refsampling)'" != "" local refsampling = r(refsampling)

	//09.12.2026 Frequentist simulation: the draws are held in Stata matrices with nsims rows (mkmat), so nsims is
	//limited by the largest matrix dimension of the edition: Stata 16+ c(max_matdim) (BE/IC 800, SE 11000, MP 65534),
	//Stata 14-15 c(max_matsize) (IC 800, SE/MP 11000). rnormal() itself has no such limit (one draw per observation).
	if "`inference'" == "frequentist" {
		//c(max_matdim) does not exist in Stata 14-15 (error r(133)): there the matrices are limited by the current
		//matsize (default 400), which can be raised up to c(max_matsize)
		local nsmax
		if c(stata_version) >= 16 {
			local nsmax = c(max_matdim)
		}
		else {
			local msnow = c(matsize)
			local msmax = c(max_matsize)
			if `msnow' < `nsims' {
				cap set matsize `=min(`nsims', `msmax')'
			}
			local nsmax = c(matsize)
		}
		if "`nsmax'" != "" & "`nsmax'" != "." {
			if `nsims' > `nsmax' {
				di as txt "NOTE: nsims(`nsims') exceeds the largest matrix dimension of this Stata (`nsmax'); nsims(`nsmax') used"
				local nsims = `nsmax'
			}
		}
	}

	// Validate link
	validate_link, link(`link') inference(`inference')
	local link = r(link)
	
	// Validate level()
    if `level' < 1 local level = `level'*100
    if `level' > 99 | `level' < 10 local level = 95

    // Validate astext()
    if `astext' < 1 | `astext' > 99 local astext = 50

	//Take all other options
	local ooptions `"`options'"'
	
	// SECTION 3: Set defaults and prepare working variables
	preserve
	
	//incomplete cases: rows selected by if/in but dropped for missing values; reported under the model
	//description (variables, individuals/observations, studies affected and studies excluded entirely)
	tempvar mpifin mpex mpstx mptag
	mark `mpifin' `if' `in'
	marksample touse, strok 
	global metapreg_nmiss
	global metapreg_nmissall
	global metapreg_nmissvars
	global metapreg_nmissstud
	global metapreg_ndropstud
	global metapreg_ndropnames
	qui count if `mpifin' & !`touse'
	if r(N) {
		global metapreg_nmiss = r(N)
		qui count if `mpifin'
		global metapreg_nmissall = r(N)
		local mv
		foreach v of local varlist {
			cap confirm string variable `v'
			if _rc qui count if `mpifin' & missing(`v')
			else qui count if `mpifin' & strtrim(`v') == ""
			if r(N) local mv `"`mv' `v' `=strtrim("`: di %15.0fc r(N)'")';"'
		}
		local mv = substr(strtrim(`"`mv'"'), 1, strlen(strtrim(`"`mv'"')) - 1)
		global metapreg_nmissvars `"`mv'"'
		//studies with at least one excluded row; studies with all their rows excluded
		qui egen byte `mpex' = max(`mpifin' & !`touse'), by(`studyid')
		qui egen byte `mpstx' = max(`touse'), by(`studyid')
		qui egen byte `mptag' = tag(`studyid') if `mpifin'
		qui count if `mptag' == 1 & `mpex' == 1
		global metapreg_nmissstud = r(N)
		qui count if `mptag' == 1 & `mpstx' == 0
		global metapreg_ndropstud = r(N)
		if r(N) {
			qui levelsof `studyid' if `mptag' == 1 & `mpstx' == 0, local(dropn) clean
			global metapreg_ndropnames `"`dropn'"'
		}
		drop `mpex' `mpstx' `mptag'
	}
	drop `mpifin'
	qui drop if !`touse'
	
	//lcols(), rcols(), sortby(): variables, and with ipd computed columns newname=fn(var[, options]) - an egen
	//function over the individuals of each reporting row (study, study arm), computed below before the IPD collapse
	local mpcomp
	foreach o in lcols rcols sortby {
		local mpplain
		local mprest `"``o''"'
		while `"`mprest'"' != "" {
			gettoken mptok mprest : mprest, bind
			if `"`mptok'"' == "" continue
			if strpos(`"`mptok'"', "=") {
				if !ustrregexm(`"`mptok'"', "^([A-Za-z_][A-Za-z0-9_]*)=([A-Za-z_][A-Za-z0-9_]*)\((.+)\)$") {
					di as error `"`o'(): `mptok' is not of the form newname=function(variable)"'
					exit 198
				}
				local mpcn = ustrregexs(1)
				local mpcf = ustrregexs(2)
				local mpca = ustrregexs(3)
				if "`ipd'" == "" {
					di as error `"`o'(): computed columns (`mptok') need ipd; with aggregate data list the variables"'
					exit 198
				}
				if `: list mpcn in mpcomp' {
					local mpold `"`mpcomp_`mpcn''"'
					if `"`mpold'"' != `"`mpcf'(`mpca')"' {
						di as error `"`o'(): `mpcn' is defined twice"'
						exit 198
					}
				}
				else {
					cap confirm new variable `mpcn'
					if _rc {
						di as error `"`o'(): `mpcn' already exists; choose another name for the computed column"'
						exit 110
					}
					gettoken mpcv mpco : mpca, parse(",")
					local mpco = strtrim(substr(`"`mpco'"', 2, .))
					cap unab mpcv : `mpcv', max(1)
					if _rc {
						di as error `"`o'(): `mptok': `mpcv' is not a variable"'
						exit 111
					}
					local mpcomp "`mpcomp' `mpcn'"
					local mpcomp_`mpcn' `"`mpcf'(`mpca')"'
					local mpcompf_`mpcn' "`mpcf'"
					local mpcompv_`mpcn' "`mpcv'"
					local mpcompo_`mpcn' `"`mpco'"'
				}
				local mpplain "`mpplain' `mpcn'"
			}
			else {
				local mpcn = `"`mptok'"'
				if `: list mpcn in mpcomp' local mpplain "`mpplain' `mpcn'"
				else {
					cap unab mpcv : `mpcn'
					if _rc {
						di as error `"`o'(): variable `mptok' not found"'
						exit 111
					}
					local mpplain "`mpplain' `mpcv'"
				}
			}
		}
		local `o' = strtrim("`mpplain'")
	}
	local mpcomp = strtrim("`mpcomp'")
	
	//Factor-variable notation (parsed above), on the working copy: c. detaches the value label (continuous);
	//i. on an unlabelled numeric variable creates a value label (value -> "value"), so it is categorical as a
	//labelled variable; ib#. makes level # the base (given the lowest code; the codes are recoded to 1..k, base first)
	if `: list studyid in varlist' {
		di as error "`studyid' is the study identifier; it cannot also be a covariate"
		exit 198
	}
	global metapreg_fvcont "`fvcont'"
	global metapreg_fvnoted
	foreach v of local fvcont {
		cap confirm numeric variable `v'
		if _rc {
			di as error "c.`v': `v' is not numeric"
			exit 198
		}
		label values `v'
	}
	foreach v of local fvcat {
		cap confirm numeric variable `v'
		if _rc continue
		if "`: value label `v''" != "" continue
		cap assert `v' == round(`v') if `touse' & !missing(`v')
		if _rc {
			di as error "i.`v': `v' has non-integer values"
			exit 198
		}
		tempname fvlab
		qui levelsof `v' if `touse', local(levs)
		foreach l of local levs {
			label define `fvlab' `l' "`l'", modify
		}
		label values `v' `fvlab'
	}
	global metapreg_fvbasepos
	while "`fvbase'" != "" {
		gettoken v fvbase : fvbase
		gettoken b fvbase : fvbase
		cap confirm numeric variable `v'
		if _rc {
			di as error "ib`b'.`v': base levels of string variables are not supported; use encode"
			exit 198
		}
		qui levelsof `v' if `touse', local(levs)
		local nlevs : word count `levs'
		if "`b'" == "first" local b : word 1 of `levs'
		if "`b'" == "last" local b : word `nlevs' of `levs'
		if !`: list b in levs' {
			di as error "ib`b'.`v': `v' has no level `b'"
			exit 198
		}
		local lmin : word 1 of `levs'
		//natural order in the tables: the base is coded first for the fit; metapreg_show moves its row back to
		//position p among the k levels (fv_natorder)
		local bpos : list posof "`b'" in levs
		if `bpos' > 1 global metapreg_fvbasepos "$metapreg_fvbasepos `v' `bpos' `nlevs'"
		if `b' != `lmin' {
			//on a copy of the value label (it may be shared with other variables)
			local vl : value label `v'
			local blab : label (`v') `b'
			tempname fvb
			if "`vl'" != "" label copy `vl' `fvb', replace
			else label define `fvb' `b' "`b'"
			local newcode = `lmin' - 1
			qui replace `v' = `newcode' if `v' == `b'
			label define `fvb' `newcode' `"`blab'"', modify
			label values `v' `fvb'
		}
	}
	
	//Check for reserved variable names
	//Value labels: the program reads a variable's value label by the variable's name (label list `var');
	//a labelled numeric variable whose value label has another name gets a copy named as the variable (working copy)
	foreach v of varlist `varlist' `by' `studyid' {
		cap confirm numeric variable `v'
		if _rc continue
		local vl : value label `v'
		if "`vl'" != "" & "`vl'" != "`v'" {
			label copy `vl' `v', replace
			label values `v' `v'
		}
	}
	
	qui ds
	local vlist = r(varlist)
	foreach v of local vlist {
		if "`v'" == "mu" {
			di in re "mu is a reserved variable name; drop or rename mu"
			exit 198
		}
	}
	
	qui {		
		cap gen mu = 1
		cap gen _ESAMPLE = 0
		cap drop _WT
		gen _WT = .		
	}
	
	 // Validate studyid
    if "`studyid'" == "" {
        di as error "The study identifier must be specified with studyid(varname)"
        exit 198
    }
	
	// Initialize global for by() loop index
	if _by() {
		global by_index_ = _byindex()
		if "`graph'" == "" & "$by_index_" == "1" {
			cap graph drop _all
		}
	}
	else {
		global by_index_ 
	}
	
	//IPD: individual patient data (beta)
	//Summary weights: aggregate data -> every row (arm/study) weight 1, as in the Bayesian summaries (the fit does the weighting);
	//IPD -> patients within a study, studies equal
	global metapreg_ipdw
	global metapreg_ipdrows
	//margins weights: IPD rows collapsed to covariate patterns -> average over the patients (Total)
	global metapreg_mwt
	//comparative, several rows per study arm: conditional study rows (variables _MPC_*) from a fixed-study fit
	global metapreg_cond
	global metapreg_degenobs
	global metapreg_armnoted
	global metapreg_catdrop
	//IPD: number of individuals before the collapse, covariates split into within/between (model description)
	global metapreg_ipdn
	if "$metapreg_splitvars" != "" & "`ipd'" == "" {
		di as error "split() requires ipd"
		exit 198
	}
	global metapreg_ipdsplit
	global metapreg_ipdcatsplit
	global metapreg_ipdbetween
	global metapreg_standardize "`standardize'"
	global metapreg_nohc "`hcentre'"
	global metapreg_bxfrom
	global metapreg_bxto
	global metapreg_stdrows
	global metapreg_ipdcollapsed
	cap mat drop metapreg_ipdP
	if "`ipd'" != "" {
		//comparative: rows are study arms (2 per study), weighted 1 as aggregate comparative data
		gettoken ipddes : design, parse(",")
		if strtrim(`"`ipddes'"') != "comparative" global metapreg_ipdw 1
		ipd_check `varlist', studyid(`studyid') by(`by') model(`model') inference(`inference') design(`design') link(`link') rslope(`rslope') `split'
			local ipdmode "`r(mode)'"
			local ipdcat "`r(catvars)'"
			local ipdcatpat "`r(catpat)'"
			local ipdcontstudy "`r(contstudy)'"
			local ipdcontpat "`r(contpat)'"
		
		//computed columns (lcols/rcols/sortby newname=fn(var)): on the individuals of each reporting row - per study
		//and covariate pattern (route 1, rows as aggregate data); per study arm (comparative) or per study and level of
		//the grouping covariate (general) on the patient-level route. Constant within the row, so kept by the collapse.
		if "`mpcomp'" != "" {
			gettoken mpy mpcov : varlist
			if "`ipdmode'" == "collapse" local mpcells "`studyid' `by' `mpcov'"
			else if strtrim(`"`ipddes'"') == "comparative" local mpcells "`studyid' `by' `: word 1 of `mpcov''"
			else {
				local mpg
				if "`by'" == "" & "`subgroup'" == "" {
					foreach v of local mpcov {
						if "`mpg'" == "" & `: list v in ipdcat' local mpg "`v'"
					}
				}
				local mpcells "`studyid' `by' `mpg'"
			}
			local mpcells : list uniq mpcells
			foreach c of local mpcomp {
				local mpco `"`mpcompo_`c''"'
				cap noi egen `c' = `mpcompf_`c''(`mpcompv_`c''), by(`mpcells') `mpco'
				if _rc {
					di as error `"computed column `c' = `mpcomp_`c'': not a valid egen function and variable"'
					exit _rc
				}
				label var `c' "`c'"
				if inlist("`mpcompf_`c''", "count", "total", "sum") format `c' %9.0f
				else format `c' %9.`dp'f
			}
		}
		local mpkeep "`lcols' `rcols' `sortby'"
		local mpkeep : list uniq mpkeep
		
		global metapreg_ipdn = _N
		if "`ipdmode'" == "collapse" {
			//collapsed to Events/Total per study (and covariate pattern): same likelihood (explained in the help file)
			global metapreg_ipdcollapsed 1
			ipd_collapse `varlist', studyid(`studyid') by(`by') catvars(`ipdcat') keep(`mpkeep')
			local varlist "`r(varlist)'"
			qui {
				cap gen mu = 1
				cap gen _ESAMPLE = 0
				cap gen _WT = .
			}
		}
		else {
			if "`rslope'" != "" {
				di as error "rslope() is not yet available"
				exit 198
			}
			global metapreg_ipdrows 1
			local ipdnpat = _N
			ipd_bernoulli `varlist', studyid(`studyid') by(`by') catvars(`ipdcat') contpat(`ipdcontpat') catpat(`ipdcatpat') `split' `collapse' keep(`mpkeep')
			local varlist "`r(varlist)'"
			//the collapse drops the working variables created above
			qui {
				cap gen mu = 1
				cap gen _ESAMPLE = 0
				cap gen _WT = .
			}
			//collapsed to covariate patterns (Events/Total), same likelihood as the Bernoulli model: in the help file;
			//the model description gives the number of individuals and of covariate patterns
			if "`collapse'" == "" {
				global metapreg_mwt "[aw=Total]"
				global metapreg_ipdcollapsed 1
			}
		}
	}
	else if `: word count `varlist'' < 2 {
		di as error "At least 2 variables (n N) are required"
		exit 102
	}
	
	//Parse design
	parse_design `varlist', design(`design') model(`model')
		local design = r(design)
		if "`r(cov)'" != "" local cov = r(cov)
		if "`r(baselevel)'" != "" local baselevel = r(baselevel)
		//coding of the arm in the random treatment effect: centred (default) or indicator (0/1)
		global metapreg_coding "centred"
		if "`r(coding)'" != "" global metapreg_coding = r(coding)
		//cov(commonint): no study intercepts, so a centred slope would move the control arm with the random
		//treatment effect - not a sensible model. The indicator coding is used (NOTE if centred was asked for).
		if "`cov'" == "commonint" {
			if "`r(coding)'" == "centred" di as txt "NOTE: cov(commonint) has no study intercepts; coding(centred) ignored, the random treatment effect is on the indicator (0/1)"
			global metapreg_coding "indicator"
		}
		global metapreg_zshift = cond("$metapreg_coding" == "centred", 0.5, 0)
	
	//Prior on the between-study variance(s) tausq (and sigmasq), Bayesian, not cov(unstructured):
	//  Stata 19+: default tau ~ half-normal(SD 1) (bayesmh sqrthalfnormal(0, 1) on tausq: prior on the square root);
	//  Stata < 19: default igamma(0.01, 0.01) on the variance.
	//tauprior(halfnormal [#] | halfcauchy [#] | igamma): halfnormal/halfcauchy need Stata 19 (error otherwise); # = SD or
	//scale of tau (default 1, log-odds scale); igamma = the old default in any version. Stata 19 priors run bayesmh
	//under version 19 (global metapreg_bver).
	global metapreg_varprior
	global metapreg_bver
	global metapreg_priortxt
	if "`inference'" == "bayesian" {
		if "`cov'" == "unstructured" global metapreg_priortxt "Sigma ~ inverse-Wishart(2, 3, I(2))"
		else global metapreg_priortxt "tau2 ~ igamma(0.01, 0.01)"
	}
	if `"`tauprior'"' != "" & "`inference'" != "bayesian" {
		di as error "tauprior() requires inference(bayesian)"
		exit 198
	}
	if `"`tauprior'"' != "" & "`cov'" == "unstructured" {
		di as error "tauprior() not with cov(unstructured) (inverse-Wishart prior on the covariance matrix)"
		exit 198
	}
	if "`inference'" == "bayesian" & "`cov'" != "unstructured" {
		local tpin `"`tauprior'"'
		//the square-root priors are StataNow features (Stata/SE 19.0 without StataNow rejects them, r(198)): test
		//whether this bayesmh knows them with a dry run on a two-row dataset
		local tpavail 0
		//in its own program: Stata 14 does not know "frame ... {" as the start of a block, so when it skips this if it
		//stopped at the wrong closing brace and ran the next lines ("local not found", "command frame is unrecognized")
		if c(stata_version) >= 19 {
			tauprior_check
			local tpavail = r(tpavail)
		}
		if `"`tpin'"' == "" & `tpavail' local tpin "halfnormal"
		if `"`tpin'"' != "" {
			gettoken tpdist tpscale : tpin
			local tpdist = lower("`tpdist'")
			local tpscale = strtrim("`tpscale'")
			if "`tpdist'" == "igamma" {
				if "`tpscale'" != "" {
					di as error "tauprior(igamma): no scale (igamma(0.01, 0.01) on the variance)"
					exit 198
				}
			}
			else if inlist("`tpdist'", "halfnormal", "hnormal", "hn", "halfcauchy", "hcauchy", "hc") {
				if !`tpavail' {
					di as error "tauprior(`tpdist') requires Stata 19 with the bayesmh square-root priors (sqrthalfnormal, sqrthalfcauchy; StataNow); tauprior(igamma) or no tauprior() for igamma(0.01, 0.01)"
					exit 198
				}
				if "`tpscale'" == "" local tpscale 1
				cap confirm number `tpscale'
				if _rc {
					di as error "tauprior(): the scale must be a positive number"
					exit 198
				}
				if real("`tpscale'") <= 0 {
					di as error "tauprior(): the scale must be a positive number"
					exit 198
				}
				if inlist("`tpdist'", "halfnormal", "hnormal", "hn") {
					global metapreg_varprior "sqrthalfnormal(0, `=`tpscale'^2')"
					global metapreg_priortxt "tau ~ half-normal(0, SD `tpscale')"
				}
				else {
					global metapreg_varprior "sqrthalfcauchy(0, `tpscale')"
					global metapreg_priortxt "tau ~ half-Cauchy(0, scale `tpscale')"
				}
				global metapreg_bver "version 19:"
			}
			else {
				di as error "tauprior(): halfnormal [#], halfcauchy [#] or igamma"
				exit 198
			}
		}
	}
		
	//Validate outplot
	validate_outplot, design(`design') model(`model') outplot(`outplot')
		local outplot = r(outplot)	
	
	//Create temp vars and temp matrices
	tempvar rid event nonevent total invtotal use id cid neolabel ///
			es lci uci grptotal uniq mu lpi upi obsid ///
			modeles modellci modeluci holder uniqstudyid clone clones strata numsid  ///
			or orlci oruci rr rrlci rruci rd rdlci rduci lor lorlci loruci lrr lrrlci lrruci abs abslci absuci
			
	
	if inlist("`design'", "mcbnetwork", "pcbnetwork") tempvar index byvar assignment idpair ipair
	if ("`design'" == "mpair")  					  tempvar byvar idpair ipair
	//se: always (several metrics in outplot(), or abs requested later in a replay)
	tempvar se
	
	tempname ecoout nltestRR nltestOR nltestRD mctest samtrix rawest rawesti logodds rrout orout absout logoddsi orouti ///
			rdout rdouti rrouti absouti  exactabsouti exactabsout absexact ///
			coefmat coefvar BVar WVar  omat isq2 bghet bshet lrtestp V dftestnl ptestnl lrtest matgof matic ///
			outr absoutp absoutpi hetout hetouti popabsout popabsouti poprrout poprdout poplrrout poprdouti poprrouti poplrrouti poporout ///
			poporouti poplorout poplorouti exactorouti  exactlorouti exactorout  exactlorout covmat covmati ///
			neorrout neoorout neoabsout neordout neorawest
			
	//Create placeholders for model-based estimates
	local metrics "p rr rd lrr or lor"
	local modeles
	local modellci
	local modeluci
	
	foreach metric of local metrics {
		tempvar model`metric'  model`metric'lci  model`metric'uci 
		qui {
			//double: a limit above 1.7e38 becomes missing in a float
			cap gen double `model`metric'' = .
			cap gen double `model`metric'lci' = .
			cap gen double `model`metric'uci' = .	
		}
			
		local modeles "`modeles' `model`metric''"
		local modellci "`modellci' `model`metric'lci'"
		local modeluci "`modeluci' `model`metric'uci'"
	}
	
	//Validate by variable
	if "`by'" != "" {
		validate_by `varlist', by(`by') 
			local byvar = r(byvar)
			local nlevels = r(nlevels)
			local codelevels = r(codelevels)
	}
		
	//Which statistics to use as the average on the forest plot/itable
	select_summary_stat , stat(`stat')
		local stat = r(stat)
			
	//Validate 	number of studies
	check_study_count, inference(`inference') model(`model') modelopts(`modelopts') studyid(`studyid')
		local model = r(model)
		if "`r(modelopts)'" != "" local modelopts = r(modelopts)

	//Validate input variables
	foreach var of local varlist {
		cap confirm var `var'
		if _rc!=0  {
			di in re "Variable `var' not in the dataset"
			exit _rc
		}
	}
	
	//Extract dependent variables
	extract_depvars `varlist', design(`design') by(`by') outplot(`outplot') `interaction' nonevent(`nonevent')
		local depvars = r(depvars)
		if "`r(regressors)'" != "" local regressors = r(regressors)
		if "`r(first)'" != "" local first = r(first)
		local p = r(p)
		if "`r(index)'" != "" local Index = r(index)
		if "`r(comparator)'" != "" local Comparator = r(comparator)
			
	//Comparative: both arms (levels of the first covariate) in every study (x by); zero-event arms noted
	if "`design'" == "comparative" & "`ipd'" == "" {
		//(ipd: checked on the patients in ipd_check)
		tokenize `varlist'
		check_arms, event(`1') studyid(`studyid') first(`first') by(`by')
		//aggregate data with several rows per study arm (covariate patterns): reported per study arm, as IPD
		if r(multirow) & "$metapreg_ipdrows" == "" {
			global metapreg_ipdrows 1
			global metapreg_mwt "[aw=`2']"
			di as txt _n "NOTE: several rows per study arm (covariate patterns). Results are reported per study and arm."
		}
	}
	
	//smooth is redundant in betabin, we cannot recover the individual estimates
	if (("`model'" == "hexact"  & "`design'" == "comparative") | "`model'" == "crbetabin" ) & "`smooth'" != "" {
		local smooth
		di as res "The option -smooth- is ignored. The model-based study estimates are irrecoverable."
	}
		
	// Prepare master tempfiles (for restoration later)
	tempfile master
	qui save "`master'"
	
	if strpos("`model'", "bayes") == 1 {
		tempfile metapregbayesreps
	}
	
	prepare_study_label , studyid(`studyid') neolabel(`neolabel')  label(`label')
	local leftcollabel = r(leftcollabel)

	if inlist("`design'",  "mcbnetwork", "pcbnetwork", "mpair" ) {
		longsetup `varlist', rid(`rid') assignment(`assignment') event(`event') total(`total') idpair(`idpair') `design'
		if "`design'" == "mpair" {
			qui gen `ipair' = "Response1"
			qui replace `ipair' = "Response2" if `idpair'
		}
		else {
			qui gen `ipair' = "Yes"
			qui replace `ipair' = "No" if `idpair'
		}

		qui gen `nonevent' = `total' - `event'
	}
	else {
		qui gen `rid' = _n
		local event: word 1 of `depvars'
		local total: word 2 of `depvars'
	}
	
	//panelize data
	if "`model'" == "cbbetabin" {
		tempvar count
		qui drop `rid' mu
		longsetup `event' `nonevent', rid(`rid') idpair(mu) panelize event(`count')
		qui replace `event' = `count'
		qui drop `count'
	}
	
	//Build regression equation
	buildregexpr `varlist', `interaction' `alphasort' `design' ipair(`ipair') comparator(`Comparator') `baselevel'  studyid(`studyid') model(`model') inference(`inference')
		if "`r(catreg)'" != "" local catreg = r(catreg)
		if "`r(contreg)'" != "" local contreg = r(contreg)
		local pcont = r(pcont)
		if "`r(basecode)'" != "" local basecode = r(basecode)
		local regexpression = r(regexpression)
		if "`model'" == "cbbetabin" local regexpression2 = r(regexpression2)
		if "`r(varx)'" != "" local varx = r(varx)
		if "`r(typevarx)'" != "" local typevarx = r(typevarx)
		if "`r(varxlabs)'" != "" local varxlabs = r(varxlabs)
		if "`r(continuous)'" != "" local continuous = r(continuous)
			
	/*Model represenations*/
	build_nu , design(`design') model(`model') ///
		first(`first') index(`Index') comparator(`Comparator') ///
		`interaction' regressors(`regressors') p(`p')
		local nu = r(nu)

	//Update categorical variables
	if (strtrim("`catreg'") != "" | "`typevarx'" =="i" | inlist("`design'","comparative", "mcbnetwork", "pcbnetwork"))  {
		update_catregs , catreg(`catreg') design(`design') varx(`varx') comparator(`Comparator') index(`Index')
		if "`r(catregs)'" != "" local catregs = r(catregs)
	}
			
	qui gen `use' = .
	
	//Replace population-averaged estimates with Conditional/exact estimates if model has issues e.g complete seperation etc
	if "`stratify'" != "" & `p' < 1  {
		local enhance "enhance"		
	}
	
	*Loop should begin here
	if "`stratify'" == "" {
		local nlevels = 0
		local icode = 0
	}
	
	//Stratification logic
	strata_logic , design(`design') `stratify' by(`by') nlevels(`nlevels') `summaryonly'
		if "`r(stratify)'" != "" local stratify = r(stratify)
		if "`r(wt)'" != "" local wt = r(wt)
		local wtforce "`r(wt)'"
	
	local i = 1
	local byrownames 
	local bybirownames
	
	
	//columns of hetout (as built in preg): tau2 & sigma2 (+ rho) & I2 split; tau2 & I2; tau2 only.
	//cov(commonslope): one variance component (sigma2 = 0 by assumption), as the general design
	if "`cov'" == "unstructured" {
		local hetdim 8
	}
	else if "`design'" == "abnetwork" | inlist("`cov'", "independent", "commonint", "freeint") {
		local hetdim 7
	}
	else if (`p' == 0) & strpos("`model'", "random") & !inlist("`design'", "pcbnetwork", "mcbnetwork") {
		local hetdim 5
	}
	else {
		local hetdim 4
	}
	
	cap confirm string variable `studyid'
	if _rc == 0 {
		my_ncod `numsid', oldvar(`studyid')
		drop `studyid'
		rename `numsid' `studyid'
	}
	
	if strpos("`outplot'", "r") != 0 & "`design'" == "abnetwork" & "`aliasdesign'" == "" {
		local smooth
	}
	
	//Smooth estimates and all metrics computed always (shown only on request), so that replay can show them
	//without refitting. Not for IPD (cost) and where smooth does not apply.
	local smoothshow "`smooth'"
	local smoothok "`smooth'"
	local outplotall "`outplot'"
	local predok "`prediction'"
	if "`ipd'" == "" & "$metapreg_ipdrows" == "" {
		if !inlist("`design'", "general", "abnetwork") & "`model'" != "hexact" local outplotall "abs rr rd lrr or lor"
		//paired designs: no abs plot
		if inlist("`design'", "mcbnetwork", "pcbnetwork", "mpair") local outplotall : list outplotall - abs
		if !(("`model'" == "hexact" & "`design'" == "comparative") | "`model'" == "crbetabin" | ("`design'" == "abnetwork" & strpos("`outplot'", "r"))) {
			local smooth "smooth"
			local smoothok "smooth"
		}
	}
	
	//Should run atleast once
	while `i' < `=`nlevels' + 2' {
		local modeli = "`model'"
		local modeloptsi = `"`modelopts'"'
		local smoothi = "`smooth'"
		local getmodel
		local optimizedi = 0
		local computewti = "computewt"
		local ilab
	
		//don't run last loop if stratify
		if (`i' > `nlevels') & ("`stratify'" != "") & ("`design'" == "comparative" | "`design'" == "mpair") {
			local overall "nooverall"
			continue, break
		}
		
		*Stratify except the last loop for the overall
		if (`i' < `=`nlevels' + 1') & ("`stratify'" != "") {
			local icode : word `i' of  `codelevels'
			local strataif `"if `by' == `icode'"'
			local ilab:label `by' `icode'
			local stratalab `":`by' = `ilab'"'
			local ilab = ustrregexra("`ilab'", " ", "_")
			local byrownames = "`byrownames' `by':`ilab'"
			local byrowname = "`by'|`ilab'"
			
		}
		else {
			//Skip if overall not needed
			if "`overall'" != "" & (`i' > `=`nlevels'+1')  & ("`stratify'" != "" | "`design'" == "comparative" | "`design'" == "mpair" )   {
				continue, break
			}
			//Don't 1.smoothen after last loop if stratify 2.compute weights
			if (`i' > `nlevels') & ("`stratify'" != "") {
				local smoothi
				local computewti
			}
			
			//Nullify if
			local strataif 
			local stratalab ": all strata"
			if "`stratify'" != "" {
				local byrownames = "`byrownames' Overall"
				local byrowname = "All_strata"				
			}		
		}
		
		//checking study and observation counts and validate them for design/model compatibility
		check_stratum_count, design(`design') studyid(`studyid') `stratify' i(`i') nlevels(`nlevels') by(`by') icode(`icode') model(`model') modelopts(`modelopts') inference(`inference')
			local Nobs = r(Nobs)
			local Nuniq = r(Nuniq)
			local modeli = r(modeli)
			if "`r(modeloptsi)'" != "" local modeloptsi = r(modeloptsi)

		//Extract summary CI method
		resolve_scimethod , model(`modeli') inference(`inference') cimethod(`cimethod')
		local scimethod = r(scimethod)
				
		if "`stratify'" != "" {
			di as res _n "*********************************** Model for `stratalab' ***************************************" 
		}
		else if "`header'" == "" {
			di as res _n "**************************************************************************" 
		}
		
		//Run model if more than 1 study
		if (`Nobs' > 1) {
			if "`inference'" == "bayesian" {
				//one set of MCMC files per Stata session: two sessions with the same bwd() wrote the same file at the same
				//time -> ".dta file corrupt" and every Bayesian fit failed (Stata 19 and 18 side by side, 03.12)
				if "$mpsessionid" == "" global mpsessionid = string(clock("`c(current_date)' `c(current_time)'", "DMYhms")/1000, "%12.0f")
				local bayesreps = "`bwd'/metapreg_bayesreps_$mpsessionid"
				local bayesest = "`bwd'/metapreg_bayesest_$mpsessionid"
			}
			
			//Fit the model
			preg `event' `nonevent' `total' `strataif', rid(`rid') sid(`studyid') studyid(`studyid') use(`use') regexpression(`regexpression') regexpression2(`regexpression2') nu(`nu')  ///
				regressors(`regressors')  catreg(`catreg') contreg(`contreg') level(`level') varx(`varx') typevarx(`typevarx')  /// 
				`progress' model(`modeli') modelopts(`modeloptsi') `mc' `interaction' `design' aliasdesign(`aliasdesign') by(`by') `stratify' baselevel(`basecode') ///
				comparator(`Comparator') scimethod(`scimethod') `gof' nsims(`nsims') link(`link') bayesrepsfilename(`metapregbayesreps') ///
				modeles(`modeles')  modellci(`modellci') modeluci(`modeluci') ///
				outplot(`outplotall') `smoothi' cov(`cov') `computewti' ///
				inference(`inference') refsampling(`refsampling') stat(`stat') bayesreps(`bayesreps') bayesest(`bayesest') at(`at') `prediction'
			
			//Collect the matrices
			mat `rawesti' = r(rawest)
						
			local getmodeli = r(model) //Returned model
			if "`getmodeli'" != "crbetabin" mat `popabsouti' = r(popabsout)
			else mat `popabsouti' = J(1, 11, .)    //crbetabin: no population-averaged estimates
			mat `exactabsouti' = r(exactabsout)
			local mdf = r(mdf) //mdf = 0 if saturated
			local rrsuccess = r(rrsuccess)
			
			if (strtrim("`catreg'") != "" | "`typevarx'" == "i" | "$metapreg_atcontrast" != "") & `rrsuccess' {
				if "`getmodeli'" == "hexact" {
					mat `exactorouti' = r(exactorout)
					mat `exactlorouti' = r(exactlorout)	
				}
				else {
					mat `rrouti' = r(rrout)
					mat `rdouti' = r(rdout)
					mat `orouti' = r(orout)
					
					if "`getmodeli'" != "crbetabin" {
						//(at() only: the simulated contrasts may be missing if the simulations failed)
						foreach m in rr rd lrr or lor {
							cap mat `pop`m'outi' = r(pop`m'out)
							if _rc {
								mat `pop`m'outi' = J(rowsof(`rrouti'), 6, .)
								mat rownames `pop`m'outi' = `: rowfullnames `rrouti''
							}
						}
					}
					local inltest = r(inltest)
					if "`inltest'" == "yes" & "`stratify'" == "" {
						mat `nltestRR' = r(nltestRR) 
						mat `nltestRD' = r(nltestRD)
						mat `nltestOR' = r(nltestOR) 
					}
				}
				local ratios
			}
			else {
				local ratios "noratios"
			}
			mat `absouti' = r(absout)
			mat `absoutpi' = r(absoutp)
			if strpos("`modeli'", "random") !=0 | strpos("`modeli'", "betabin") != 0 { 
				mat `hetouti' = r(hetout)
				mat `covmati' = r(covmat)
			}
			else {
				mat `hetouti' = J(1, `hetdim', .)
				mat `covmati' = J(1, 3, .)
			}			
		}
		else {
			*if 1 study or exact inference
			mat `rawesti' = J(1, 9, .)
			mat `popabsouti' = J(1, 11, .)
			mat `exactabsouti' = J(1, 11, .)
			mat `absouti' = J(1, 9, .)
			mat `hetouti' = J(1, `hetdim', .)
			mat `covmati' = J(1, 3, .)			
			mat `rrouti' = J(1, 6, 1)
			mat `rdouti' = J(1, 6, 0)
			mat `orouti' = J(1, 6, 1)
			mat `poprrouti' = J(1, 6, 1)
			mat `poprdouti' = J(1, 6, 0)
			mat `poplrrouti' = J(1, 6, 0)
			mat `poporouti' = J(1, 6, 1)
			mat `poplorouti' = J(1, 6, 0)
			mat `exactorouti' = J(1, 4, .)
			mat `exactlorouti' = J(1, 4, .)
			
			mat rownames `rawesti' = Overall
			mat rownames `popabsouti' = Overall
			mat rownames `exactabsouti' = Overall
			mat rownames `absouti' = Overall
			mat rownames `hetouti' = Overall
			mat rownames `covmati' = Overall
			mat rownames `rrouti' = Overall
			mat rownames `poprrouti' = Overall
			mat rownames `rdouti' = Overall
			mat rownames `poprdouti' = Overall
			mat rownames `poplrrouti' = Overall
			mat rownames `orouti' = Overall
			mat rownames `poporouti' = Overall
			mat rownames `poplorouti' = Overall
			mat rownames `exactlorouti' = Overall
			mat rownames `exactorouti' = Overall
			
			qui replace `use' = 1 `strataif'
			local getmodeli = "none" //Returned model
		}
		
		if ("`stratify'" != "") {
			mat rownames `hetouti' = `byrowname'
			mat roweq `absouti' = `byrowname'
			mat roweq `popabsouti' = `byrowname'
			mat roweq `exactabsouti' = `byrowname'
			mat roweq `rawesti' = `byrowname'
			mat roweq `covmati' = `byrowname'
			
			if "`ratios'" == "" {
				if "`model'" == "hexact" {
					mat roweq `exactorouti' = `byrowname'
					mat roweq `exactlorouti' = `byrowname'
				}
				else {
					mat roweq `rrouti' = `byrowname'
					mat roweq `poprrouti' = `byrowname'
					mat roweq `rdouti' = `byrowname'
					mat roweq `poprdouti' = `byrowname'
					mat roweq `poplrrouti' = `byrowname'
					mat roweq `orouti' = `byrowname'
					mat roweq `poporouti' = `byrowname'
					mat roweq `poplorouti' = `byrowname'
				}
			}
		}

		*Stack up the matrices
		if `i' == 1 {
			mat `absout' =	`absouti'
			if "`ratios'" == "" {
				if "`model'" != "hexact" {
					mat `rdout' =	`rdouti'
					mat `rrout' =	`rrouti'
					mat `orout' =	`orouti'
					
					if "`model'" != "crbetabin" {
						mat `poprdout' = `poprdouti'
						mat `poprrout' = `poprrouti'
						mat `poplrrout' = `poplrrouti'
						mat `poporout' = `poporouti'
						mat `poplorout' = `poplorouti'
					}
				}
				else {
					mat `exactorout' = `exactorouti'
					mat `exactlorout' = `exactlorouti'
				}
			}			
			mat `rawest' = `rawesti'
			mat `popabsout' = `popabsouti'
			mat `exactabsout' = `exactabsouti'
			mat `absoutp' = `absoutpi'
			mat `hetout' = `hetouti'
			mat `covmat' = `covmati'
		}
		else {
			mat `absout' = `absout' \ `absouti'
			mat `popabsout' = `popabsout' \ `popabsouti'
			mat `exactabsout' = `exactabsout' \ `exactabsouti'
			
			if "`ratios'" == "" {
				if "`model'" != "hexact" {
					mat `rdout' = `rdout' \ `rdouti'
					mat `rrout' = `rrout' \ `rrouti'
					mat `orout' = `orout' \ `orouti'
					
					if "`model'" != "crbetabin" {
						mat `poprdout' = `poprdout' \ `poprdouti'
						mat `poprrout' = `poprrout' \ `poprrouti'
						mat `poplrrout' = `poplrrout' \ `poplrrouti'
						mat `poporout' = `poporout' \ `poporouti'
						mat `poplorout' = `poplorout' \ `poplorouti'
					}
				}
				else {
					mat `exactorout' = `exactorout' \ `exactorouti'
					mat `exactlorout' = `exactlorout' \ `exactlorouti'
				}
			}
			mat `rawest' = `rawest' \ `rawesti'
			mat `hetout' = `hetout' \ `hetouti'
			mat `covmat' = `covmat' \ `covmati'
		}
		
		//Print model representation
		if "`header'" == "" print_model_description `depvars' , ///
			design(`design') model(`model') getmodeli(`getmodeli') link(`link') nu(`nu') studyid(`studyid') ///
			cov(`cov') first(`first') i(`i') catregs(`catregs') varx(`varx') ///
			typevarx(`typevarx') basecode(`basecode') nobs(`Nobs') nuniq(`Nuniq')
		
		if `Nobs' > 1 & "`model'" != "hexact" {
			//Extract and Print GOF
			extract_gof_stats , inference(`inference') matgof(`matgof') dp(`dp') `gof'
			mat `matgof' = r(matgof)
			cap mat `matic' = r(ic)
			
			//IPD, covariates split into within/between: within and between effects, test within = between
			if "`ipd'" != "" & strtrim("$metapreg_ipdsplit $metapreg_ipdcatsplit") != "" & "`inference'" != "bayesian" {
				cap noi ipd_ecotable, matrix(`ecoout') level(`level')
			}

			//Show the link to replay the model estimation results
			show_replay_link , `stratify' ilab(`ilab') i(`i') nlevels(`nlevels') 

			//Fit reduced models
			if ((`p' > 0 & "`design'" != "abnetwork") | (`p' > 1 & "`design'" == "abnetwork") | ("`interaction'" != "" & inlist("`design'", "pcbnetwork", "mcbnetwork")) ) & "`mc'" != "" {
				if "`inference'" == "bayesian" local bayesnullest = "`bwd'/metapreg_bayesnullest_$mpsessionid"
				
				//Get the command, necessary for frequentist models 
				if "`inference'" != "bayesian" {
					qui capture estimates restore metapreg_modest
					if _rc == 0 local command0 = e(cmd) 
				}
				
				//Bayesian: continuous covariates centred as for the full model (same means), restored after
				local mcbcent
				if "`inference'" == "bayesian" {
					foreach c of global metapreg_bcentered {
						cap confirm numeric variable `c'
						if _rc continue
						tempvar mcbcopy_`c'
						qui gen double `mcbcopy_`c'' = `c'
						qui recast double `c'
						qui replace `c' = `c' - ${metapreg_bcmean_`c'}
						local mcbcent "`mcbcent' `c'"
					}
				}
				cap mat drop metapreg_mctest
				capture noisily mcpreg `event' `nonevent' `total' `strataif', rid(`rid') sid(`studyid') studyid(`studyid') use(`use') regexpression(`regexpression') nu(`nu')  ///
					regressors(`regressors') level(`level') varx(`varx') typevarx(`typevarx')  `progress' /// 
					model(`modeli') modelopts(`modeloptsi') command0(`command0')  `interaction' `design' by(`by') `stratify' baselevel(`basecode') ///
					comparator(`Comparator')  link(`link')   ///
					 cov(`cov') inference(`inference') refsampling(`refsampling') bayesest(`bayesnullest')
										 
				local mcrc = _rc
				foreach c of local mcbcent {
					qui replace `c' = `mcbcopy_`c''
					drop `mcbcopy_`c''
				}
				//named copy made by mcpreg (r() alone gave a 1x1 missing matrix when it was not returned)
				cap confirm matrix metapreg_mctest
				if `mcrc' == 0 & _rc == 0 {
					mat `mctest' = metapreg_mctest
					mat drop metapreg_mctest
				}
				else {
					noi di as error "NOTE: model comparison (mc) failed (rc = `mcrc'`=cond(`mcrc' == 0, ", no comparison matrix", "")'); no mc table"
				}
			}
		}
		local ++i
	}
	*End of loop
	
	cap drop  `numsid'	
	qui keep if mu == 1  //for cbbetabin
	
	//Format output matrices
	if "`model'" != "hexact" {
		format_outmatrices , hetout(`hetout') scimethod(`scimethod') `stratify' ///
			i(`i') p(`p') model(`model') inference(`inference') design(`design') ///
			rawest(`rawest') absout(`absout') rrout(`rrout') rdout(`rdout') orout(`orout') ///
			`ratios' cov(`cov')
		
		mat `neorawest' = r(rawest)
		mat `neoabsout' = r(absout)
		if "`ratios'" == "" {
			mat `neorrout' = r(rrout)
			mat `neordout' = r(rdout)
			mat `neoorout' = r(orout)
		}
	}

	//Results state (data, matrices, settings): shown now by metapreg_show, and available to replay later
	local smooth "`smoothshow'"
	
	local mpanalysis "model p inference cov typevarx catreg continuous nsims inltest level modeles modellci modeluci event nonevent total studyid rid use neolabel by first design regressors link id cid es se lci uci grptotal aliasdesign ipair idpair assignment pcont depvars stratify enhance stat varx varxlabs scimethod mc interaction Comparator regexpression nu leftcollabel wtforce smoothok predok outplotall"
	
	local mpdisplay "het betweenpct sumtable dp power prediction itable graph sortby lcols rcols smooth outplot logscale subgroup summaryonly overall download wt fplot catpplot coptions foptions ciopts ooptions diamopts olineopts pointopts boxopts subline xline ovline texts astext xlabel pxlabel rxlabel sumstat cimethod box stats double xtick graphsave"
	
	local mproles "ecoout popabsout neoabsout neorawest hetout neordout poprdout nltestRD neorrout poprrout nltestRR neoorout poporout nltestOR exactabsout exactorout rrout rdout poplrrout orout poplorout absout absoutp mctest rawest matgof covmat"
	//default file: one per Stata session (two sessions at once must not share it); the id is not a metapreg_*
	//global, so it is not stored in (or restored from) a state file
	if "$mpsessionid" == "" global mpsessionid = string(clock("`c(current_date)' `c(current_time)'", "DMYhms")/1000, "%12.0f")
	local mpstate `"`saving'"'
	if `"`mpstate'"' == "" local mpstate "`c(tmpdir)'/metapreg_last_$mpsessionid"
	local mpstate = ustrregexra(`"`mpstate'"', "\.(dta|mpr)$", "")
	local mpsaverc 1
	cap qui save `"`mpstate'.dta"', replace
	if _rc == 0 cap mata: metapreg_statesave(`"`mpstate'.mpr"', "`mpanalysis' `mpdisplay'", "`mproles'")
	if _rc local mpsaverc 1
	local mpalt 0
	if "`mpsaverc'" != "0" {
		//file in use or not writable (e.g. still locked by an earlier run): show the results from a new file in
		//tmpdir (a fresh name each time: a locked name cannot be reused); replay of this run from that file only
		di as txt `"NOTE: the results could not be saved to `mpstate' (.dta/.mpr): file in use or not writable;"'
		di as txt "      replay is not available for this run (restarting Stata releases a locked file)"
		global mpaltn = cond("$mpaltn" == "", 1, $mpaltn + 1)
		local mpstate "`c(tmpdir)'/metapreg_alt_${mpsessionid}_$mpaltn"
		local mpalt 1
		local mpsaverc 1
		cap qui save `"`mpstate'.dta"', replace
		if _rc == 0 cap mata: metapreg_statesave(`"`mpstate'.mpr"', "`mpanalysis' `mpdisplay'", "`mproles'")
		if _rc | "`mpsaverc'" != "0" {
			di as error `"the results could not be written to `c(tmpdir)' either; check that this folder is writable"'
			restore
			exit 603
		}
	}
	metapreg_show, state(`"`mpstate'"')
	if `mpalt' {
		cap erase `"`mpstate'.dta"'
		cap erase `"`mpstate'.mpr"'
	}
	
	restore
	
	//Prompt user to delete the saved datasets
	if "`inference'" == "bayesian" {
		cap erase "`bayesreps'.dta"
		cap erase "`bayesreps'.ster"
		di _n
		di _n
		di _n
		di _n
		di as re "{pmore}| The bayesian estimation commands saved a dataset {p_end}" 
		di 		 "{pmore}| `bayesest'.dta {p_end}" 
		di as re "{pmore}| containing the MCMC samples of the parameters to the disk.{p_end}" 		
		di as re "{pmore}| It is your responsibility to erase the dataset {p_end}" 
		di as re "{pmore}| after it is no longer needed.{p_end}"
		//{p_end}: without it the paragraph stays open and the following output runs into it
		di 		`"{pmore}{stata "erase `bayesest'.dta":Click to erase the dataset}{p_end}"'
	}
end
**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: takes noheader and nohet out of the remaining options (locals header, het, options of the caller)
cap program drop mp_tabopts
program define mp_tabopts
	syntax [, noHEAder noHET *]
	c_local header `header'
	c_local het `het'
	c_local options `"`options'"'
end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: sumtable() as a clean list of words; an unknown word is an error (local sumtable of the caller)
*abs rd rr lrr or lor = conditional and population-averaged; con<m> = conditional only; pop<m> = population-averaged only
cap program drop mp_sumtable
program define mp_sumtable
	args s
	local s = subinstr(`"`s'"', char(34), " ", .)
	local s = subinstr("`s'", ",", " ", .)
	local s = subinstr("`s'", "|", " ", .)
	local s = lower("`s'")
	local known "none all logit"
	foreach m in abs rd rr lrr or lor {
		local known "`known' `m' con`m' pop`m'"
	}
	local s : list uniq s
	local bad : list s - known
	if "`bad'" != "" {
		di as error "sumtable(): `bad' not allowed"
		di as error "use none, all, logit, or abs rd rr lrr or lor (both summaries);"
		di as error "with the prefix con: conditional only (e.g. conrr); with the prefix pop: population-averaged only (e.g. poprr)"
		exit 198
	}
	//none together with other words: the tables asked for are shown
	if `: word count `s'' > 1 {
		local no "none"
		local s : list s - no
	}
	c_local sumtable "`s'"
end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: exact odds ratio from exlogistic, model(hexact, exlogistic [memory(#)]); 1x4: estimate, SE, lower, upper
*An error of exlogistic (e.g. r(459): more combinations than a double can count, about 1e308) is kept in metapreg_hexrc and shown with the table
cap program drop mp_exlogistic
program define mp_exlogistic
	syntax , event(varname) total(varname) x(varname) touse(varname) or(name) lor(name) [group(varname) level(real 95)]
	tempname ci b c
	mat `or' = J(1, 4, .)
	mat `lor' = J(1, 4, .)
	local grp
	if "`group'" != "" local grp "group(`group')"
	cap exlogistic `event' `x' if `touse', binomial(`total') `grp' level(`level') $metapreg_hexmem
	if _rc {
		global metapreg_hexrc = _rc
		exit
	}
	mat `ci' = e(ci)
	estat se, coef
	mat `b' = r(estimates)
	estat se
	mat `c' = r(estimates)
	mat `lor' = (`b'[1, 1], `b'[2, 1], `ci'[1, 1], `ci'[2, 1])
	local lo = cond(`ci'[1, 1] >= ., 0, exp(`ci'[1, 1]))
	mat `or' = (`c'[1, 1], `c'[2, 1], `lo', exp(`ci'[2, 1]))
end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: conditional summary ratios (RR, OR) on the log scale, for sumtable(lrr lor)
*frequentist: log estimate, and the SE, statistic and p-value of the ratio table (already those of the log ratio)
*Bayesian: median and equal-tailed limits only (the log of the posterior mean, SD or HPD limits of the ratio is not
*the posterior mean, SD or HPD limits of the log ratio)
cap program drop mp_logcond
program define mp_logcond
	syntax , from(name) to(name) [full(name) bayesian]
	tempname T
	if "`bayesian'" != "" {
		mat `T' = `full'[1..., 4..6]
		mat colnames `T' = Median eti_Lower eti_Upper
		forvalues r = 1(1)`=rowsof(`T')' {
			forvalues c = 1(1)3 {
				mat `T'[`r', `c'] = ln(`T'[`r', `c'])
			}
		}
	}
	else {
		mat `T' = `from'
		tempname e l u
		forvalues r = 1(1)`=rowsof(`T')' {
			scalar `e' = ln(`T'[`r', 1])
			scalar `l' = ln(`T'[`r', 5])
			scalar `u' = ln(`T'[`r', 6])
			//a limit of the ratio too large or too small to store: the log limits are symmetric
			if `u' == . & `l' != . & `e' != . scalar `u' = 2*`e' - `l'
			if `l' == . & `u' != . & `e' != . scalar `l' = 2*`e' - `u'
			mat `T'[`r', 1] = `e'
			mat `T'[`r', 5] = `l'
			mat `T'[`r', 6] = `u'
		}
	}
	mat `to' = `T'
end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Tables and plots from a results state (saved by metapreg after the fit). Called by metapreg, and by
*  metapreg, replay [using(filename)] [display options]
*to show other tables/plots (outplot, sumtable, smooth, prediction, labels, columns, ...) without refitting.
*Replay uses the display options given (defaults otherwise), and the model, data and simulations of the state.
**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
cap program drop fv_natorder
program define fv_natorder
	//ib#.var: in a block of rows with equation var and all k levels, the first row (the base, coded first for the fit)
	//goes back to its position p in the natural order; blocks with another number of rows (contrasts) are already in order
	args M
	cap confirm matrix `M'
	if _rc exit
	local info "$metapreg_fvbasepos"
	while "`info'" != "" {
		gettoken v info : info
		gettoken p info : info
		gettoken k info : info
		local R = rowsof(`M')
		local eqs : roweq `M'
		local start 0
		local n 0
		forvalues r = 1(1)`R' {
			local e : word `r' of `eqs'
			if "`e'" == "`v'" {
				if `start' == 0 local start `r'
				local ++n
			}
		}
		if `start' == 0 | `n' != `k' continue
		tempname N
		local a = `start' - 1
		local b1 = `start' + 1
		local b2 = `start' + `p' - 1
		local c1 = `start' + `p'
		if `a' > 0 mat `N' = `M'[1..`a', 1...]
		mat `N' = nullmat(`N') \ `M'[`b1'..`b2', 1...]
		mat `N' = `N' \ `M'[`start', 1...]
		if `c1' <= `R' mat `N' = `N' \ `M'[`c1'..`R', 1...]
		mat `M' = `N'
		mat drop `N'
	}
end

cap program drop metapreg_show
program define metapreg_show, eclass
	version 14.1
	#delimit ;
	syntax , [STate(string) REPLAY USing(string)
		CImethod(string asis) DOWNload(string asis) DP(integer 2) POwer(integer 0)
		outplot(string) SUMTable(string asis) SUMMARYonly SUMStat(string asis)
		FOptions(string asis) COptions(string asis)
		noGRaph noFPlot CATPplot noSUBgroup noOVerall noITAble noWT
		noOVLine noSTats noBox DOUBLE AStext(integer 50)
		CIOpts(passthru) DIAMopts(passthru) OLineopts(passthru) POINTopts(passthru) BOXopts(passthru)
		RCols(string) SORtby(string) LCols(string) SUBLine TEXts(real 1.0)
		XLAbel(string asis) PXlabel(string asis) RXlabel(string asis) XLIne(passthru) XTick(passthru) graphsave(passthru) logscale
		SMooth PREDiction BETWEENpct(real 10) noHEAder noHET * ];
	#delimit cr
	
	local mpdisplay "het betweenpct sumtable dp power prediction itable graph sortby lcols rcols smooth outplot logscale subgroup summaryonly overall download wt fplot catpplot coptions foptions ciopts ooptions diamopts olineopts pointopts boxopts subline xline ovline texts astext xlabel pxlabel rxlabel sumstat cimethod box stats double xtick graphsave"
	
	if "`replay'" == "" & `"`state'"' == "" {
		di as error "metapreg, replay [using(filename)]: replay the tables and plots of an earlier run"
		exit 198
	}
	if "`replay'" != "" {
		local stem `"`using'"'
		if `"`stem'"' == "" local stem "`c(tmpdir)'/metapreg_last_$mpsessionid"
		local stem = ustrregexra(`"`stem'"', "\.(dta|mpr)$", "")
		cap confirm file `"`stem'.mpr"'
		if _rc == 0 cap confirm file `"`stem'.dta"'
		if _rc {
			di as error `"No saved metapreg results in `stem' (.dta/.mpr); run metapreg first, or give using()"'
			if `"`using'"' == "" di as error "(replay without using() finds the last run of this Stata session; use saving() to keep a run)"
			exit 601
		}
		local ooptions `"`options'"'
		local skip "`mpdisplay'"
		preserve
	}
	else {
		local stem `"`state'"'
		local skip
	}
	
	qui use `"`stem'.dta"', clear
	//temporary variables of the run: renamed so that they cannot clash with the temporary variables of this call
	cap ds __*
	if _rc == 0 {
		foreach v of varlist `r(varlist)' {
			rename `v' _mpv`v'
		}
	}
	mata: metapreg_stateload(`"`stem'.mpr"', "`skip'")
	mp_sumtable `"`sumtable'"'
	//ib#.: rows of the levels back in natural order (the base was coded first for the fit)
	if "$metapreg_fvbasepos" != "" {
		foreach role in ecoout popabsout neoabsout neorawest hetout neordout poprdout neorrout poprrout neoorout poporout exactabsout exactorout rrout rdout poplrrout orout poplorout absout absoutp rawest {
			if "``role''" != "" fv_natorder ``role''
		}
	}
	
	if "`replay'" != "" {
		di as txt _n `"Replay of the saved results (`stem'): tables and plots only, no refit"'
		validate_outplot, design(`design') model(`model') outplot(`outplot')
		local outplot = r(outplot)
		if "`wtforce'" != "" local wt "`wtforce'"
		if "`smooth'" != "" & "`smoothok'" == "" {
			di as txt "NOTE: smooth estimates were not computed in this run (model, design or IPD); option smooth ignored"
			local smooth
		}
		if "`prediction'" != "" & "`inference'" == "bayesian" & "`predok'" == "" {
			di as txt "NOTE: Bayesian prediction needs the option prediction in the fit; rerun with prediction"
			local prediction
		}
		if `astext' < 1 | `astext' > 99 local astext = 50
		foreach o in lcols rcols sortby {
			if strpos(`"``o''"', "=") {
				di as error "`o'(): computed columns (newname=fn(var)) are made in the fit; on replay use their names"
				exit 198
			}
			if "``o''" != "" confirm variable ``o''
		}
	}
	
	// Suppress overall if stratified & comparative
	if "`stratify'" != "" & ("`design'" == "comparative" | "`design'" == "mpair") {
		local overall "nooverall"
	}
	
	/*If cov(freeint) the conditional estimates are irrelevant. 
	Hence may not report them instead of using the average intercept in the calculations for logits, RR, RD 
	This is automatic for Bayesian estimation. Change applies to frequentist estimation where the margins
	command uses the average intercept*/
	
	
	//Comparative: the RD/RR/OR rows are the comparison (e.g. treat yes vs no) at each level/value, not a level
	//against its base -> said in the headers and a NOTE (printmat)
	global metapreg_cmpnote
	if "`design'" == "comparative" & "`varx'" != "" {
		cap qui levelsof `varx', local(vxl)
		if _rc == 0 & `: word count `vxl'' == 2 {
			local vx1 : word 1 of `vxl'
			local vx2 : word 2 of `vxl'
			local vl1 : label (`varx') `vx1'
			local vl2 : label (`varx') `vx2'
			global metapreg_cmpnote "`varx' `vl2' vs `vl1'"
			local vpcarmlabs `""`varx' = `vl1'" "`varx' = `vl2'""'
		}
	}
	
	//Print summary tables and other statistics
	print_summtables, model(`model') sumtable(`sumtable') p(`p') dp(`dp') power(`power') ///
		inference(`inference') cov(`cov') typevarx(`typevarx') catreg(`catreg') ///
		`continuous' popabsout(`popabsout') neoabsout(`neoabsout') neorawest(`neorawest') ///
		hetout(`hetout') nsims(`nsims') ///
		neordout(`neordout') poprdout(`poprdout') nltestrd(`nltestRD') ///
		neorrout(`neorrout') poprrout(`poprrout') nltestrr(`nltestRR') ///
		neoorout(`neoorout') poporout(`poporout') nltestor(`nltestOR') ///
		exactabsout(`exactabsout') exactorout(`exactorout') inltest(`inltest') `prediction' level(`level') ///
		link(`link') design(`design') `het' armlabs(`vpcarmlabs') ///
		rrout(`rrout') orout(`orout') poplrrout(`poplrrout') poplorout(`poplorout')

	
	//IPD: what the population-averaged rows of the categorical covariates are
	local poptab = "`sumtable'" == ""
	foreach t of local sumtable {
		if !inlist("`t'", "none", "logit") & substr("`t'", 1, 3) != "con" local poptab 1
	}
	if "$metapreg_stdrows" != "" & `poptab' {
		di as txt "NOTE: IPD: conditional rows = the covariate's effect for an average study, other covariates fixed (adjusted);"
		di as txt "      population-averaged rows of categorical covariates standardized (option standardize): every individual"
		di as txt "      set to the level (other covariates as observed), averaged within each study, then over the studies"
	}
	else if "$metapreg_ipdrows" != "" & "`catreg'" != "" & `poptab' {
		di as txt "NOTE: IPD: population-averaged rows of categorical covariates = the individuals with the level, as observed"
		di as txt "      (their own covariates and studies; not adjusted). Adjusted contrasts: the conditional rows"
		if "$metapreg_standardize" != "" di as txt "      (standardize: only for the general design without by(), at() or interaction)"
	}
	
	//IPD: within- and between-study effects of the split covariates (not with nohet and sumtable(none) together)
	cap confirm matrix `ecoout'
	if _rc == 0 & !("`het'" != "" & "`sumtable'" == "none") {
		ipd_ecoprint, matrix(`ecoout') betweenpct(`betweenpct') level(`level')
	}
	
	//IPD, one row per patient: report per study (general) or per study arm (comparative), as aggregate data
	if "$metapreg_ipdrows" != "" & ("`itable'" == "" | "`graph'" == "") {
		ipd_display `modeles' `modellci' `modeluci', event(`event') nonevent(`nonevent') total(`total') ///
			studyid(`studyid') rid(`rid') use(`use') neolabel(`neolabel') by(`by') first(`first') ///
			design(`design') catreg(`catreg') keepvars(`sortby' `lcols' `rcols') means(`regressors') level(`level') `smooth' ///
			link(`link') `subgroup'
	}
	
	//Save current dataset to revert to it when needed
	tempfile master
	qui save "`master'"
	
	//Show itable and graphs (categorical covariates varying within a study arm are not display groups)
	local catdropg "$metapreg_catdrop"
	local catregshow : list catreg - catdropg
	if "`itable'" == "" | "`graph'" == "" {		
		//only the options that have a value: Stata 14 accepts at most 70 options in one call
		local igopts
		foreach o in aliasdesign by first ipair idpair assignment sortby regressors coptions foptions ciopts ///
			ooptions diamopts olineopts pointopts boxopts lcols rcols xlabel pxlabel rxlabel varxlabs ///
			varx typevarx sumstat cimethod leftcollabel {
			if `"``o''"' != "" local igopts `"`igopts' `o'(``o'')"'
		}
		foreach o in p pcont power {
			if "``o''" != "0" & "``o''" != "" local igopts `"`igopts' `o'(``o'')"'
		}
		if "`catregshow'" != "" local igopts `"`igopts' catreg(`catregshow')"'
		itable_graph_loop `modeles' `modellci' `modeluci' `event' `nonevent' `total' `studyid' `rid' `use' `neolabel' , master(`master') ///
			outplot(`outplot') id(`id') cid(`cid') es(`es') se(`se') lci(`lci') uci(`uci') grptotal(`grptotal') ///
			design(`design') `logscale' `subgroup' ///
			depvars(`depvars') level(`level') ///
			`smooth' `summaryonly' `overall' `download' `stratify' `enhance' stat(`stat') ///
			rrout(`rrout') poprrout(`poprrout') rdout(`rdout') poprdout(`poprdout') poplrrout(`poplrrout') orout(`orout') poporout(`poporout') ///
			poplorout(`poplorout') exactorout(`exactorout') absout(`absout') popabsout(`popabsout') exactabsout(`exactabsout') ///
			absoutp(`absoutp') hetout(`hetout') dp(`dp') model(`model') `wt' `graph' `fplot' `catpplot' ///
			 `subline' `xline' `ovline' ///
			texts(`texts') astext(`astext') ///
			 scimethod(`scimethod') inference(`inference') `itable' `prediction' ///
			`box' `stats' `double' `xtick' `graphsave' `igopts'
	}
		
	//Show the model comparison results
	if ((`p' > 0 & "`design'" != "abnetwork") | (`p' > 1 & "`design'" == "abnetwork")) & ("`mc'" != "") {
		
		cap confirm matrix `mctest' 
		if _rc == 0 {
			printmat, matrixout(`mctest') type(mc) dp(`dp') inference(`inference') `interaction'
			
			reduced_regression_eqn, studyid(`studyid') model(`model') link(`link') ///
				regressors(`regressors') comparator(`Comparator')  ipair(`ipair') ///
				design(`design') `interaction' regexpression(`regexpression') nu(`nu')
		}
	}
	
	cap ereturn clear
		
	//Save the matrices if only relevent. For cov==freeint, the conditional matrices are irrelevant
	cap confirm matrix `nltestRR'
	if _rc == 0 {
		ereturn matrix rrtest = `nltestRR'
		ereturn matrix rdtest = `nltestRD'
		ereturn matrix ortest = `nltestOR'
	}
	
	cap confirm matrix `rawest'
	if _rc == 0 {
		ereturn matrix rawest = `rawest'
		ereturn matrix popabsout = `popabsout'
	}
	
	cap confirm matrix `absout'
	if _rc == 0 ereturn matrix absout = `absout'
				
	cap confirm matrix `rrout'
	if _rc == 0 {
		ereturn matrix rdout = `rdout'
		ereturn matrix rrout = `rrout'
		ereturn matrix orout = `orout'
	}
	
	cap confirm matrix `matgof'
	if _rc == 0 ereturn matrix gof = `matgof'
	
	cap confirm matrix `matic'
	if _rc == 0 ereturn matrix ic = `matic'
	
	cap confirm matrix `mctest'
	if _rc == 0 ereturn matrix mctest = `mctest'
	
	cap confirm matrix `ecoout'
	if _rc == 0 ereturn matrix ecoout = `ecoout'
	
	cap confirm matrix `hetout'
	if _rc == 0 ereturn matrix hetout = `hetout'
	
	cap confirm matrix `covmat'
	if _rc == 0 ereturn matrix covmat = `covmat'
		
	cap confirm matrix `exactabsout'
	if _rc == 0 ereturn matrix exactabsout = `exactabsout'
	
	cap confirm matrix `exactorout'
	if _rc == 0 ereturn matrix exactorout = `exactorout'
	
	cap confirm matrix `poprdout'
	if _rc == 0 {
		ereturn matrix poprdout = `poprdout'
		ereturn matrix poprrout = `poprrout'
		ereturn matrix poplrrout = `poplrrout'
		ereturn matrix poporout = `poporout'
		ereturn matrix poplorout = `poplorout'
	}
		
	
	if "`replay'" != "" restore
end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*comparative: every study (x by) needs both levels of the first covariate. Rows per arm may be several
*(covariate patterns, IPD). Stop and name the studies, with an if-condition to exclude them.
*Arms with zero events are only noted (the model handles them).
cap program drop check_arms
program define check_arms, rclass sortpreserve
	//sortpreserve: the comparative pairing downstream relies on the row order within study
	syntax , event(varname) studyid(varname) first(varname) [by(varname)]
	
	tempvar gid nlev lev1 sev tag
	qui {
		egen `gid' = group(`studyid' `by'), missing
		bysort `gid' (`first'): gen byte `nlev' = (`first'[1] != `first'[_N])
		bysort `gid' `first': egen double `sev' = total(`event')
		egen byte `tag' = tag(`gid')
	}
	local bad
	local ifcond
	local strid = (substr("`: type `studyid''", 1, 3) == "str")
	local flab : value label `first'
	qui levelsof `gid' if `tag' & !`nlev', local(badg)
	foreach g of local badg {
		qui levelsof `first' if `gid' == `g', local(lv) clean
		if "`flab'" != "" local lvs : label `flab' `lv'
		else local lvs "`lv'"
		qui levelsof `studyid' if `gid' == `g', local(sname) clean
		local sname = strtrim(`"`sname'"')
		if "`by'" != "" {
			qui levelsof `by' if `gid' == `g', local(bv) clean
			local bv = strtrim(`"`bv'"')
			local bys " (`by' = `bv')"
			if substr("`: type `by''", 1, 3) == "str" local bycond `" & `by' == "`bv'""'
			else local bycond " & `by' == `bv'"
		}
		local bad `"`bad' `sname'`bys' [`first' = `lvs' only];"'
		if `strid' local idc `"`studyid' == "`sname'""'
		else local idc "`studyid' == `sname'"
		if "`bycond'" != "" local ifcond `"`ifcond' | (`idc'`bycond')"'
		else local ifcond `"`ifcond' | `idc'"'
	}
	if `"`bad'"' != "" {
		local ifcond = substr(strtrim(`"`ifcond'"'), 3, .)
		di as error "design(comparative): every study needs both levels of `first'. No comparison arm in:"
		di as error `"  `bad'"'
		di as error `"Exclude them, e.g. with: if !(`ifcond')"'
		exit 459
	}
	
	//zero events: the number of studies per arm, and in both arms (double-zero)
	tempvar tarm nzero
	local zero
	qui {
		egen byte `tarm' = tag(`gid' `first')
		bysort `gid': egen double `nzero' = total(`event')
		count if `tag'
		local nst = r(N)
		count if `tag' & `nzero' == 0
		local ndz = r(N)
		levelsof `first', local(zl)
	}
	local strfirst = (substr("`: type `first''", 1, 3) == "str")
	foreach lv of local zl {
		if `strfirst' qui count if `tarm' & `first' == `"`lv'"' & `sev' == 0
		else qui count if `tarm' & `first' == `lv' & `sev' == 0
		if r(N) == 0 continue
		local nz = r(N)
		if "`flab'" != "" local lvs : label `flab' `lv'
		else local lvs "`lv'"
		if `"`zero'"' != "" local zero `"`zero', "'
		local zero `"`zero'`nz' (`first' = `lvs')"'
	}
	if `"`zero'"' != "" {
		local unit = cond("`by'" == "", "studies", "studies (by `by')")
		di as txt _n `"NOTE: `nst' `unit'; with zero events: `zero'; in both arms (double-zero): `ndz'"'
	}
	
	//several rows per study arm (covariate patterns)?
	tempvar nrow
	qui bysort `gid' `first': gen long `nrow' = _N
	qui sum `nrow', meanonly
	return scalar multirow = (r(max) > 1)
end

cap program drop check_stratum_count
program define check_stratum_count, rclass

    syntax , DESIGN(string) STUDYID(varname) [STRATIFY I(integer 1) NLEVELS(integer 0) BY(varname) ICODE(integer 0) MODELi(string) MODELOPTSi(string) INFERENCE(string)]

    tempvar obsid uniq

    // Stratified: count within stratum
    if (`i' < `nlevels' + 1) & ("`stratify'" != "") {
        quietly egen `obsid' = group(`studyid') if `by' == `icode'
        quietly summarize `obsid'
        local Nobs = r(max)
        drop `obsid'

        quietly egen `uniq' = group(`studyid') if `by' == `icode'
        quietly summarize `uniq'
        local Nuniq = r(max)
        drop `uniq'
    }
    else {
        //rows of the data only: after the strata the dataset can hold the empty rows added for the simulations (nsims)
        quietly count if !missing(`studyid')
        local Nobs = r(N)
        if inlist("`design'", "mcbnetwork", "pcbnetwork") {
            local Nobs = `Nobs'*0.5
        }

        quietly egen `uniq' = group(`studyid')
        quietly summarize `uniq'
        local Nuniq = r(max)
        drop `uniq'
    }

    // cbbetabin halves the sample size
    if "`modeli'" == "cbbetabin" {
        local Nobs = `Nobs'*0.5
    }

    // comparative: both arms per study are checked in check_arms (main)

    // Validate abnetwork: 2+ observations per study
    if "`design'" == "abnetwork" {
        capture assert `Nobs'/`Nuniq' >= 2
        if _rc != 0 {
            di as error "abnetwork design requires at least 2 observations per study"
            exit _rc
        }
    }

    // Fallback to fixed if too few studies for random

    if `Nuniq' < 3 & "`inference'" == "frequentist" & "`modeli'" == "random" {
        local modeli "fixed"
        if "`modeloptsi'" != "" {
            local modeloptsi
            noi di as res _n "Warning: random-effects model options ignored."
            noi di as res _n "Warning: Homo-exact model fitted instead."
        }
    }

    return scalar Nobs = `Nobs'
    return scalar Nuniq = `Nuniq'
    return local modeli "`modeli'"
    return local modeloptsi "`modeloptsi'"
end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: Stratification logic
cap program drop strata_logic
program define strata_logic, rclass

    syntax , DESIGN(string) [STRATIFY BY(varname) NLEVELS(integer 0) SUMMARYONLY]

    // Ignore stratify if not applicable
    if "`stratify'" != "" & inlist("`design'", "pcbnetwork", "mcbnetwork", "abnetwork") {
        di as res "NOTE: The option stratify is ignored in `design' analysis"
        local stratify
    }

    // Validate that by() is given if stratify is requested
    if "`stratify'" != "" & "`by'" == "" {
        di as error "The by() variable needs to be specified in stratified analysis"
        exit 198
    }

    // Validate minimum group size
    if "`stratify'" != "" & `nlevels' < 2 {
        di as error "The by() variable should have at least 2 categories in stratified analysis"
        exit 198
    }

    // Adjust weights when summaryonly + stratify
    if "`stratify'" != "" & "`summaryonly'" != "" {
        local wt "nowt"
    }

    if "`stratify'" != "" return local stratify "`stratify'"
    if "`wt'" != "" return local wt "`wt'"
end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: Validate by
cap program drop validate_by
program define validate_by, rclass

    syntax varlist , BY(varname) 
    
	local nlevels 0
	
	 // If by() provided
    capture confirm variable `by'
    if _rc != 0 {
        di as error "Variable specified in by(`by') not found"
        exit 198
    }
	
	// Validate and standardize the by-variable
    capture confirm string variable `by'
    if _rc != 0 {
        // If not string, check if labelled numeric
        capture label list `by'
        if _rc != 0 {
            di as error "Ensure that the by() variable is a string or coded integer."
			di as error "Or rename label for by() variable to `by'"
            exit 198
        }
    }
    else {
        // If by-variable is not in varlist, encode it
        local found 0
        foreach v of local varlist {
            if "`v'" == "`by'" {
                local found 1
                continue, break
            }
        }
        if !`found' {
            tempvar byvar
            my_ncod `byvar', oldvar(`by')
            drop `by'
            rename `byvar' `by'
        }
    }

    // Prepare stratified analysis
    local byvar "`by'"
    
    quietly levelsof `by', local(codelevels)
    local nlevels : word count `r(levels)'

    return local byvar "`byvar'"
    return local nlevels "`nlevels'"
	return local codelevels "`codelevels'"
end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: Which statistics to use as the average on the forest plot/itable
cap program drop select_summary_stat
program define select_summary_stat, rclass
    syntax , [STAT(string)]

    local stat = lower("`stat'")

    if "`stat'" != "" {
        if strpos("`stat'", "med") != 0 {
            local stat "Median"
        }
        else if strpos("`stat'", "mea") != 0 {
            local stat "Mean"
        }
        else {
            di as error "Invalid option stat(`stat')"
            di as error "Specify either Median or Mean"
            exit 198
        }
    }
    else {
        local stat "Median"
    }

    return local stat "`stat'"
end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: Make the nu expression
cap program drop build_nu
program define build_nu, rclass

    syntax , DESIGN(string) MODEL(string) ///
        [FIRST(varname) INDEX(varname) COMPARATOR(varname) INTERACTION ///
         REGRESSORS(varlist) P(integer 0)]

    // Base component
    if inlist("`design'", "general", "comparative") {
        local nu "mu"
    }
    else if inlist("`design'", "pcbnetwork", "mcbnetwork") {
        if "`interaction'" != "" {
            local nu "Ipair*`comparator' + `index'"
        }
        else {
            local nu "mu + Ipair + `index'"
        }
    }
    else if "`design'" == "mpair" {
        local nu "mu + Ipair"
    }
    else if "`design'" == "abnetwork" {
        local nu "mu.`first'"
    }

    // Special case override
    if "`model'" == "cbbetabin" {
        local nu "mu + b0"
    }

    // Add regressors and interactions
    local VarX : word 1 of `regressors'
    forvalues i = 1/`p' {
        local c : word `i' of `regressors'
        local nu = "`nu' + `c'"
        if "`interaction'" != "" & `i' > 1 {
            local nu = "`nu' + `c'*`VarX'"
        }
    }

    return local nu "`nu'"
end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: Prepares the study labels
cap program drop prepare_study_label
program define prepare_study_label, rclass

    syntax , STUDYID(varname) NEOLABEL(name) [LABEL(string)]

    // Validate custom label mappings
    if "`label'" != "" {
        tokenize "`label'", parse("=,")
        while "`1'" != "" {
            cap confirm var `3'
            if _rc != 0 {
                di as err "Variable `3' not defined"
                exit 111
            }
            local `1' "`3'"
            mac shift 4
        }
    }

    quietly {
        // Handle namevar if provided
        if "`namevar'" != "" {
            local lbnvl : value label `namevar'
            if "`lbnvl'" != "" {
                decode `namevar', gen(`neolabel')
            }
            else {
                gen str10 `neolabel' = ""
                cap confirm string variable `namevar'
                if _rc == 0 {
                    replace `neolabel' = `namevar'
                }
                else if _rc == 7 {
                    replace `neolabel' = string(`namevar')
                }
            }
			
			local namelb: variable label `namevar'
			if "`namelb'" == "" {
				local namelb "`namevar'"
			}
			
			local leftcollabel "`namelb'"
        }

        // Fallback to studyid
        if "`namevar'" == "" {
            cap confirm numeric variable `studyid'
            if _rc != 0 {
                gen `neolabel' = `studyid'
            }
            else {
                //labelled study number: the label; values without a label: the number
                local studyvl : value label `studyid'
                if "`studyvl'" != "" {
                    decode `studyid', gen(`neolabel')
                    replace `neolabel' = string(`studyid') if `neolabel' == ""
                }
                else gen `neolabel' = string(`studyid')
            }
			
			local studylb: variable label `studyid'
			if "`studylb'" == "" {
				local studylb "`studyid'"
			}
			
			local leftcollabel "`studylb'"
        }

        // Add year to label if specified
        if "`yearvar'" != "" {
            cap confirm string variable `yearvar'
            if _rc == 7 {
                local str "string"
            }
            if "`namevar'" == "" {
                replace `neolabel' = `str'(`yearvar')
				
				local yearlb: variable label `yearvar'
				if "`yearlb'" == "" {
					local yearlb "`yearvar'"
				}
				
				local leftcollabel "`yearlb'"
            }
            else {
                replace `neolabel' = `neolabel' + " (" + `str'(`yearvar') + ")"
				
				local yearlb: variable label `yearvar'
				if "`yearlb'" == "" {
					local yearlb "`yearvar'"
				}
				
				local leftcollabel "`namevar' + `yearlb'"
            }
        }
    }
	return local leftcollabel "`leftcollabel'"
end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: does this bayesmh know the square-root priors (StataNow 19)? Called in Stata 19+ only
cap program drop tauprior_check
program define tauprior_check, rclass
	//in a separate frame: the data are already preserved at this point, so preserve is not allowed
	local tpavail 0
	tempname tpfr
	frame create `tpfr'
	qui frame `tpfr' {
		set obs 2
		gen double y = _n
		cap version 19: bayesmh y, likelihood(normal({v})) prior({y:_cons}, normal(0, 1)) prior({v}, sqrthalfnormal(0, 1)) dryrun
		local tpavail = (_rc == 0)
		if `tpavail' {
			cap version 19: bayesmh y, likelihood(normal({v})) prior({y:_cons}, normal(0, 1)) prior({v}, sqrthalfcauchy(0, 1)) dryrun
			local tpavail = (_rc == 0)
		}
	}
	frame drop `tpfr'
	return scalar tpavail = `tpavail'
end
**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: Validate inference
cap program drop validate_inference
program define validate_inference, rclass

	syntax , [inference(string) modelopts(string asis) model(string) bwd(string asis)]
	if "`inference'" == "" | strpos("`inference'", "freq") == 1 local inference "frequentist"
	else if strpos("`inference'", "bay") == 1 local inference "bayesian"
	
	if !inlist("`inference'", "frequentist", "bayesian") {
		di as error "Invalid inference(`inference'): must be frequentist or bayesian"
		exit 198
	}
	
	//Check and set bayesian options
	if "`inference'" == "bayesian" {
		if c(stata_version) < 16.1 {
			di as error "inference(bayesian) requires Stata 16.1 or later"
			exit 9
		}
		metabayesoptscheck, `modelopts'
		local modelopts = r(modelopts)
		local nsims = r(mcmcsize)
		local refsampling = r(refsampling)

		// Standardize inference type model naming if Bayesian
			local model = "bayes`model'"
		if "`bwd'" == "" {
			di as error "Bayesian estimation requires writable bwd(directory) to store posterior samples."
			exit 198
		}
    }
	return local inference "`inference'"
	return local model "`model'"
	if "`modelopts'" != "" return local modelopts "`modelopts'"
	if "`nsims'" != "" return local nsims "`nsims'"
	if "`refsampling'" != "" return local refsampling "`refsampling'"
end
**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: Validate link
cap program drop validate_link
program define validate_link, rclass

	syntax , [link(string) inference(string)]
	if "`link'" == "" local link "logit"
	else {
		if strpos("`link'", "cl") == 1  local link "cloglog"
		else if strpos("`link'", "logl") == 1  local link "loglog"
		else if strpos("`link'", "logi") == 1 local link "logit"
		else if "`link'" == "log" local link "log"
	}
	if !inlist("`link'", "logit", "log", "cloglog", "loglog") {
		di as error "Invalid link(`link'): choose from logit, log, cloglog, or loglog"
		exit 198
	}
	//The Bayesian fit has a likelihood for logit (binomial) and log (poisson) only
	if "`inference'" == "bayesian" & inlist("`link'", "cloglog", "loglog") {
		di as error "link(`link') is not available with inference(bayesian); use logit or log"
		exit 198
	}
	return local link "`link'"
end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: Validate outplot
cap program drop validate_outplot
program define validate_outplot, rclass

	syntax , [design(string) model(string) outplot(string asis)]
	// Default outplot based on design
    if "`outplot'" == "" {
        local outplot = cond(inlist("`design'", "mcbnetwork", "pcbnetwork", "mpair"), "rr", "abs")
    }
	
	//Default outplot in exact logistic 
	if ("`model'" == "hexact") & strpos("`outplot'",  "or") == 0 & "`design'" == "comparative" local outplot = "or"  
	
	//Validate metrics
	foreach metric of local outplot {
		if !inlist("`metric'", "lrr", "lor", "rr", "or", "rd", "abs") {
			di as error "`metric' not allowed in outplot(`outplot')"
			exit 198
		}
		
		//General design only allows abs plot
		if ("`design'" == "general") & inlist("`metric'", "lrr", "lor", "rr", "or", "rd") {
			di as error "General design only allows outplot(abs)"
			exit 198
		}
		//Paired designs (two proportions per row): no abs plot (never supported; the default is rr)
		if inlist("`design'", "mcbnetwork", "pcbnetwork", "mpair") & "`metric'" == "abs" {
			di as error "outplot(abs) is not available with design(`design'); use rr, or, rd, lrr or lor"
			exit 198
		}
	}
	return local outplot "`outplot'"
end
**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: Update categorical variables
cap program drop update_catregs 
program define update_catregs, rclass

	syntax, [catreg(varlist) design(string) comparator(varname) index(varname) varx(varname)]
	if "`design'" == "mcbnetwork" | "`design'" == "pcbnetwork" {
		local catregs = "`catreg' `comparator' `index'"
	}

	if "`design'" == "comparative" {
		local catregs = "`catreg' `varx'" 
	}
	if "`design'" == "abnetwork" {
		tokenize `catreg'
		macro shift
		local catregs "`*'"
	}
	if "`design'" == "general" | "`design'" == "mpair"  {
		local catregs "`catreg'"
	}
	
    // Return values
    return local catregs "`catregs'"
end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: Parse design
cap program drop parse_design 
program define parse_design, rclass

    syntax varlist , [design(string asis) MODEL(string)]

	//Parse and setup model design
	if "`design'" == ""  local design = "general"
	
	// Parse design components: cov(), baselevel
	tokenize "`design'", parse(",")
	local design "`1'"
	local desopts "`3'"
	while "`desopts'" != "" {
		gettoken option desopts : desopts
		macro shift
		if strpos("`option'", "base") != 0 {
			local baselevel "`option'"
		}
		else if strpos("`option'", "cod") == 1 {
			//coding(centred|indicator): coding of the arm in the random treatment effect
			local coding = lower(subinstr(subinstr("`option'", "coding(", "", 1), ")", "", 1))
			if inlist("`coding'", "centred", "centered", "center", "centre", "c") local coding "centred"
			else if inlist("`coding'", "indicator", "ind", "i", "01") local coding "indicator"
			else {
				di as error "Invalid `option': must be coding(centred) or coding(indicator)"
				exit 198
			}
		}
		else if strpos("`option'", "cov") != 0 {
			local cov "`option'"
		}
		else {
			di as error "`option' not allowed in specifying the design()"
			exit 198
		}
	}
	if "`coding'" != "" & !inlist("`design'", "comparative", "mpair") {
		di as error "coding() only allowed in design(comparative) or design(mpair)"
		exit 198
	}
		
	//Default covariance structure for random models of comparative studies
	if "`cov'" == "" & ("`design'" == "comparative" | "`design'" == "mpair") & strpos("`model'", "random") {
		local cov "independent"
	}
	
	// Validate covariance structure for comparative models
	if "`cov'" != "" {
		cap assert ("`design'" == "comparative" | "`design'" == "mpair")
		if _rc!=0 {
			di as error "The option `cov' only allowed in comparative meta-analysis"
			exit 198
		}
		if strpos("`cov'", "ind") !=0 {
			local cov "independent"
		}
		else if strpos("`cov'", "unst") !=0 {
			local cov "unstructured"
		}
		else if strpos("`cov'", "int") !=0 {
			if strpos("`cov'", "com") != 0 {
				local cov "commonint"
			}
			if strpos("`cov'", "fre") != 0 {
				local cov "freeint"
			}
		}
		else if strpos("`cov'", "slo") !=0 {
			local cov "commonslope"
		}
		else {
			di as error "Invalid cov(`cov'): must be independent, commonint, freeint, commonslope or unstructured"
			exit 198
		}
	}
		
	// Translate legacy aliases if needed
	if 	"`design'" == "paired" local design "pcbnetwork"
	if "`design'" == "matched" local design "mcbnetwork"
	if "`design'" == "network" local design "abnetwork"
	
	// Validate varlist structure for the selected design
	// Ensures the varlist length is appropriate for the design specified

	local nvar : word count `varlist'
	// Define expectations based on design
	if "`design'" == "general" {
		if `nvar' < 2 {
			di as error "The general design requires at least 2 variables: n and N"
			exit 198
		}
	}
	else if inlist("`design'", "comparative", "abnetwork") {
		if `nvar' < 3 {
			di as error "The `design' design requires at least 3 variables: n, N and covariate"
			exit 198
		}
	}
	else if "`design'" == "mcbnetwork" {
		if `nvar' < 6 {
			di as error "Contrast-based network designs require atleast 6 variable"
			exit 198
		}
	}

    // Return values
    return local design "`design'"
    if "`cov'" != "" return local cov "`cov'"
	if "`baselevel'" != ""  return local baselevel "`baselevel'"
	if "`coding'" != "" return local coding "`coding'"
end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: Validate model option
cap program drop validate_model
program define validate_model, rclass
    syntax , [MODEL(string)]  

    global metapreg_hexpool
    global metapreg_hexlog
    global metapreg_hexmem
    global metapreg_hexrc
    // Mixed or random treated synonymously
    local model = lower("`model'")
    if "`model'" == "" {
        local model "random"
    }
    else {
        gettoken model modelopts : model, parse(",")
        gettoken comma modelopts : modelopts // remove comma
    }

    // Normalize model input
    if strpos("`model'", "f") == 1 {
        local model "fixed"
    }
    else if inlist(substr("`model'", 1, 1), "r", "m") {
        local model "random"
    }
    else if strpos("`model'", "h") == 1 {
        local model "hexact"
        //hexact, exlogistic [memory(#)]: the exact OR from exlogistic instead of the Mata function (same results)
        if strpos(lower("`modelopts'"), "exlog") {
            global metapreg_hexlog 1
            if ustrregexm(lower("`modelopts'"), "mem[a-z]*\([^)]*\)") {
                global metapreg_hexmem = ustrregexs(0)
                local modelopts = ustrregexra(lower("`modelopts'"), "mem[a-z]*\([^)]*\)", "")
            }
            local modelopts = ustrregexra(lower("`modelopts'"), "exlog[a-z]*", "")
            local modelopts = strtrim("`modelopts'")
        }
        //hexact, pooled: arms pooled over the studies; default (comparative): conditioned on the study
        if strpos(lower("`modelopts'"), "pool") {
            global metapreg_hexpool 1
            local modelopts = ustrregexra(lower("`modelopts'"), "pool[a-z]*", "")
            local modelopts = strtrim("`modelopts'")
        }
    }
    else if strpos("`model'", "cr") == 1 {
        local model "crbetabin"
    }
    else if strpos("`model'", "cb") == 1 {
        local model "cbbetabin"
    }
    else {
        di as error "Invalid option `model': must be fixed, random, mixed, crbetabin or hexact"
        exit 198
    }

    // Disallow some modelopts for fixed
    if "`model'" == "fixed" & (strpos("`modelopts'", "ml") != 0 | strpos("`modelopts'", "irls") != 0) {
        di as error "Option ml or irls not allowed in modelopts with fixed model"
        exit 198
    }

    // crbetabin dependency check
    if "`model'" == "crbetabin" {
        capture which betabin
        if _rc != 0 {
            di as res "The user-package betabin is required"
            di `"{stata "search betabin": Click to search and install the package}"'
            exit 198
        }
    }

    return local model "`model'"
    if "`modelopts'" != "" return local modelopts "`modelopts'"
end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: Show goodness of fit statistics
cap program drop extract_gof_stats
program define extract_gof_stats, rclass
    syntax , [ INFERENCE(string) MATGOF(name) DP(integer 2)  GOF ]

    quietly estimates restore metapreg_modest
    tempname matic

    if "`inference'" == "frequentist" {
        quietly estat ic
        mat `matgof' = r(S)
        //full table kept in e(ic): N (= data rows) ll0 ll df AIC BIC
        mat `matic' = `matgof'
        local BIC = `matgof'[1, 6]
        mat `matgof' = `matgof'[1..., 5..6]
        local widthc = 8
    }
    else {
        quietly bayesstats ic
        mat `matgof' = r(ic)
        //full table kept in e(ic): DIC log(ML) log(BF)
        mat `matic' = `matgof'
        local DIC = `matgof'[1,1]
        mat `matgof' = `matgof'[1..., 2..3]
        mat rownames `matgof' = Value
        local widthc = 15
    }

    mat rownames `matgof' = Value

    if "`gof'" != "" {
        di _n
        di as text "Goodness of Fit Criterion"
        #delimit ;
        noisily matlist `matgof',  
            cspec(& %7s |   %8.`dp'f &  %`widthc'.`dp'f o2&) 
            rspec(&-&) underscore nodotz ;
        #delimit cr
    }

    mat rownames `matic' = Value
    return matrix ic = `matic'
    return matrix matgof = `matgof'
end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*HELPER FUNCTION: Print model representation
cap program drop print_model_description
program define print_model_description

    syntax varlist, [ DESIGN(string) MODEL(string) GETMODELI(string) LINK(string) NU(string asis) STUDYID(varname) ///
        COV(string) FIRST(varname) I(integer 1) CATREGS(string asis) VARX(varname) ///
        TYPEVARX(string) BASECODE(string) NOBS(string) NUNIQ(string)]

    tokenize `varlist'

    * Likelihood structure
    if inlist("`design'", "general", "abnetwork", "comparative") {
        if strpos("`model'", "betabin") {
            di as res "{phang} `1' ~ beta-binomial(alpha, beta, `2') {p_end}"
            di as res "{phang}E(p) = alpha/(alpha + beta) {p_end}"
            di as res "{phang}phi = 1/(alpha*beta) {p_end}"
        }
        else {
            di as res "{phang} `1' ~ binomial(p, `2'){p_end}"
        }
    }
    else if "`design'" == "mcbnetwork" {
        di as res "{phang} `1' + `2'  ~ binomial(p, `1' + `2' + `3' + `4'){p_end}"
        di as res "{phang} `1' + `3' ~ binomial(p, `1' + `2' + `3' + `4'){p_end}"
    }
    else if "`design'" == "mpair" {
        di as res "{phang} `1' + `2'  ~ binomial(p, `1' + `2' + `3' + `4')  << Response1{p_end}"
        di as res "{phang} `1' + `3' ~ binomial(p, `1' + `2' + `3' + `4') << Response2{p_end}"
    }
    else if "`design'" == "pcbnetwork" {
        di as res "{phang} `1' ~ binomial(p, `3'){p_end}"
        di as res "{phang} `2' ~ binomial(p, `3'){p_end}"
    }

    * Model formula
    if strpos("`getmodeli'", "random") {
        if "`cov'" == "" {
            di as res "{phang} `link'(p) = `nu' + `studyid'{p_end}"
        }
        else if "`cov'" != "commonslope" {
            if "`design'" == "mpair" {
                di as res "{phang} `link'(p) = `nu' + Ipair.`studyid' + `studyid'{p_end}"
            }
            else {
                di as res "{phang} `link'(p) = `nu' + `first'.`studyid' + `studyid'{p_end}"
            }
        }
        else {
            di as res "{phang} `link'(p) = `nu' + `studyid'{p_end}"
        }

        * Random effects
        if ("`cov'" == "commonslope" & inlist("`design'", "comparative", "mpair")) | ///
           ("`cov'" == "" & "`design'" != "comparative") {
            di as res "{phang}`studyid' ~ N(0, tau2){p_end}"
        }

        if inlist("`cov'", "commonint", "freeint") & "`design'" == "comparative" {
            di as res "{phang}`first'.`studyid' ~ N(0, sigma2){p_end}"
        }

        if "`cov'" == "independent" {
            di as res "{phang}`studyid' ~ N(0, tau2){p_end}"
            if "`design'" == "mpair" {
                di as res "{phang}Ipair.`studyid' ~ N(0, sigma2){p_end}"
            }
            else {
                di as res "{phang}`first'.`studyid' ~ N(0, sigma2){p_end}"
            }
        }

        if "`cov'" == "unstructured" {
            if "`design'" == "mpair" {
                di as res "{phang}`studyid', Ipair.`studyid' ~ biv.normal(0, Sigma){p_end}"
            }
            else {
                di as res "{phang}`studyid', `first'.`studyid' ~ biv.normal(0, Sigma){p_end}"
            }
            di as res "{p 20}  Sigma = {c |}tau2,  cov{c |}{p_end}"
            di as res "{p 28}          {c |}cov, sigma2{c |}{p_end}"
            di as res "{p 20}  rho = cov/sqrt(tau2*sigma2){p_end}"
        }
        //coding of the random treatment effect (study slope), as detected from coding()
        if inlist("`design'", "comparative", "mpair") & !inlist("`cov'", "", "commonslope") {
            local slp = cond("`design'" == "mpair", "Ipair", "`first'")
            if "$metapreg_coding" == "indicator" di as res "{phang}in `slp'.`studyid', `slp' coded 0/1 (indicator coding){p_end}"
            else di as res "{phang}in `slp'.`studyid', `slp' coded -0.5/+0.5 (centred coding){p_end}"
        }
        //Bayesian: prior on the between-study variance(s) (tauprior(); sigma gets the same prior as tau)
        if "$metapreg_priortxt" != "" {
            local ptx "$metapreg_priortxt"
            if inlist("`cov'", "independent", "commonint", "freeint") & "`design'" != "general" local ptx "`ptx' (sigma: the same)"
            di as res "{phang}prior: `ptx'{p_end}"
        }
    }
    else if "`model'" == "crbetabin" {
        di as res "{phang} `link'(E(p)) = `nu'{p_end}"
    }
    else if "`model'" == "cbbetabin" {
        di _n "{phang}Model fitted via conditional FE negative binomial regression where{p_end}"
        di as res "{phang}alpha = exp(`nu') {p_end}"
        di as res "{phang}beta = exp(b0) {p_end}"
    }
    else if "`getmodeli'" != "hexact" {
        di as res "{phang} `link'(p) = `nu'{p_end}"
    }

    * Pair explanation
    if inlist("`design'", "pcbnetwork", "mcbnetwork") {
        di as res "{phang} Ipair = 0 if 1st pair{p_end}"
        di as res "{phang} Ipair = 1 if 2nd pair{p_end}"
    }
    else if "`design'" == "mpair" {
        di as res "{phang} Ipair = 0 if Response1{p_end}"
        di as res "{phang} Ipair = 1 if Response2{p_end}"
    }

    * Sigma for abnetwork
    if "`design'" == "abnetwork" {
        di as res "{phang}`first' ~ N(0, sigma2){p_end}"
        quietly levelsof `first', local(codelevels)
        local nfirst : word count `r(levels)'
    }

    * IPD: individual-level covariates split into within- and between-study parts
    if strtrim("$metapreg_ipdsplit $metapreg_ipdcatsplit") != "" di ""
    if strtrim("$metapreg_ipdsplit") != "" {
        local ix 0
        foreach v of global metapreg_ipdsplit {
            local ++ix
            local wv = substr("`v'", 1, 26) + "within"
            local bv = substr("`v'", 1, 25) + "between"
            local gm = strtrim("`: di %10.2f ${metapreg_ipdg`ix'}'")
            di as res "{phang}`wv' = `v' - study mean of `v'{p_end}"
            di as res "{phang}`bv' = study mean of `v' - overall mean of `v' (`gm'){p_end}"
        }
    }
    if strtrim("$metapreg_ipdcatsplit") != "" {
        foreach v of global metapreg_ipdcatsplit {
            local kx 0
            foreach bv of global metapreg_ipdbetween {
                local ++kx
                if "${metapreg_ipdcv`kx'}" != "`v'" continue
                local gp = strtrim("`: di %10.3f ${metapreg_ipdcp`kx'}'")
                di as res `"{phang}`bv' = proportion with ${metapreg_ipdcl`kx'} in the study - overall proportion (`gp'){p_end}"'
            }
        }
        di ""
        di "{phang}(`=strtrim("$metapreg_ipdcatsplit")': the level coefficients are within-study contrasts; the proportions carry the contextual (between - within) effects){p_end}"
    }
    if strtrim("$metapreg_ipdsplit $metapreg_ipdcatsplit") != "" {
        if strtrim("$metapreg_ipdcatsplit") == "" di ""
        if "$metapreg_splitvars" != "" di "{phang}(split(): only `=strtrim("$metapreg_ipdsplit $metapreg_ipdcatsplit")' split; the other covariates enter undivided){p_end}"
        else di "{phang}(specify nosplit to keep `=strtrim("$metapreg_ipdsplit $metapreg_ipdcatsplit")' undivided, or split(varlist) to choose){p_end}"
    }

    * Print base levels
    if "`catregs'" != "" | "`typevarx'" == "i" | inlist("`design'", "comparative", "mcbnetwork", "pcbnetwork") {
        di _n "{phang}Base levels{p_end}"
        di as txt "{pmore} Variable  -- Base Level{p_end}"
    }

    foreach fv of local catregs {
        local lab : label `fv' 1
        if "`fv'" != "`studyid'" {
            di "{pmore} `fv'  -- `lab'{p_end}"
        }
    }

    if "`design'" == "abnetwork" {
        local lab : label `first' `basecode'
        di "{pmore} `first'  -- `lab'{p_end}"
    }
    else if "`design'" == "mpair" {
        local lab : label `varx' `basecode'
        di "{pmore} Ipair  -- `lab'{p_end}"
    }

    * Sample size display
    di _n
    if "$metapreg_ipdn" != "" {
        di "{phang}" as txt "Number of observations = " as res strtrim("`: di %15.0fc $metapreg_ipdn'") "{p_end}"
        if "$metapreg_ipdcollapsed" != "" di "{phang}" as txt "Number of covariate patterns = " as res strtrim("`: di %15.0fc `nobs''") "{p_end}"
    }
    else di "{phang}" as txt "Number of observations = " as res "`nobs'{p_end}"
    di "{phang}" as txt "Number of groups = " as res "`nuniq'{p_end}"
    if "`design'" == "abnetwork" {
        di "{phang}" as txt "Number of `first's = " as res "`nfirst'{p_end}"
    }
    //incomplete cases (counted in the main program before the rows were dropped)
    if "$metapreg_nmiss" != "" {
        local pct : di %4.1f 100*$metapreg_nmiss/$metapreg_nmissall
        di _n "{phang}" as txt `"Excluded: incomplete cases (missing in $metapreg_nmissvars){p_end}"'
        di "{phang}" as txt "Observations excluded = " as res strtrim("`: di %15.0fc $metapreg_nmiss'") as txt " (" strtrim("`pct'") "%){p_end}"
        if "$metapreg_ndropstud" == "0" di "{phang}" as txt "Number of groups affected = " as res "$metapreg_nmissstud" as txt " (none excluded entirely){p_end}"
        else di "{phang}" as txt "Number of groups affected = " as res "$metapreg_nmissstud" as txt `" ($metapreg_ndropstud excluded entirely: $metapreg_ndropnames){p_end}"'
    }
end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: Extract summary CI method
cap program drop resolve_scimethod
program define resolve_scimethod, rclass
    syntax , [MODEL(string) INFERENCE(string) CIMETHOD(string)]

    local scimethod ""

    * Parse cimethod input
    if "`cimethod'" != "" {
        tokenize "`cimethod'", parse(",")
        if "`1'" == "," {
            local scimethod = strltrim("`2'")
        }
        if "`3'" != "" {
            local scimethod = strltrim("`3'")
        }
    }

    * Fixed for exact model
    if "`model'" == "hexact" {
        local scimethod "exact"
    }
    else {
        if "`inference'" == "frequentist" {
            if "`scimethod'" != "" & !inlist("`scimethod'", "z", "wald", "t") {
                di as error "Option `scimethod' not allowed in cimethod(`cimethod')"
                exit 498
            }
            if "`scimethod'" == "" local scimethod "t"            
        }
        else { 
            if "`scimethod'" != "" & !inlist("`scimethod'", "hpd", "eti") {
                di as error "Option `scimethod' not allowed in cimethod(`cimethod')"
                exit 498
            }
            if "`scimethod'" == "" local scimethod "eti"
        }
    }

    return local scimethod "`scimethod'"
end


**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: Show link to replay estimation results
cap program drop show_replay_link
program define show_replay_link

    syntax , [STRATIFY ILAB(string) I(integer 1) NLEVELS(integer 0) ]

    if "`stratify'" != "" {
        di _n
        if (`i' < `nlevels' + 1) {
			 local cleanlab = "`ilab'"
			local cleanlab = ustrregexra("`cleanlab'", " ", "_")
			local cleanlab = ustrregexra("`cleanlab'", "-", "_")
			if strpos("`cleanlab'", "+") != 0 {
				local cleanlab = ustrregexra("`cleanlab'", "+", "")
			}
			if strpos("`cleanlab'", "/") != 0 {
				local cleanlab = ustrregexra("`cleanlab'", "/", "_")
			}
            local cleanlab = "`cleanlab'" + "$by_index_"
            if strlen("`cleanlab'") > 20 {
                local cleanlab = abbrev("`cleanlab'", 15)
                if strpos("`cleanlab'", "~") != 0 {
                    local cleanlab = ustrregexra("`cleanlab'", "~", "")
                }
            }
        }
        else {
            local cleanlab ="All_studies" + "$by_index_"
        }

        quietly estimates store metapreg_`cleanlab'
        display `"{stata "estimates replay metapreg_`cleanlab'":Click to show the raw estimates}"'
    }
    else {
        if "$by_index_" != "" {
            di _n
            local cleanlab = "$by_index_"
            quietly estimates store metapreg_`cleanlab'
            display `"{stata "estimates replay metapreg_`cleanlab'":Click to show the raw estimates}"'
        }
        else {
            di _n
            display `"{stata "estimates replay metapreg_modest":Click to show the raw estimates}"'
        }
    }
end


**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: Format summary matrices
cap program drop format_outmatrices
program define format_outmatrices, rclass

    syntax , [HETOUT(name) SCIMETHOD(string) STRATIFY  I(integer 1) P(integer 0) ///
        MODEL(string) INFERENCE(string) DESIGN(string) ///
        RAWEST(name) ABSOUT(name) RROUT(name) RDOUT(name) OROUT(name)  ///
		noRATIOS cov(string) ]
        
	tempname neorawest neoabsout  
	if "`ratios'" == "" {
		tempname neorrout  neordout  neoorout
	}
    // Assign heterogeneity matrix colnames
    if "`stratify'" != "" & `i' > 1 {
        if "`cov'" == "freeint" & "`design'" != "abnetwork" {
            if "`inference'" == "bayesian" mat colnames `hetout' = Delta_ML log(BF) Post_prob sigma2
            else mat colnames `hetout' = DF Chisq p sigma2
        }
        else if "`design'" == "abnetwork" | ("`cov'" != "" & "`cov'" != "commonslope") {
            if "`cov'" == "unstructured" {
                if "`inference'" == "bayesian" {
                    mat colnames `hetout' = Delta_ML log(BF) Post_prob tau2 sigma2 rho tau2share sigma2share
                }
                else {
                    mat colnames `hetout' = DF Chisq p tau2 sigma2 rho tau2share sigma2share
                }
            }
            else {
                if "`inference'" == "bayesian" {
                    mat colnames `hetout' = Delta_ML log(BF) Post_prob tau2 sigma2 tau2share sigma2share
                }
                else {
                    mat colnames `hetout' = DF Chisq p tau2 sigma2 tau2share sigma2share
                }
            }
        }
        else if `p' == 0 & "`model'" == "random" & !inlist("`design'", "pcbnetwork", "mcbnetwork") {
            if "`inference'" == "bayesian" {
                mat colnames `hetout' = Delta_ML log(BF) Post_prob tau2 I2tau
            }
            else {
                mat colnames `hetout' = DF Chisq p tau2 I2tau
            }
        }
        else {
            if "`inference'" == "bayesian" {
                mat colnames `hetout' = Delta_ML log(BF) Post_prob tau2
            }
            else {
                mat colnames `hetout' = DF Chisq p tau2
            }
        }
    }

    // Matrix subsetting
		if "`scimethod'" == "t" {
			mat `neorawest' = (`rawest'[1..., 1..3], `rawest'[1..., 7..9])
			mat `neoabsout' = (`absout'[1..., 1..3], `absout'[1..., 7..9])
			if "`ratios'" == "" {
				mat `neorrout' = (`rrout'[1..., 1..3], `rrout'[1..., 7..9])
				mat `neordout' = (`rdout'[1..., 1..3], `rdout'[1..., 7..9])
				mat `neoorout' = (`orout'[1..., 1..3], `orout'[1..., 7..9])
			}
		}
		else if inlist("`scimethod'", "wald", "eti") {
			mat `neorawest' = `rawest'[1..., 1..6]
			mat `neoabsout' = `absout'[1..., 1..6]
			if "`ratios'" == "" {
				mat `neorrout' = `rrout'[1..., 1..6]
				mat `neordout' = `rdout'[1..., 1..6]
				mat `neoorout' = `orout'[1..., 1..6]
			}
		}
		else if "`scimethod'" == "hpd" {
			mat `neorawest' = (`rawest'[1..., 1..4], `rawest'[1..., 7..8])
			mat `neoabsout' = (`absout'[1..., 1..4], `absout'[1..., 7..8])
			if "`ratios'" == "" {
				mat `neorrout' = (`rrout'[1..., 1..4], `rrout'[1..., 7..8])
				mat `neordout' = (`rdout'[1..., 1..4], `rdout'[1..., 7..8])
				mat `neoorout' = (`orout'[1..., 1..4], `orout'[1..., 7..8])
			}
		}

		return matrix rawest = `neorawest'

		if "`ratios'" == "" {
			return matrix rrout = `neorrout'
			return matrix rdout = `neordout'
			return matrix orout = `neoorout'
		}
	
	return matrix absout = `neoabsout'
end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: Print summary tables and other statistics
cap program drop print_summtables
program define print_summtables

    syntax, model(string) [sumtable(string asis) p(integer 0) dp(integer 2) power(integer 0) ///
        inference(string) cov(string) typevarx(string) catreg(string asis) ///
        continuous popabsout(name) neoabsout(name) neorawest(name) ///
        hetout(name) nsims(integer 800) ///
        neordout(name) poprdout(name) nltestrd(name) ///
        neorrout(name) poprrout(name) nltestrr(name) ///
        neoorout(name) poporout(name) nltestor(name) ///
        exactabsout(name) exactorout(name) inltest(string) prediction level(integer 95) ///
        link(string) design(string) noHET armlabs(string asis) ///
        rrout(name) orout(name) poplrrout(name) poplorout(name)]

    //Prediction columns (7-11) of the RR/RD/OR summaries only with the prediction option
    if "`prediction'" == "" {
        foreach m in poprdout poprrout poporout poplrrout poplorout {
            if "``m''" == "" continue
            cap confirm matrix ``m''
            if _rc continue
            if colsof(``m'') > 6 {
                tempname `m'6
                mat ``m'6' = ``m''[1..., 1..6]
                local `m' ``m'6'
            }
        }
    }

    //Tables asked for. abs rd rr lrr or lor: conditional and population-averaged; con<m>, pop<m>: only that one.
    //sumtable() empty or all: logit abs rd rr or (the log ratios only on request)
    local every = "`sumtable'" == "" | `: list posof "all" in sumtable' > 0
    local wlogit = `every' | `: list posof "logit" in sumtable' > 0
    foreach m in abs rd rr lrr or lor {
        local def = `every' & !inlist("`m'", "lrr", "lor")
        foreach k in con pop {
            local w`k'`m' = `def' | `: list posof "`m'" in sumtable' > 0 | `: list posof "`k'`m'" in sumtable' > 0
        }
    }

    // === Exact fixed effect models ===
    if "`model'" == "hexact" {
        global metapreg_exactnote "arms pooled over the studies"
        if "`design'" == "comparative" & "$metapreg_hexpool" == "" global metapreg_exactnote "conditioned on the study"
        if "$metapreg_hexlog" != "" global metapreg_exactnote "$metapreg_exactnote (exlogistic)"
        if `wconabs' {
            printmat, matrixout(`exactabsout') type(exactabs) p(`p') dp(`dp') power(`power') `continuous' model(`model') inference(`inference')
        }

        if "`catreg'" != "" | "`typevarx'" == "i" {
            cap confirm matrix `exactorout'
            if _rc == 0 {
                if `wconor' | `wconlor' {
                    local exnone 0
                    local exmue 0
                    forvalues r = 1(1)`=rowsof(`exactorout')' {
                        if `exactorout'[`r', 1] >= . local exnone 1
                        else if `exactorout'[`r', 2] >= . local exmue 1
                    }
                    if "$metapreg_hexrc" != "" {
                        if "$metapreg_hexrc" == "459" di as txt _n "NOTE: too many patients and events for exlogistic (r(459), its counter overflows). Use model(hexact): same method, no such limit"
                        else di as txt _n "NOTE: exlogistic stopped with error r($metapreg_hexrc). Try more memory, e.g. model(hexact, exlogistic memory(500m)), or use model(hexact): same method"
                    }
                    else if `exnone' di as txt _n "NOTE: odds ratio missing: the studies carry no information on the comparison"
                    if `exmue' di as txt _n "NOTE: odds ratio without SE: all events in one arm, median unbiased estimate"
                }
                if `wconor' printmat, matrixout(`exactorout') type(exactor) p(`p') dp(`dp') power(`power') model(`model')
                if `wconlor' {
                    //Mean SE Lower Upper: the SE of the OR is OR*SE(log OR)
                    tempname exlor
                    mat `exlor' = `exactorout'
                    forvalues r = 1(1)`=rowsof(`exlor')' {
                        mat `exlor'[`r', 2] = `exlor'[`r', 2]/`exlor'[`r', 1]
                        foreach c in 1 3 4 {
                            mat `exlor'[`r', `c'] = ln(`exlor'[`r', `c'])
                        }
                    }
                    printmat, matrixout(`exlor') type(exactlor) p(`p') dp(`dp') model(`model')
                }
            }
        }
        if !`every' {
            local nomet
            foreach m in popabs rd conrd poprd rr conrr poprr lrr conlrr poplrr popor poplor {
                if `: list posof "`m'" in sumtable' local nomet "`nomet' `m'"
            }
            if "`nomet'" != "" di as txt _n "NOTE: sumtable(`=strtrim("`nomet'")'): not available with exact inference (abs, or and lor are)"
        }
        exit
    }

    // === Random-effects / other models ===
	//Between-study variance components
    if (strpos("`model'", "random") != 0 | "`model'" == "betabin") & "`het'" == "" {
        printmat, matrixout(`hetout') type(het) dp(`dp') model(`model')
        //cov(freeint): fixed study intercepts, no tau2 -> no latent partition
        if strpos("`model'", "random") != 0 & "`cov'" != "freeint" cap noi metapreg_vpc, hetout(`hetout') link(`link') design(`design') ///
            cov(`cov') armlabs(`armlabs')
    }

    //tables asked for by name that do not exist for this model
    local nofree
    local nopop
    local nocat

	//Raw estimates
    if `wlogit' {
        if "`cov'" != "freeint" {
            printmat, matrixout(`neorawest') type(raw) p(`p') dp(`dp') power(`power') `continuous' model(`model') inference(`inference')
        }
        else local nofree "`nofree' logit"
    }
	
	//Proportions
    //Conditional estimates
    if `wconabs' {
        if "`cov'" != "freeint" {
            printmat, matrixout(`neoabsout') type(abs) p(`p') dp(`dp') power(`power') `continuous' model(`model') inference(`inference')
        }
        else local nofree "`nofree' abs"
    }
    //Marginal estimates
    if `wpopabs' {
        cap confirm matrix `popabsout'
        if _rc == 0 & !inlist("`model'", "betabin", "hexact") {
            //Prediction columns only with the prediction option
            tempname popabsprint
            mat `popabsprint' = `popabsout'
            if colsof(`popabsprint') > 6 & "`prediction'" == "" {
                mat `popabsprint' = `popabsprint'[1..., 1..6]
            }
            printmat, matrixout(`popabsprint') type(popabs) dp(`dp') power(`power') nsims(`nsims') model(`model') level(`level')
        }
        else local nopop "`nopop' abs"
    }

    //cov(freeint): stratified intercepts, no typical study. The conditional contrast on the scale of the link does
    //not depend on the intercept (OR with logit, RR with log) and is shown; the other conditional rows are not.
    //The summaries of the included studies (each study its own intercept) are shown for all.
    local cndrd = "`cov'" != "freeint"
    local cndrr = "`cov'" != "freeint" | "`link'" == "log"
    local cndor = "`cov'" != "freeint" | "`link'" == "logit" | "`link'" == ""
    local anyctr = ("`catreg'" != "" | "`typevarx'" == "i" | "$metapreg_atcontrast" != "")
    local nlrd 0
    local nlrr 0
    local nlor 0

    // === Risk difference, risk ratio, odds ratio; log ratios (lrr, lor) on request ===
    foreach m in rd rr lrr or lor {
        if !`wcon`m'' & !`wpop`m'' continue
        //no categorical covariate: nothing to compare (no ratios were computed)
        local noctr = !`anyctr'
        if strtrim("`catreg'") == "" {
            local nmat 0
            foreach x in `neorrout' `poprrout' `neoorout' {
                cap confirm matrix `x'
                if _rc == 0 local ++nmat
            }
            if `nmat' == 0 local noctr 1
        }
        if `noctr' {
            local nocat "`nocat' `m'"
            continue
        }
        //b: the measure the log ratio comes from
        local b "`m'"
        if "`m'" == "lrr" local b "rr"
        if "`m'" == "lor" local b "or"

        //Conditional
        if `wcon`m'' & !`cnd`b'' local nofree "`nofree' `m'"
        if `wcon`m'' & `cnd`b'' {
            cap confirm matrix `neo`b'out'
            if _rc == 0 {
                if "`m'" == "`b'" {
                    printmat, matrixout(`neo`b'out') type(`m') p(`p') dp(`dp') power(`power') model(`model') inference(`inference')
                }
                else {
                    tempname log`b'
                    if "`inference'" == "bayesian" mp_logcond, from(`neo`b'out') full(``b'out') to(`log`b'') bayesian
                    else mp_logcond, from(`neo`b'out') to(`log`b'')
                    printmat, matrixout(`log`b'') type(`m') p(`p') dp(`dp') model(`model') inference(`inference')
                }
            }
            //the test of equal ratios is the same for the ratio and its log: shown once
            if "`inltest'" == "yes" & !`nl`b'' {
                cap confirm matrix `nltest`b''
                if _rc == 0 {
                    printmat, matrixout(`nltest`b'') type(`b'e) dp(`dp') inference(`inference')
                    local nl`b' 1
                }
            }
        }

        //Population-averaged
        if `wpop`m'' {
            cap confirm matrix `pop`m'out'
            if _rc == 0 & !inlist("`model'", "betabin", "hexact") {
                local pw = cond("`m'" == "`b'", `power', 0)
                printmat, matrixout(`pop`m'out') type(pop`m') p(`p') dp(`dp') power(`pw') model(`model') nsims(`nsims') level(`level')
            }
            else local nopop "`nopop' `m'"
        }
    }

    //only when the tables were asked for by name (the default and all show what there is)
    if !`every' {
        if "`nocat'" != "" di as txt _n "NOTE: sumtable(): no `=strtrim("`nocat'")' table, the model has no categorical covariate (or at() contrast)"
        if "`nofree'" != "" di as txt _n "NOTE: sumtable(): no conditional `=strtrim("`nofree'")' table with cov(freeint) (no typical study)"
        if "`nopop'" != "" di as txt _n "NOTE: sumtable(): no population-averaged `=strtrim("`nopop'")' table for this model"
    }
end


*++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
 // Helper: integer validation;  verify that the values in those variables are integers.
cap program drop validate_intvars
program define validate_intvars
	
	syntax varlist
	local nvars: word count `varlist'
	foreach ivar of local varlist {
		
		cap assert floor(`ivar') == `ivar' if !missing(`ivar')
		if _rc != 0 {
			di as error "`ivar' contains non-integer values"
			exit 198
		}
	}
end
*++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
 // Helper: label-or-string check
cap program drop str_or_label 
program define str_or_label 
	
	syntax varname
	cap confirm string variable `1'
	if _rc != 0{
		//the value label may have any name (was: a value label named as the variable)
		local vl : value label `1'
		if "`vl'" == "" {
			di as error "`1' must be a string or labelled numeric variable"
			exit 182
		}
	}
end
*++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

*++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
cap program drop extract_depvars
program define extract_depvars, rclass

    syntax varlist(min=2) , DESIGN(string) [BY(varname) OUTPLOT(string) INTERACTION NONEVENT(name)]

    tokenize `varlist'

    if inlist("`design'", "general", "comparative", "abnetwork") {
        local event = "`1'"
        local total = "`2'"
		local depvars "`1' `2'"
		validate_intvars `depvars'
		gen `nonevent' = `total' - `event'

        cap assert `total' >= `event' if !missing(`event')
        if _rc {
            di as err "`total' < `event' : Expected `total' >= `event'"
            exit _rc
        }

        cap assert `total' > 0 if !missing(`total')
        if _rc {
            di as err "`total' contains nonpositive values"
            exit _rc
        }
        macro shift 2
    }
    else if "`design'" == "mcbnetwork" {
	/*
		local a = "`1'"
		local b = "`2'"
		local c = "`3'"
		local d = "`4'"
*/
        cap assert "`6'" != "" // Must supply 6 variables
		if _rc != 0 {
			di as err "mcbnetwork data requires atleast 6 variable"
			exit _rc
		}
        local depvars "`1' `2' `3' `4'"
        local index "`5'"
        local comparator "`6'"
		validate_intvars `depvars'
        str_or_label `index'
        str_or_label `comparator'
        macro shift 6
    }
    else if "`design'" == "mpair" {
	/*
		local a = "`1'"
		local b = "`2'"
		local c = "`3'"
		local d = "`4'"
		*/
        cap assert "`4'" != ""
		if _rc != 0 {
			di as err "mpair data requires atleast 4 variable"
			exit _rc
		}
		local depvars "`1' `2' `3' `4'"
        validate_intvars `depvars'
        macro shift 4
    }
    else if "`design'" == "pcbnetwork" {
        cap assert "`5'" != ""
		if _rc != 0 {
			di as err "pcbnetwork data requires atleast 5 variable"
			exit _rc
		}
        local event1 = "`1'"
        local event2 = "`2'"
        local total  = "`3'"
        local index  = "`4'"
        local comparator = "`5'"

        cap assert `total' >= `event1' & `total' >= `event2' if !missing(`event1') & !missing(`event2')
        if _rc {
            di as err "`total' < `event1' or `total' < `event2': Expected `total' >= `event1' & `total' >= `event2'"
            exit _rc
        }
		local depvars "`1' `2' `3'"
        validate_intvars `depvars'
        str_or_label `index'
        str_or_label `comparator'
        macro shift 5
    }

    // Handle regressors
    local regressors "`*'"
	local p: word count `regressors'
	
	// Check covariates contains no underscores
	if `p' != 0 {
		foreach v of local regressors {
			if strpos("`v'", "_") > 0 {
				di as error "Underscore (_) not allowed in variable names: `v'"
				exit 198
			}
		}
	}
	
    if inlist("`design'", "comparative", "abnetwork") {
        if `p' < 1 {
            di as error "`design' analysis requires at least one covariate"
            exit 498
        }

        gettoken first confounders : regressors
        str_or_label `first'

        if "`by'" != "" & strpos("`outplot'", "abs") {
            if "`first'" == "`by'" {
                di as error "Confounder and by-variable must differ"
                exit 498
            }
        }
    }

    if `p' < 2 & "`interaction'" != "" & !inlist("`design'", "mcbnetwork", "pcbnetwork") {
        di as error "Interaction requires at least two covariates"
        exit 498
    }

    return local depvars "`depvars'"
    if "`regressors'" != "" return local regressors "`regressors'"
	if "`confounders'" != "" return local confounders "`confounders'"
	if "`first'" != "" return local first "`first'"
	return local p "`p'"
    if "`index'" != "" return local index "`index'"
    if "`comparator'" != "" return local comparator "`comparator'"
end



*++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
cap program drop check_study_count
program define check_study_count, rclass sortpreserve
    syntax , Inference(string) Model(string) [Modelopts(string) studyid(string)]

    //number of studies (not rows)
    local n = .
    if "`studyid'" != "" {
        cap confirm variable `studyid'
        if _rc == 0 {
            tempvar first
            qui bysort `studyid': gen byte `first' = (_n == 1)
            qui count if `first'
            local n = r(N)
        }
    }
    if `n' == . {
        quietly count
        local n = r(N)
    }

    if `n' < 2 {
        di as err "Insufficient data to perform meta-analysis"
        exit 498
    }

    local outmodel "`model'"
    local outmodelopts "`modelopts'"

    if `n' < 3 {
        if "`inference'" == "frequentist" {
            if "`model'" != "hexact" {
                local outmodel "hexact"
                di as res _n "Note: Homo-exact model imposed whenever number of studies is less than 3."
                if "`modelopts'" != "" {
                    local outmodelopts
                    di as res _n "Warning: Model options ignored."
                    di as res _n "Warning: Consider re-specifying options for the fixed-effects model should the model not converge."
                }
            }
        }
        else if "`inference'" == "bayesian" {
            if "`model'" == "bayesrandom" {
                local outmodel "bayesfixed"
                di as res _n "Note: FE model imposed whenever number of studies is less than 3."
                if "`modelopts'" != "" {
                    di as res _n "Warning: Consider re-specifying options for the fixed-effects model should the model not converge."
                }
            }
        }
    }

    return scalar nstudies = `n'
    return local model "`outmodel'"
    if "`outmodelopts'" != "" return local modelopts "`outmodelopts'"
end

*++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
cap program drop itable_graph_loop
program define itable_graph_loop
    //in two steps: Stata 14 allows at most 70 options in one syntax statement
    syntax varlist, master(string asis) [ ///
		outplot(string asis) coptions(string asis) foptions(string asis) ciopts(string asis) ///
		ooptions(string asis) diamopts(string asis) olineopts(string asis) pointopts(string asis) ///
		BOXOpts(string asis) XLIne(passthru) xlabel(string asis) pxlabel(string asis) rxlabel(string asis) ///
		varxlabs(string asis) sumstat(string asis) cimethod(string asis) leftcollabel(string asis) ///
		XTick(passthru) GRAPHSave(passthru) id(name) cid(name) es(name) se(name) lci(name) uci(name) ///
		grptotal(name) design(string) aliasdesign(string) logscale noSUBgroup by(varname) first(varname) ///
		ipair(varname) idpair(varname) assignment(varname) depvars(varlist) sortby(string) regressors(varlist) ///
		p(integer 0) *]
	local mpvarlist `varlist'
	local 0 `", `options'"'
	syntax [, ///
		power(integer 0) pcont(integer 0) level(string) smooth summaryonly noOVErall download stratify enhance ///
		stat(string) rrout(name) poprrout(name) rdout(name) poprdout(name) poplrrout(name) orout(name) ///
		poporout(name) poplorout(string) exactorout(string) absout(string) popabsout(string) exactabsout(string) ///
		absoutp(name) hetout(name) dp(integer 2) model(string) noWT noGRaph noFPlot catpplot subline noOVLine ///
		lcols(varlist) rcols(varlist) texts(string) astext(string) varx(varname) typevarx(string) catreg(varlist) ///
		scimethod(string) inference(string) noITAble noBOX prediction noSTats DOUBLE]
	local varlist `mpvarlist'
	
	//Assign the local macros
	tokenize `varlist'
	local modelp "`1'"
	local modelrr "`2'"
	local  modelrd "`3'"
	local  modellrr  "`4'"
	local  modelor "`5'"
	local  modellor	"`6'"
	
	local modelplci "`7'"
	local modelrrlci "`8'"
	local  modelrdlci "`9'"
	local  modellrrlci  "`10'"
	local  modelorlci "`11'"
	local  modellorlci	"`12'"
	
	local modelpuci "`13'"
	local modelrruci "`14'"
	local  modelrduci "`15'"
	local  modellrruci  "`16'"
	local  modeloruci "`17'"
	local  modelloruci	"`18'"

	local event "`19'"
	local nonevent "`20'"
	local total "`21'"
	
	local studyid "`22'"
	local rid "`23'"
	local use "`24'"
	local neolabel "`25'"

	local modeles "`modelp' `modelrr' `modelrd' `modellrr' `modelor' `modellor'"
	local modellci "`modelplci' `modelrrlci' `modelrdlci' `modellrrlci' `modelorlci' `modellorlci'"
	local modeluci "`modelpuci' `modelrruci' `modelrduci' `modellrruci' `modeloruci' `modelloruci'"	
	
	local metricindex 0

    foreach metric of local outplot {
        local ++metricindex
        local icimethod
        local scimethod
        local groupvar
        local neologscale
        local compabs
	
        * Metric logic helper call
		metric_logic `modeles' `modellci' `modeluci' `studyid' , `smooth' ///
			metric(`metric') sumstat(`sumstat') cimethod(`cimethod') design(`design') aliasdesign(`aliasdesign') `logscale' ///
			varx(`varx')  typevarx(`typevarx') catreg(`catreg') `subgroup' by(`by') first(`first') 

        local neosumstat = r(neosumstat)
        local icimethod = r(icimethod)
        if "`r(neologscale)'" != "" local neologscale = r(neologscale)
        local modelstats = r(modelstats)
        local mes = r(mes)
        local mlci = r(mlci)
        local muci = r(muci)
        if "`r(groupvar)'" != "" local groupvar = r(groupvar)
		if "`r(se)'" != "" local se = r(se) 
		if "`r(smooth)'" != "" local smooth = r(smooth)
		
			// Post-processing cleanup
    
	
    if "`metric'" != "abs" & "`design'" == "abnetwork" & "`aliasdesign'" == "" local smooth 
        if inlist("`design'", "mcbnetwork", "pcbnetwork", "mpair") {
            reshape_wide `modeles' `modellci' `modeluci' `event' `nonevent' `total' `studyid' `rid', ///
                mes(`mes') mlci(`mlci') muci(`muci') design(`design') ipair(`ipair') idpair(`idpair') assignment(`assignment')
        }

        metapregci `depvars', studyid(`studyid') first(`first') es(`es') se(`se') uci(`uci') lci(`lci') `design' aliasdesign(`aliasdesign') ///
            id(`id') rid(`rid') regressors(`regressors') outplot(`metric') level(`level') ///
            icimethod(`icimethod') lcols(`lcols') rcols(`rcols')  sortby(`sortby') by(`by')  ///
            modeles(`mes') modellci(`mlci') modeluci(`muci') `smooth'
			
        local neodepvars = r(depvars)
        local neorcols = r(rcols)
        local neolcols = r(lcols)
        local neosortby = r(sortby)
        if (`p' > 0) local indvars = r(regressors)
		
		if "`metric'" != "abs" cap drop `se' 

        qui gen `cid' = .

        //se(): only when the variable exists (abs; the name is always set, the variable is made for abs only)
        local seopt
        cap confirm variable `se'
        if _rc == 0 local seopt "se(`se')"

        prep4show `id' `cid' `use' `neolabel' `es' `lci' `uci' `modelstats', `design' aliasdesign(`aliasdesign') ///
            sortby(`neosortby') groupvar(`groupvar') grptotal(`grptotal') `seopt' ///
            outplot(`metric') rrout(`rrout') poprrout(`poprrout') rdout(`rdout') poprdout(`poprdout') poplrrout(`poplrrout') ///
            orout(`orout') poporout(`poporout') poplorout(`poplorout') exactorout(`exactorout') ///
            absout(`absout') popabsout(`popabsout') exactabsout(`exactabsout') absoutp(`absoutp') hetout(`hetout') ///
            `subgroup' `summaryonly' dp(`dp') pcont(`pcont') model(`model') inference(`inference') ///
            `overall' download(`download') indvars(`indvars') depvars(`neodepvars') `stratify' level(`level') `enhance' stat(`stat') `prediction'

        if "`itable'" == "" {
            sort `id'
            disptab `id'  `use' `neolabel' `es' `lci' `uci' `grptotal' `modelstats', ///
                `itable' dp(`dp') power(`power') design(`design') aliasdesign(`aliasdesign') `summaryonly' ///
                `subgroup' sumstat(`neosumstat') level(`level') `wt' `smooth' inference(`inference') ///
                scimethod(`scimethod') icimethod(`icimethod') model(`model') groupvar(`groupvar') outplot(`metric') stat(`stat') leftcollabel(`leftcollabel')
        }

        if "`graph'" == "" {
            if "`astext'" != "" local neoastext "astext(`astext')"
            if "`texts'" != "" local neotexts "texts(`texts')"
            if "`neolcols'" != "" local neolcols "lcols(`neolcols')"
            if "`neorcols'" != "" local neorcols "rcols(`neorcols')"

            if "`xlabel'" != "" local neoxlabel "xlabel(`xlabel')"
            else if strpos("`metric'", "abs") != 0 & "`pxlabel'" != "" local neoxlabel "xlabel(`pxlabel')"
            else if strpos("`metric'", "r") != 0 & "`rxlabel'" != "" local neoxlabel "xlabel(`rxlabel')"

            local goptions "`fplot' `neolcols' `neorcols' `overall' `ovline' `stats' `box' `double' `neoastext' `ciopts' `diamopts' `olineopts' `pointopts' `boxopts'  `subline' `neotexts' `neoxlabel' `xline' `xtick' `graphsave' `neologscale' `ooptions'"
			
            metapplotcheck, `summaryonly' `goptions'
            local goptions = r(plotopts)
            local neoglcols = r(lcols)
            local neogrcols = r(rcols)
        }

        if "`graph'`fplot'" == "" {
            if "`foptions'" != "" {
                metapplotcheck, `summaryonly' `goptions' `foptions'
                local neofoptions = r(plotopts)
                local neoflcols = r(lcols)
                local neofrcols = r(rcols)
            }
            else {
                local neofoptions = `"`goptions'"'
                if "`neoglcols'" != "" local neoflcols = "`neoglcols'"
                if "`neogrcols'" != "" local neofrcols = "`neogrcols'"
            }

            sort `id'
            metapplot `es' `lci' `uci' `use' `neolabel' `grptotal' `id' `modelstats', model(`model') ///
                studyid(`studyid') power(`power') dp(`dp') level(`level') groupvar(`groupvar') type(fplot) ///
                sumstat(`neosumstat') outplot(`metric') lcols(`neoflcols') rcols(`neofrcols') `neofoptions' ///
				design(`design') aliasdesign(`aliasdesign') `wt' `smooth' varxlabs(`varxlabs')
        }

        if (inlist("`design'", "comparative") | "`aliasdesign'" == "comparative") & "`metric'" == "abs" local compabs "compabs"

        if "`graph'" == "" & "`catpplot'" != "" & "`compabs'" == "" {
            if "`coptions'" != "" {
                metapplotcheck, `summaryonly' `goptions' `coptions'
                local neocoptions = r(plotopts)
                local neoclcols = r(lcols)
                local neocrcols = r(rcols)
            }
            else {
                local neocoptions = `"`goptions'"'
                if "`neoglcols'" != "" local neoclcols = "`neoglcols'"
                if "`neogrcols'" != "" local neocrcols = "`neogrcols'"
            }

            sort `cid'
            metapplot `es' `lci' `uci' `use' `neolabel' `grptotal' `cid' `modelstats', model(`model') ///
                studyid(`studyid') power(`power') dp(`dp') level(`level') groupvar(`groupvar') type(catpplot) ///
                sumstat(`neosumstat') outplot(`metric') lcols(`neoclcols') rcols(`neocrcols') `neocoptions' ///
				design(`design') aliasdesign(`aliasdesign') `wt' `smooth' varxlabs(`varxlabs')
        }

        use "`master'", clear
    }
end


*++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
cap program drop metric_logic
program define metric_logic, rclass

    syntax varlist, METRIC(string) [ SUMSTAT(string asis) CIMETHOD(string) ///
        DESIGN(string) ALIASDESIGN(string) LOGSCALE  SMOOTH ///
        VARX(varname)  TYPEVARX(string) CATREG(string) 	noSUBgroup ///
        BY(varname) FIRST(varname) STUDYID(varname) ]
		
	tokenize `varlist'
	local modelp "`1'"
	local modelrr "`2'"
	local  modelrd "`3'"
	local  modellrr  "`4'"
	local  modelor "`5'"
	local  modellor	"`6'"
	
	local modelplci "`7'"
	local modelrrlci "`8'"
	local  modelrdlci "`9'"
	local  modellrrlci  "`10'"
	local  modelorlci "`11'"
	local  modellorlci	"`12'"
	
	local modelpuci "`13'"
	local modelrruci "`14'"
	local  modelrduci "`15'"
	local  modellrruci  "`16'"
	local  modeloruci "`17'"
	local  modelloruci	"`18'"
	
	local studyid "`19'"

    // Specify grouping variable logic
    if "`subgroup'" == "" & ("`catreg'" != "" | "`typevarx'" == "i") {
        if "`metric'" == "abs" {
            if "`typevarx'" == "i" {
                local groupvar = "`varx'"
            }
            else {
                local groupvar : word 1 of `catreg'
            }
        }
        if strpos("`metric'", "r") != 0 & "`varx'" != "" & "`catreg'" != "" {
            local groupvar : word 1 of `catreg'
        }
    }

    if "`by'" != "" {
        local groupvar "`by'"
        local byvar "`by'"
    }

    if "`design'" == "abnetwork" {
        quietly levelsof `first', local(codelevels)
        local ngroups : word count `r(levels)'

        if "`aliasdesign'" != "" {
            cap assert `ngroups' == 2
            cap assert "`aliasdesign'" == "comparative"
        }
        else {
            local groupvar "`first'"
            local overall "nooverall"

            if strpos("`metric'", "r") != 0 {
                local itable "noitable"
            }
        }
    }

    // Nullify groupvar if it's equal to studyid
    if "`groupvar'" == "`studyid'" {
        local groupvar
    }
    if "`groupvar'" == "" {
        local subgroup nosubgroup
    }

    // Handle logscale
    local neologscale
    if "`logscale'" != "" {
        if inlist("`metric'" , "or", "rr") {
            local neologscale "logscale"
        }
    }

    // Determine summary statistic label
    if "`sumstat'" == "" {
        if "`metric'" == "abs"              local neosumstat "Proportion"
        else if "`metric'" == "rd"          local neosumstat "Probability Difference"
        else if "`metric'" == "rr"          local neosumstat "Proportion Ratio"
        else if "`metric'" == "or"          local neosumstat "Odds Ratio"
        else if "`metric'" == "lrr"         local neosumstat "Log Proportion Ratio"
        else if "`metric'" == "lor"         local neosumstat "Log Odds Ratio"
    }
    else {
        local neosumstat "`sumstat'"
    }

    // Parse CI method input
    local icimethod ""

    if "`cimethod'" != "" {
        tokenize "`cimethod'", parse(",")
        if "`1'" != "," local icimethod = strltrim("`1'")
        if "`1'" == "," local scimethod = strltrim("`2'")
        if "`3'" != "" {
            local icimethod = strltrim("`1'")
            local scimethod = strltrim("`3'")
        }
    }

    // Choose or validate icimethod
    if "`metric'" != "abs" {
        if ("`icimethod'" != "") & strpos("`metric'", "or") != 0 {
            if !(strpos("`icimethod'", "ex") == 1 | strpos("`icimethod'", "wo") == 1 | strpos("`icimethod'", "co") == 1) {
                di as error "Option `icimethod' not allowed in cimethod(`cimethod')"
                exit 198
            }
        }
        if ("`icimethod'" == "") & strpos("`metric'", "or") != 0 {
            if ("`design'" == "mcbnetwork" | "`design'" == "mpair") local icimethod "E.Fisher"
            else local icimethod "woolf"
        }

        if ("`design'" == "mcbnetwork" | "`design'" == "mpair") & strpos("`metric'", "rr") != 0 {
            local icimethod "CML"
        }

        if ("`design'" == "pcbnetwork" | "`design'" == "comparative" | "`aliasdesign'" == "comparative") & strpos("`metric'", "rr") != 0 {
            if ("`icimethod'" != "") {
                if !(strpos("`icimethod'", "koo") == 1 | strpos("`icimethod'", "ka") == 1 | strpos("`icimethod'", "bail") == 1 | ///
                      strpos("`icimethod'", "asin") == 1 | strpos("`icimethod'", "noe") == 1 | strpos("`icimethod'", "adlo") == 1) {
                    di as error "Option `icimethod' not allowed in cimethod(`cimethod')"
                    exit 198
                }
            }
            if ("`icimethod'" == "") local icimethod "koopman"
        }

        if ("`icimethod'" == "") & strpos("`metric'", "rd") != 0 local icimethod "Newcombe"
    }

    if "`metric'" == "abs" {
        if "`icimethod'" != "" {
            if !(strpos("`icimethod'", "ex") == 1 | strpos("`icimethod'", "wi") == 1 | strpos("`icimethod'", "wa") == 1 | ///
                  strpos("`icimethod'", "e") == 1 | strpos("`icimethod'", "ag") == 1 | strpos("`icimethod'", "je") == 1) {
                di as error "Option `icimethod' not allowed in cimethod(`cimethod')"
                exit 198
            }
        }
        else local icimethod "wilson"
    }
		
    // Final model stat assignment
    if "`metric'" == "abs" {
        local modelstats "`modelp' `modelplci' `modelpuci'"
        local mes "`modelp'"
        local mlci "`modelplci'"
        local muci "`modelpuci'"
    }
    else {
        local modelstats "`model`metric'' `model`metric'lci' `model`metric'uci'"
        local mes "`model`metric''"
        local mlci "`model`metric'lci'"
        local muci "`model`metric'uci'"
    }

    // Return values
    return local neosumstat "`neosumstat'"
    return local icimethod "`icimethod'"
    if "`neologscale'" != "" return local neologscale "`neologscale'"
    return local modelstats "`modelstats'"
    return local mes "`mes'"
    return local mlci "`mlci'"
    return local muci "`muci'"
    if "`groupvar'" != ""  return local groupvar "`groupvar'"
    return local subgroup "`subgroup'"
	if "`se'" != ""  return local se "`se'"
	if "`smooth'" != "" return local smooth "`smooth'"
end


*++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Weight of a two-arm contrast from the arm weights w0, w1 (% of the information about the arm proportions,
*common divisor): h = w0*w1/(w0 + w1) = 1/(1/w0 + 1/w1). Rescaled (within by() if given) so that the total of the
*contrast weights equals the total of the arm weights (100 per fit). Missing if an arm weight is missing.
capture program drop contrastwt
program define contrastwt
	syntax varlist(min=2 max=2), gen(name) [by(varlist)]
	tokenize `varlist'
	tempvar h s H S
	qui gen double `h' = `1'*`2'/(`1' + `2') if (`1' < .) & (`2' < .) & (`1' + `2' > 0)
	qui gen double `s' = cond(`1' < ., `1', 0) + cond(`2' < ., `2', 0)
	if "`by'" != "" {
		qui egen double `H' = total(`h'), by(`by')
		qui egen double `S' = total(`s'), by(`by')
	}
	else {
		qui egen double `H' = total(`h')
		qui egen double `S' = total(`s')
	}
	qui gen double `gen' = `h'*`S'/`H' if `H' > 0
end


*++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
capture program drop reshape_wide		
program define reshape_wide
	
	syntax varlist, mes(varname) mlci(varname) muci(varname) design(string) idpair(varname)  [ ipair(varname) assignment(varname)] 
	
		tokenize `varlist'
		local modelp "`1'"
		local modelrr "`2'"
		local  modelrd "`3'"
		local  modellrr  "`4'"
		local  modelor "`5'"
		local  modellor	"`6'"
		
		local modelplci "`7'"
		local modelrrlci "`8'"
		local  modelrdlci "`9'"
		local  modellrrlci  "`10'"
		local  modelorlci "`11'"
		local  modellorlci	"`12'"
		
		local modelpuci "`13'"
		local modelrruci "`14'"
		local  modelrduci "`15'"
		local  modellrruci  "`16'"
		local  modeloruci "`17'"
		local  modelloruci	"`18'"

		local event "`19'"
		local nonevent "`20'"
		local total "`21'"
		
		local studyid "`22'"
		local rid "`23'"
		
	if "`design'" == "mcbnetwork" | "`design'" == "pcbnetwork" {
		sort `rid'
		cap drop `ipair' `assignment' `nonevent'

		qui reshape wide `event' `total' _WT ///
						 `modelp' `modelplci' `modelpuci' ///
						 `modelrr' `modelrrlci' `modelrruci' ///
						 `modelrd' `modelrdlci' `modelrduci' ///
						 `modellrr' `modellrrlci' `modellrruci' ///
						 `modellor' `modellorlci' `modelloruci' ///
						 `modelor' `modelorlci' `modeloruci' ///
						 , i(`rid') j(`idpair')

		//contrast weight: inverse of the summed arm pseudo-variances (harmonic form of the arm weights)
		contrastwt _WT0 _WT1, gen(_WT)
		qui drop _WT0 _WT1

		qui gen `mes' = `mes'1
		qui drop `mes'0 `mes'1

		qui gen `mlci' = `mlci'1
		qui drop `mlci'0 `mlci'1

		qui gen `muci' = `muci'1
		qui drop `muci'0 `muci'1
	}

	else if "`design'" == "mpair" {
		sort `rid'
		cap drop `ipair' `nonevent'

		qui reshape wide `event' `total' _WT ///
						 `modelp' `modelplci' `modelpuci' ///
						 `modelrr' `modelrrlci' `modelrruci' ///
						 `modelrd' `modelrdlci' `modelrduci' ///
						 `modellrr' `modellrrlci' `modellrruci' ///
						 `modellor' `modellorlci' `modelloruci' ///
						 `modelor' `modelorlci' `modeloruci'  ///
						, i(`rid') j(`idpair')

		//contrast weight: inverse of the summed arm pseudo-variances (harmonic form of the arm weights)
		contrastwt _WT0 _WT1, gen(_WT)
		qui drop _WT0 _WT1

		qui gen `mes' = `mes'1
		qui drop `mes'0 `mes'1

		qui gen `mlci' = `mlci'1
		qui drop `mlci'0 `mlci'1

		qui gen `muci' = `muci'1
		qui drop `muci'0 `muci'1
	}
end

*++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
capture program drop reduced_regression_eqn
	program define reduced_regression_eqn
	
	#delimit ;
	syntax [, studyid(varname) model(string) link(string)
			regressors(varlist) comparator(varname) ipair(varname)
			interaction design(string) regexpression(string asis) nu(string asis) ] 
	;
	#delimit cr
	
		//Just initialize
		gettoken first confounders : regressors
		local p: word count `regressors'
		
		local redindex 0
	
		di as txt _n "Fitted reduced model(s) for comparison"
		if (!inlist("`design'", "mcbnetwork", "pcbnetwork") & "`interaction'" =="" ) local confariates "`regressors'"
		if (!inlist("`design'", "mcbnetwork", "pcbnetwork") & "`interaction'" !="" ) | ("`design'" == "abnetwork") local confariates "`confounders'"
		if (inlist("`design'", "mcbnetwork", "pcbnetwork") & "`interaction'" !="" ) local confariates "`comparator'"
		
		/*
		if "`abnetwork'`interaction'" !="" {
			if inlist("`design'", "mcbnetwork", "pcbnetwork") {
				local confariates "`comparator'"	
			}
			else {
				local confariates "`confounders'"
			}
		}
		else {
			local confariates "`regressors'"
		}*/
		local initial 1
		foreach c of local confariates {
			
			if ("`interaction'" != "" & inlist("`design'", "mcbnetwork", "pcbnetwork"))  {
					local omterm = "`c'*`ipair'"
					gettoken start end : regexpression
					local eqreduced = "Ipair + `end'"
					
			}
			else {						
				foreach term of local regexpression {
					if "`interaction'" != "" {
						if strpos("`term'", "`c'#") != 0 & strpos("`term'", "`first'") != 0 {
							local omterm = "`c'*`first'"
						}
					}
					else{
						if "`model'" == "cbbetabin" {
							if ("`term'" == "i.`c'#c.mu")|("`term'" == "c.`c'#c.mu") {
								local omterm = "`c'"
							}
						}
						else {
							if ("`term'" == "i.`c'")|("`term'" == "c.`c'")|("`term'" == "`c'") {
								local omterm = "`c'"
							} 
						}
					}
				}
				local eqreduced = subinstr("`nu'", "+ `omterm'", "", 1)
			}
			
			local ++redindex
			if "`model'" == "cbbetabin" {
				di as res _n "`redindex'. Omitted `omterm' in alpha"
			}
			else {
				di as res _n "`redindex'. Omitted `omterm' in `link'(p)"
			}
			if "`model'"  == "random" {
				di as res "{phang} `link'(p) = `eqreduced' + `studyid'{p_end}"
			}
			else if "`model'" == "cbbetabin" {
				di as res "{phang} alpha = exp(`eqreduced'){p_end}"
			}
			else {
				di as res "{phang} `link'(p) = `eqreduced'{p_end}"
			}
		}
		//Ultimate null model: once, after the leave-one-out models (as fitted in mcpreg)
		if (`p' > 1 & "`design'" != "abnetwork") | (`p' > 2 & "`design'" == "abnetwork")  {
			local ++redindex 
			if "`model'" == "cbbetabin" {
				di as res _n "`redindex'. Omitted all covariate effects in alpha"
			}
			else {
				di as res _n "`redindex'. Omitted all covariate effects in `link'(p)"
			}
		}
	*}			
end

/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS: ESTCOVAR +++++++++++++++++++++++++
							Compose the var-cov matrices
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
cap program drop estcovar
program define estcovar, rclass

	syntax, bmatrix(name)  sid(varname) [varx(varname) cov(string) predcmd(string) level(real 95) abnetwork slopevar(string)]
	//name of the random slope in e(b): 2.varx (0/1 coding) or the centred covariate (slopevar)
	local slname "2.`varx'"
	if "`slopevar'" != "" local slname "`slopevar'"
	*matrix is colvector
	tempname matcoef rosevar coefvar covmat matvar bmat vmat
	mat `matcoef' = `bmatrix''
	local bnrows = rowsof(`matcoef')
	
	local critvalue -invnorm((100-`level')/200)

	if "`predcmd'" == "meqrlogit_p" {
		local scalefn1 "exp"
		local scalefn2 "tanh"
		local scalepow "2"
	}
	else {
		local scalepow "1"
	}				
				
	if strpos("`cov'", "uns") != 0 {
		if "`predcmd'" == "meqrlogit_p" {
			*local covarexpression  "(tausq:(exp(_b[lns1_1_1:_cons]))^2) (sigmasq:(exp(_b[lns1_1_2:_cons]))^2) (covar:exp(_b[lns1_1_1:_cons])*exp(_b[lns1_1_2:_cons])*tanh(_b[atr1_1_1_2:_cons]))" 
			local covarexpression  "(lntau:_b[lns1_1_2:_cons]) (lnsigma:_b[lns1_1_1:_cons]) (rho:exp(_b[lns1_1_1:_cons])*exp(_b[lns1_1_2:_cons])*tanh(_b[atr1_1_1_2:_cons]))" 
		}
		else {
			local covarexpression  "(lntausq:ln(_b[/var(mu[`sid'])])) (lnsigmasq:ln(_b[/var(`slname'[`sid'])])) (covar:_b[/cov(`slname'[`sid'],mu[`sid'])])"
		}		
				
		local k = 3	
	}
	
	else if strpos("`cov'", "ind") != 0 | "`abnetwork'" != "" {
		if "`predcmd'" == "meqrlogit_p" {
			local covarexpression  "(lntau:_b[lns1_1_2:_cons]) (lnsigma:_b[lns1_1_1:_cons])"
		}
		else {
			if "`abnetwork'" == "" { 
				local covarexpression  "(lntausq:ln(_b[/var(mu[`sid'])])) (lnsigmasq:ln(_b[/var(`slname'[`sid'])]))" 
			}
			else {
				local covarexpression  "(lntausq:ln(_b[/var(mu[`sid'])])) (lnsigmasq:ln(_b[/var(mu[`sid'>`varx'])]))" 
			}
		}					
		local k = 2
	}
	else if strpos("`cov'", "common") != 0 | strpos("`cov'", "free") != 0 | "`cov'" == "" {
		if "`predcmd'" == "meqrlogit_p" {
			local covarexpression  "(lnvar:_b[lns1_1_1:_cons])"
		}
		else {
			if "`cov'" == "commonslope" |  "`cov'" == "" {
				local covarexpression  "(lntausq:ln(_b[/var(mu[`sid'])]))"
			}
			if "`cov'" == "commonint" | "`cov'" == "freeint" {		
				local covarexpression  "(lnsigmasq:ln(_b[/var(`slname'[`sid'])]))" 
			}
		}
		local k = 1
	}

	mat `covmat' = J(`k', 3, .)
	
	capture nlcom `covarexpression'
	
	if _rc == 0 {
		mat `bmat' = r(b)
		mat `vmat' = r(V)
		mat `vmat' = vecdiag(`vmat')
				
		forvalues r=1(1)`k' {
			local scalepow 1
			
			if `r' != 3 {
				local scalefn "exp"
				
				if "`predcmd'" == "meqrlogit_p" {
					local scalepow 2
				}
			}
			else {
				local scalefn
			}
			
			mat `covmat'[`r', 1] = (`scalefn'(`bmat'[1,`r']))^`scalepow'
			mat `covmat'[`r', 2] = (`scalefn'(`bmat'[1, `r'] - `critvalue'*sqrt(`vmat'[1,`r'])))^`scalepow'
			mat `covmat'[`r', 3] = (`scalefn'(`bmat'[1, `r'] + `critvalue'*sqrt(`vmat'[1,`r'])))^`scalepow'
		}
	}
	else {
		//nlcom fails when a variance parameter is on the boundary (e.g. atanh(rho) = -11, no se): point estimates
		//from e(b) all the same, no limits
		tempname pe
		local rest `"`covarexpression'"'
		local r 0
		while `"`rest'"' != "" {
			gettoken term rest : rest, match(par)
			if `"`term'"' == "" continue, break
			local ++r
			gettoken lab ex : term, parse(":")
			local ex = substr(`"`ex'"', 2, .)
			cap scalar `pe' = `ex'
			if _rc continue
			if `r' != 3 {
				local sp 1
				if "`predcmd'" == "meqrlogit_p" local sp 2
				mat `covmat'[`r', 1] = (exp(`pe'))^`sp'
			}
			else mat `covmat'[`r', 1] = `pe'
		}
	}
		
	if `k' == 3 {
		local rowids = "tausq sigmasq covar"
	}
	else {
		if "`cov'" != "" {
			local rowids = "tausq sigmasq"
		}
		else {
			local rowids = "tausq"
		}
	}
	
	if "`cov'" == "commonslope" {
			mat `covmat' = (`covmat' \ J(1, 3, 0))
	}
	if "`cov'" == "commonint"  {
		mat `covmat' = (J(1, 3, 0) \ `covmat')
	}
	if "`cov'" == "freeint"  {
		mat `covmat' = (J(1, 3, .) \ `covmat')
	}
	
	mat rownames `covmat' = `rowids'
	
	*return matrix rosevar = `rosevar' 
	return matrix covmat = `covmat' 
	return local k = `k' 
end

/**************************************************************************************************
							METAPREGCI - CONFIDENCE INTERVALS
**************************************************************************************************/
capture program drop metapregci
program define metapregci, rclass
	#delimit ;
	syntax varlist(min=2 max=4), studyid(varname) [first(varname) es(name) se(name) uci(name) lci(name)
		id(name) rid(varname) regressors(varlist) outplot(string) level(integer 95) by(varname)
		icimethod(string) lcols(varlist) rcols(varlist) mpair mcbnetwork pcbnetwork sortby(varlist) 
		comparative abnetwork general aliasdesign(string) modeles(varname) modellci(varname) modeluci(varname) smooth
		vlist(string asis) cc0(string asis) cc1(string asis)
		];
	#delimit cr
	tempvar uniq event event1 event2 total total1 total2 a b c d idpair
	*gettoken idpair confounders : regressors
	qui {
		tokenize `varlist'
		if "`mcbnetwork'`pcbnetwork'`mpair'" == "" {
			generate `event' = `1'
			generate `total' = `2'
			local depvars "`1' `2'"
		}
		else if "`mcbnetwork'`mpair'" != "" {
			gen `a' = `1'
			gen `b' = `2'
			gen `c' = `3'
			gen `d' = `4'
			local depvars "`1' `2' `3' `4'"
			gen `id' = _n
		}
		else {
			generate `event1' = `1'
			generate `event2' = `2'
			generate `total1' = `3'
			generate `total2' = `3'
			local depvars "`1' `2' `3'"
			gen `id' = _n
		}

		if "`outplot'" == "lor" | "`outplot'" == "lrr" {
			local transform "transform"
		}
		
		if "`outplot'" != "abs" {
			if "`abnetwork'" != "" & "`aliasdesign'" == "" {
				gen `id' = _n
				gen double `es' = .
				gen double `lci' = .
				gen double `uci' = .
			}
			if "`mcbnetwork'`mpair'" != ""   { 
				if strpos("`outplot'", "rr") != 0 {
					//constrained maximum likelihood estimation
					cmlci `a' `b' `c' `d', r(`es') upperci(`uci') lowerci(`lci') alpha(`=1 - `level'*0.01') `transform'
				}
				if strpos("`outplot'", "or") != 0 {
					orccci `a' `b' `c' `d', r(`es') upperci(`uci') lowerci(`lci') level(`level') `mcbnetwork' `mpair' `transform'
				}
			}
			if "`pcbnetwork'" !="" {
				if strpos("`outplot'", "rr") != 0 {
					rrci `event1' `total1' `event2' `total2', r(`es') upperci(`uci') lowerci(`lci') alpha(`=1 - `level'*0.01') icimethod(`icimethod') `transform'
				}
				if strpos("`outplot'", "or") != 0 {
					orccci `event1' `total1' `event2' `total2', r(`es') upperci(`uci') lowerci(`lci') level(`level')  icimethod(`icimethod') `transform'
				}
			}
			if "`comparative'" != "" | "`aliasdesign'" == "comparative"  {
				egen `id' = group(`studyid' `by')
								
				sort `id' `rid'
				by `id': egen `idpair' = seq()

				count
				local Nobs = r(N) /*Check if the number of studies is half*/
				cap assert  mod(`Nobs', 2) == 0 
				if _rc != 0 {
					di as error "More than two observations per study for some studies"
					exit _rc, STATA
				}

				sort `id'  `idpair'
				
				if "`=`studyid'[1]'" != "`=`studyid'[2]'" {
					di as error "Data not properly sorted. `studyid' in row 1 and 2 should be the same. "
					exit _rc, STATA
				}
				
				//headings of the lcols()/rcols() variables, read before the reshape replaces the variable labels
				local hdvars "`lcols' `rcols'"
				local hdvars : list uniq hdvars
				local hdk = 0
				foreach v of local hdvars {
					local ++hdk
					local hdname`hdk' = subinstr("`v'", "_", " ", .)
					local hdname`hdk' = ustrupper(usubstr("`hdname`hdk''", 1, 1)) + usubstr("`hdname`hdk''", 2, .)
					local hdlab`hdk' : variable label `v'
					local hdlab`hdk' = subinstr(`"`hdlab`hdk''"', `"""', "", .)
					if "`hdlab`hdk''" == "" | "`hdlab`hdk''" == "`v'" local hdlab`hdk' "`hdname`hdk''"
				}
				
				widesetup `event' `total' `confounders' , sid(`id') idpair(`idpair') sortby(`sortby')
				local vlist = r(vlist)
				local cc0 = r(cc0)
				local cc1 = r(cc1)
				
				if "`comparative'" != "" | "`aliasdesign'" == "comparative" {
					if strpos("`outplot'", "rr") != 0 {
						rrci `event'1 `total'1 `event'0 `total'0, r(`es') upperci(`uci') lowerci(`lci') alpha(`=1 - `level'*0.01') icimethod(`icimethod') `transform'
					}
					if strpos("`outplot'", "rd") != 0 {
						rdci `event'1 `total'1 `event'0 `total'0, r(`es') upperci(`uci') lowerci(`lci') alpha(`=1 - `level'*0.01') icimethod(`icimethod') 
					}
					if strpos("`outplot'", "or") != 0 {
						orccci `event'1 `total'1 `event'0 `total'0, r(`es') upperci(`uci') lowerci(`lci') level(`level')  icimethod(`icimethod') `transform'
					}
					//several rows per study arm: conditional study estimates from the fixed-study fit (ipd_display)
					if "$metapreg_cond" != "" {
						cap confirm variable _MPC_rr
						if _rc == 0 {
							local mm = cond(strpos("`outplot'", "rr"), "rr", cond(strpos("`outplot'", "or"), "or", "rd"))
							//degenerate studies (no conditional estimate): the observed estimate and CI are kept (marked *)
							if "`transform'" != "" {
								replace `es' = ln(_MPC_`mm') if _MPC_`mm' < .
								replace `lci' = ln(_MPC_`mm'l) if _MPC_`mm' < .
								replace `uci' = ln(_MPC_`mm'u) if _MPC_`mm' < .
							}
							else {
								replace `es' = _MPC_`mm' if _MPC_`mm' < .
								replace `lci' = _MPC_`mm'l if _MPC_`mm' < .
								replace `uci' = _MPC_`mm'u if _MPC_`mm' < .
							}
						}
					}
				}
			}
			
			if "`comparative'" != "" | "`aliasdesign'" == "comparative" {	
					//Rename the varying columns
					local newcc0: label `first' `cc0'
					local newcc1: label `first' `cc1'
				
					foreach v of local vlist {
						rename `v'0 `v'_`cc0'
						label var `v'_`cc0' "`v'_`newcc0'"
						rename `v'1 `v'_`cc1'
						label var `v'_`cc1' "`v'_`newcc1'"
						
						//two-row heading in the plot (metapplot): variable over arm; all-lowercase arm labels are capitalised
						local hdk : list posof "`v'" in hdvars
						if `hdk' > 0 {
							forvalues hda = 0/1 {
								local hdarm "`newcc`hda''"
								if "`hdarm'" == ustrlower("`hdarm'") {
									local hdarm = ustrupper(usubstr("`hdarm'", 1, 1)) + usubstr("`hdarm'", 2, .)
								}
								char `v'_`cc`hda''[metapreg_hdvar] "`v'"
								char `v'_`cc`hda''[metapreg_hdlab] "`hdlab`hdk''"
								char `v'_`cc`hda''[metapreg_hdname] "`hdname`hdk''"
								char `v'_`cc`hda''[metapreg_hdarm] "`hdarm'"
							}
						}
					}
					
					//Add the weights
					
					//contrast weight: 1/(1/I_0 + 1/I_1), the inverse of the summed arm pseudo-variances of the
					//logistic fit (the arm weights I_k are the information about each arm's proportion)
					contrastwt _WT_1 _WT_2, gen(_WT) by(`by')
					replace _WT = 0 if _WT == .

					drop _WT_1  _WT_2
				
				//Remove unnecessary columns
				cap confirm variable `modeles'_1
				if _rc == 0 {
					drop `modeles'_1
					rename `modeles'_2 `modeles'
				}
				
				cap confirm variable `modellci'_1
				if _rc == 0 {
					drop `modellci'_1
					rename `modellci'_2 `modellci'
				}
				
				cap confirm variable `modeluci'_2
				if _rc == 0 {
					drop `modeluci'_1
					rename `modeluci'_2 `modeluci'
				}
								
				//make new lcols		
				foreach lcol of local lcols {
					local lenvar = strlen("`lcol'")
					
					foreach v of local vlist {
						local matchstr = substr("`v'", 1, `lenvar')
						
						if strmatch("`matchstr'", "`lcol'") == 1 {
							continue, break
						}
					}
					
					if strmatch("`matchstr'", "`lcol'") == 1 {
						local lcols_r "`lcols_r' `lcol'_`cc0' `lcol'_`cc1'"
					}
					else {
						local lcols_r "`lcols_r' `lcol'"
					}
				}
				local lcols "`lcols_r'"
				
				//make new rcols
				foreach rcol of local rcols {
					local lenvar = strlen("`rcol'")

					foreach v of local vlist {
						local matchstr = substr("`v'", 1, `lenvar')
						
						if strmatch("`matchstr'", "`rcol'") == 1 {
							continue, break
						}
					}
					
					if strmatch("`matchstr'", "`rcol'") == 1 {
						local rcols_r "`rcols_r' `rcol'_`cc0' `rcol'_`cc1'"
					}
					else {
						local rcols_r "`rcols_r' `rcol'"
					}
				}
				local rcols "`rcols_r'"
				
				//make new sortby
				foreach byv of local sortby {
					local lenvar = strlen("`byv'")

					foreach v of local vlist {
						local matchstr = substr("`v'", 1, `lenvar')
						
						if strmatch("`matchstr'", "`byv'") == 1 {
							continue, break
						}
					}
					
					if strmatch("`matchstr'", "`byv'") == 1 {
						local rcols_r "`sortby_r' `byv'_`cc0' `byv'_`cc1'"
					}
					else {
						local sortby_r "`sortby_r' `byv'"
					}
				}
				local sortyby "`sortby_r'"
				
				//make new depvars		
				foreach depvar of local depvars {
					local lenvar = strlen("`depvar'")

					foreach v of local vlist {
						local matchstr = substr("`v'", 1, `lenvar')
						
						if strmatch("`matchstr'", "`depvar'") == 1 {
							continue, break
						}
					}
					
					if strmatch("`matchstr'", "`depvar'") == 1 {
						local depvars_r "`depvars_r' `depvar'_`cc0' `depvar'_`cc1'"
					}
					else {
						local depvars_r "`depvars_r' `depvar'"
					}
				}
				
				local depvars "`depvars_r'"
				
				//make new indvars
				foreach indvar of local confounders {
					local lenvar = strlen("`indvar'")

					foreach v of local vlist {
						local matchstr = substr("`v'", 1, `lenvar')
						
						if strmatch("`matchstr'", "`indvar'") == 1 {
							continue, break
						}
					}
					
					if strmatch("`matchstr'", "`indvar'") == 1 {
						local indvars_r "`indvars_r' `indvar'_`cc0' `indvar'_`cc1'"
					}
					else {
						local indvars_r "`indvars_r' `indvar'"
					}
				}
				local regressors "`indvars_r'"
				local p: word count `confounders' 
				if `p' == 0 {
					local regressors = " "
				}
			}
		}
		else {
			metapreg_propci `total' `event', p(`es') se(`se') lowerci(`lci') upperci(`uci') icimethod(`icimethod') level(`level')
			gen `id' = _n
			//several rows per study arm: conditional arm estimates from the fixed-study fit (ipd_display)
			if "$metapreg_cond" != "" {
				cap confirm variable _MPC_p
				if _rc == 0 {
					//degenerate rows (no conditional estimate): the observed proportion and its CI are kept
					replace `es' = _MPC_p if _MPC_p < .
					replace `lci' = _MPC_pl if _MPC_p < .
					replace `uci' = _MPC_pu if _MPC_p < .
				}
			}
		}
	}
	if "`rcols'" =="" {
		local rcols = " "
	}
	if "`lcols'" =="" {
		local lcols = " "
	}
	if "`sortby'" == "" {
		local sortby = " "
	}
	return local regressors = "`regressors'"
	return local depvars = "`depvars'"
	return local rcols = "`rcols'"
	return local lcols = "`lcols'"
	return local sortby = "`sortby'"
end
/**************************************************************************************************
							PREG - MAIN REGRESSION 
**************************************************************************************************/
capture program drop preg
program define preg, rclass

	#delimit ;

	syntax varlist(min=3) [if] [in], sid(varname) studyid(varname) use(varname) [
		regexpression(string) regexpression2(string) nu(string) baselevel(passthru) rid(varname)
		regressors(varlist) varx(varname) typevarx(string) comparator(varname) 
		catreg(varlist) contreg(varlist)
		scimethod(string) cov(string)
		level(integer 95)
		DP(integer 2)
		progress
		model(string) modelopts(string asis) outplot(string)
		noMC noCONstant
		interaction	
		comparative mpair mcbnetwork pcbnetwork abnetwork
		aliasdesign(string)
		by(varname) stratify
		GOF nsims(string) link(string) bayesrepsfilename(string asis)
		modeles(varlist) modelse(varname) modellci(varlist) modeluci(varlist) 
		smooth computewt inference(string) refsampling(string) stat(string) at(string asis)
		bayesest(string asis) bayesreps(string asis) prediction
			*];

	#delimit cr
	marksample touse, strok 
	
	//at(): parse the covariate values (all combinations) into $metapreg_atn, $metapreg_atcombo<c>, $metapreg_atlab<c>,
	//$metapreg_atname<c> (row name, e.g. age_20)
	global metapreg_atn 0
	global metapreg_ateq
	global metapreg_atcontrast
	//Bayesian: at() in the general design, continuous covariates only (aggregate data; IPD has no Bayesian route)
	local atbayesok = ("`inference'" == "bayesian") & ("`comparative'`mcbnetwork'`pcbnetwork'`mpair'`abnetwork'`aliasdesign'" == "")
	if `"`at'"' != "" & "`inference'" == "bayesian" & !`atbayesok' {
		di as txt "NOTE: at() with inference(bayesian) is available in the general design only; at() ignored"
	}
	if `"`at'"' != "" & ("`inference'" == "frequentist" | `atbayesok') {
		local atrest = subinstr(`"`at'"', "=", " = ", .)
		local k 0
		while strtrim(`"`atrest'"') != "" {
			gettoken atv atrest : atrest
			gettoken ateq atrest : atrest
			if "`ateq'" != "=" {
				di as error "at(): specify var = (values), e.g. at(age = (20(2)30))"
				exit 198
			}
			gettoken atvals atrest : atrest, match(atpar)
			numlist "`atvals'"
			//the variable must be a covariate of the model (IPD: the split variable's name, e.g. age for agewithin/agebetween)
			local atw = substr("`atv'", 1, 26) + "within"
			if !`: list atv in regressors' & !`: list atw in regressors' {
				local atok
				foreach r of local regressors {
					if substr("`r'", -6, .) == "within" local atok "`atok' `=substr("`r'", 1, strlen("`r'") - 6)'"
					else if substr("`r'", -7, .) != "between" local atok "`atok' `r'"
				}
				di as error "at(): `atv' is not a covariate of the model; covariates: `=strtrim("`atok'")'"
				exit 111
			}
			if "`inference'" == "bayesian" & !`: list atv in contreg' {
				di as error "at(): with inference(bayesian), `atv' must be a continuous covariate of the model"
				exit 198
			}
			local ++k
			local atname`k' "`atv'"
			local atlist`k' "`r(numlist)'"
		}
		local ncombo 1
		local combo1 ""
		forvalues j = 1(1)`k' {
			local newn 0
			forvalues c = 1(1)`ncombo' {
				foreach v of local atlist`j' {
					local ++newn
					local new`newn' "`combo`c'' `atname`j''=`v'"
				}
			}
			forvalues c = 1(1)`newn' {
				local combo`c' "`new`c''"
			}
			local ncombo `newn'
		}
		forvalues c = 1(1)`ncombo' {
			local atc = strtrim("`combo`c''")
			global metapreg_atcombo`c' "`atc'"
			global metapreg_atlab`c' = subinstr(subinstr("`atc'", " ", ", ", .), "=", " = ", .)
			local nm = subinstr(subinstr(subinstr(subinstr("`atc'", " ", "_", .), "=", "_", .), ".", "p", .), "-", "m", .)
			global metapreg_atname`c' = substr("`nm'", 1, 32)
			//display: one covariate -> header "age", rows " 20" (as the levels of a covariate); several -> header "at"
			if `k' == 1 {
				local vl = subinstr(subinstr(subinstr("`atc'", "`atname1'=", "", 1), ".", "p", .), "-", "m", .)
				global metapreg_atrow`c' = substr("_`vl'", 1, 32)
			}
			else {
				global metapreg_atrow`c' "${metapreg_atname`c'}"
			}
		}
		global metapreg_ateq = cond(`k' == 1, substr("`atname1'", 1, 32), "at")
		global metapreg_atn `ncombo'
		//general design: the first at() value is the reference of RD, RR and OR (as the base level of a categorical covariate)
		if `ncombo' > 1 & "`comparative'`mcbnetwork'`pcbnetwork'`mpair'`abnetwork'`aliasdesign'" == "" & !inlist("`model'", "hexact", "crbetabin") {
			global metapreg_atcontrast 1
		}
	}
	
	tempvar event nonevent total invtotal predevent ill iw insample
	tempname coefmat coefvar testlr V logodds absout absoutp rrout rdout orout nltestRR nltestRD nltestOR  ///
			 hetout mctest absexact newobs matgof popabsout poprrout poplrrout poporout poplorout ///
			 rosevar covmat rawest rawestp coeflor coefor lorci exactabsout exactorout ///
			 exactlorout lnrho bayestest  bayesstats poprdout
	
	tokenize `varlist'
	local event = "`1'"
	local nonevent = "`2'"
	local total = "`3'"
	
	//fit the model
	if "`progress'" != "" {
		local echo noi
	}
	else {
		local echo qui
	}
	//Just initialize
	if "`mpair'" != "" {
		local first "`varx'"
	}
	else {
		gettoken first confounders : regressors
	}
	local p: word count `regressors'

	//Covariate of the random treatment effect (study slope): centred -0.5/+0.5 (default) or 0/1 (coding(indicator))
	tempvar zslope
	local slopevar
	if ("`comparative'`mpair'" != "") & !inlist("`cov'", "", "commonslope") & ("$metapreg_coding" == "centred") {
		//readable name (shows in var()/cov() of the fit and in estimates replay); tempvar if the name is taken
		local zsname = substr("`first'", 1, 30) + "_c"
		cap confirm new variable `zsname'
		if _rc == 0 local zslope "`zsname'"
		qui gen double `zslope' = 2.`first' - $metapreg_zshift
		local slopevar "slopevar(`zslope')"
	}
	
	
	if "`mcbnetwork'`pcbnetwork'" != "" {		
		tokenize `regexpression'
		local one "`1'"
		local two "`2'"
		local three "`3'"
		
		if "`interaction'" != "" {
			tokenize `one', parse("#")
			tokenize `1', parse(".")
			local ipair "`3'"
			
			tokenize `two', parse(".")
			local index "`3'"
		}
		else {
			tokenize `two', parse(".")
			local ipair "`3'"
		
			tokenize `three', parse(".")
			local index "`3'"
		}
	}
	
	//Which outcome to model
	if "`link'" == "loglog" & "`model'" != "crbetabin" {
		local outcome "`nonevent'"
	}
	else {
		local outcome "`event'"
	}
	
	if "`inference'" == "frequentist" {
	`echo' fitmodel_frequentist `outcome' `total' if `touse', `modelopts' model(`model') regexpression(`regexpression') ///
		sid(`sid') studyid(`studyid') level(`level') nested(`first') `abnetwork' `comparative' `mpair' cov(`cov') ///
		link(`link') p(`p')  `progress' `interaction' `slopevar'
	}
	//Bayesian prediction: a pseudo-study (a copy of every row with a new study id and no data: 0 trials / ~0 exposure)
	//gets a study effect drawn from its prior given the hyperparameters, i.e. a new study; its _mu (trials set to 1) is the
	//predicted proportion per row -> postsim__pnew_<rid> in the bayespredict file. The pseudo rows are dropped after.
	//Bayesian: continuous covariates centred at their means for the fit and its bayespredict calls (mixing; mu is then the
	//value at the covariate means, as are the rows of the categorical covariates); restored after the predictions
	global metapreg_bcentered
	local bcentvars
	if "`inference'" == "bayesian" & "`contreg'" != "" {
		foreach c of local contreg {
			cap confirm numeric variable `c'
			if _rc continue
			tempvar bcopy_`c'
			qui gen double `bcopy_`c'' = `c'
			qui summ `c' $metapreg_mwt if `touse', meanonly
			local bcm = r(mean)
			global metapreg_bcmean_`c' = `bcm'
			qui recast double `c'
			qui replace `c' = `c' - `bcm'
			local bcentvars "`bcentvars' `c'"
		}
		global metapreg_bcentered "`bcentvars'"
	}
	
	tempvar bpseudo
	local bpsflag 0
	if "`inference'" == "bayesian" & "`model'" == "bayesrandom" & "`prediction'" != "" & inlist("`link'", "logit", "log") {
		local bpsflag 1
		qui {
			expand 2 if `touse', gen(`bpseudo')
			sum `sid' if `touse', meanonly
			replace `sid' = r(max) + 1 if `bpseudo'
			replace `outcome' = 0 if `bpseudo'
			if "`link'" == "log" {
				recast double `total'
				replace `total' = 1e-8 if `bpseudo'
			}
			else replace `total' = 0 if `bpseudo'
		}
	}
	else qui gen byte `bpseudo' = 0
	
	global metapreg_bpseudo `bpsflag'
	if "`inference'" == "bayesian" {
	`echo' fitmodel_bayesian `outcome' `total' if `touse', `modelopts' model(`model') regexpression(`regexpression') ///
		sid(`sid') studyid(`studyid') level(`level') nested(`first') `abnetwork' `comparative' `mpair' cov(`cov') ///
		link(`link') p(`p')  bayesest(`bayesest')  refsampling(`refsampling') `progress' `interaction' `slopevar'
	}
	
	//Returned model	
	local getmodel = r(model)
	//Bayesian cov(independent), centred: the treatment effect is the free parameter {events:b_varx} (see fitmodel_bayesian)
	global metapreg_bxfrom "`r(bxfrom)'"
	global metapreg_bxto "`r(bxto)'"
	estimates store metapreg_modest
	local lnvar = r(lnvar)
	local sd = r(sd)
	
	//Frequentist: warn when the fit is degenerate (missing or very large standard errors), e.g. sparse/zero-event data
	if "`inference'" == "frequentist" & "`model'" != "hexact" & "`getmodel'" != "hexact" {
		cap mata: st_local("degenerate", strofreal(metapreg_degenerate()))
		if "`degenerate'" == "1" {
			di as txt _n "NOTE: The frequentist fit looks degenerate: the standard errors of some fixed-effect estimates could not be"
			di as txt "      estimated or are very large (> 10 on the link scale). This is typical of sparse or zero-event data."
			di as txt "      The estimates and intervals below are unreliable; consider inference(bayesian) or model(hexact)."
		}
	}
	
	qui {
		replace _ESAMPLE = e(sample) 
		replace `use' = 1 if (_ESAMPLE == 1)
	}
	
	local mdf = .

	if "`inference'" == "bayesian" {
		gen `insample' = e(sample) 
		
		gsort -`insample' `bpseudo' `rid' `varx'
		if `bpsflag' qui replace `total' = 1 if `bpseudo'
		//Generate the predictions
		qui bayespredict {_mu} if e(sample), saving("`bayesreps'", replace) rseed(1) 
		//at(): predictions with the covariates set to the at() values (centred as in the fit), same posterior draws
		//-> paired across the values; one file per value, summarised with the other summaries below
		if "$metapreg_atn" != "" & "$metapreg_atn" != "0" {
			forvalues c = 1(1)$metapreg_atn {
				//saved as the main predictions (bayespredict adds .dta/.ster); erased after the summaries
				local batf`c' "`bayesreps'_at`c'"
				local natkeep 0
				foreach atpair of global metapreg_atcombo`c' {
					gettoken atv atval : atpair, parse("=")
					local atval = subinstr("`atval'", "=", "", 1)
					local atm 0
					if `: list atv in bcentvars' local atm = ${metapreg_bcmean_`atv'}
					local ++natkeep
					tempvar batkeep`natkeep'
					local batvar`natkeep' "`atv'"
					qui clonevar `batkeep`natkeep'' = `atv'
					qui replace `atv' = `atval' - `atm' if `insample' & !`bpseudo'
				}
				qui bayespredict {_mu} if e(sample) & !`bpseudo', saving("`batf`c''", replace) rseed(1)
				forvalues k = 1(1)`natkeep' {
					qui replace `batvar`k'' = `batkeep`k''
					drop `batkeep`k''
				}
			}
		}
		if `bpsflag' {
			//pseudo rows: positions N+k mirror the real rows k -> postsim__pnew_<k> (postsim_bayesian numbers the
			//rows 1..N in the same order: -insample rid varx)
			qui count if `insample' & !`bpseudo'
			local bN = r(N)
			preserve
			qui use "`bayesreps'", clear
			forvalues k = 1(1)`bN' {
				local kp = `bN' + `k'
				qui gen double postsim__pnew_`k' = min(_mu1_`kp', 1)
				qui drop _mu1_`kp'
				cap drop _ysim1_`kp'
			}
			qui save "`bayesreps'", replace
			restore
			//the pseudo rows stay until after the weights' bayespredict (it needs the pseudo-study's levels in the data)
		}
	}
	else {
		local predcmd = e(predict)
		
		mat `coefmat' = e(b)
		mat `coefvar' = e(V)
		
		local DF = e(N) -  e(k)
		local mdf = e(df) //mdf = 0 if saturated model
	}
	
	if "`computewt'" !="" {
		qui {
			if "`model'" == "random" {
				//if random, needs atleast 7 studies to run predict command
				count
				local nobs = r(N)
				if ((`nobs' < 7) & ("`model'" == "random")) {
					local multipler = int(ceil(7/`nobs'))
					expand `multipler', gen(`newobs')
				}
			}
			
			if "`model'" == "cbbetabin" {
				predictnl `predevent' = invlogit(xb() - _b[_cons])*`total'
			}
			else if "`model'" == "crbetabin" {
				predict `predevent', n
			}
			else if strpos("`model'", "bayes") == 1 {
				bayespredict `predevent', mean rseed(1) 
				if `bpsflag' drop if `bpseudo'
			}
			else if "`predcmd'" == "poisso_p" {
				predict `predevent', n
			}
			else {
				//melogit | meqrlogit | binreg | mepoisson
				predict `predevent', mu
			}
	
			if "`model'" == "random" {
				//Revert to original data if filler data was generated
				if (`nobs' < 7)  {
					keep if !`newobs'
				}
			}
					
			//compute the weight
			gen `iw' = `total'*(`predevent'/`total')*(1 - `predevent'/`total') if  `predevent' !=`total'
			replace `iw' = `total' if  `predevent'==`total'  

		
			//compute the relative weight
			sum `iw' if (_ESAMPLE == 1 /*& mu == 1*/)
			local W = r(sum)
			
			//compute the weights
			replace _WT = (`iw'/`W')*100 if (_ESAMPLE == 1 /*& mu == 1*/) & (_WT == .) & (`iw' != .)
		}
	}
	if `bpsflag' qui drop if `bpseudo'
	foreach c of local bcentvars {
		qui replace `c' = `bcopy_`c''
	}
		
	//FE 
	local BHET = .
	local P_BHET = .
	local DF_BHET = .
	local MLdiff  = .
	local BF  = .
	local postprob = .

	if "`getmodel'" == "random" {
		local BHET = e(chi2_c)
		local P_BHET = e(p_c)
		if "`abnetwork'" == "" {
			local DF_BHET = 1
		}
		else {
			local DF_BHET = 2
		}
		
		capture estcovar, bmatrix(`coefmat') cov(`cov') predcmd(`predcmd') level(`level') sid(`sid') varx(`first') `abnetwork' `slopevar'
		local DF_BHET = r(k)
		//p missing from the fit when the LR statistic is 0 (variance(s) estimated at 0): one variance -> chibar2(01),
		//P(chibar2 >= 0) = 1; more -> chi2(df), as the fit's conservative test
		if `P_BHET' >= . & `BHET' < . {
			if `DF_BHET' == 1 | `DF_BHET' >= . local P_BHET = cond(`BHET' <= 0, 1, 0.5*chi2tail(1, `BHET'))
			else local P_BHET = chi2tail(`DF_BHET', max(`BHET', 0))
		}
		mat `covmat' = r(covmat)  //var-cov matrix

		mat colnames `covmat' = Mean Lower Upper
	}
	else if "`getmodel'" == "crbetabin" {
		local BHET = e(chi2_c)
		local P_BHET = `=chi2tail(1, e(chi2_c))*0.5'
		local DF_BHET = 1
		local SIGMA = e(sigma)
		
		qui nlcom (rho:_b[/lnsigma]), level(`level')
		mat `covmat' = r(table)
		mat `covmat' = (exp(`covmat'[1,1]), exp(`covmat'[5,1]), exp(`covmat'[6,1]))
		mat rownames `covmat' = Sigma
		mat colnames `covmat' = Mean Lower Upper
	}
	else if "`getmodel'" == "cbbetabin" {
		//obtain ln rho  = ln (1/(1 + alpha + beta))
		qui {		
			margins , expression(-xb() - _b[_cons]) at(mu==1) 
			
			margins , expression(ln(1/(1 + exp(xb()) + exp(_b[_cons])))) at(mu==1) 

			mat `lnrho' = r(table)

			//fit the fixed effects model, to test if overdispersion
			fitmodel_frequentist `outcome' `total' if `touse' & mu == 1, `modelopts' model(fixed) regexpression(`regexpression2') ///
				sid(`sid')  level(`level') nested(`first') `abnetwork' `comparative' `mpair' cov(`cov') link(`link') p(`p') `progress' 	
				
			estimates store metapreg_Null
			
			//LR test the model
			capture lrtest metapreg_modest metapreg_Null, force
			if _rc == 0 {
				local BHET = r(chi2)
				local P_BHET = `=chi2tail(1, `BHET')*0.5'
				local SIGMA = exp(`lnrho'[1,1])
				local DF_BHET = 1
			}
			estimates drop metapreg_Null
		}		
	}
	else if "`getmodel'" == "bayesrandom" {	
		tempfile bayesfixedest
		local bayesfixedest = subinstr("`bayesfixedest'", ".tmp", ".dta", 1)
		
		if "`cov'" == "freeint" {
			tempvar holder
			my_ncod `holder', oldvar(`studyid')
			
			drop `studyid'
			gen `studyid' = `holder'

			local neoregexpression "`regexpression' i.`studyid'"
		}
		else {
			local neoregexpression "`regexpression'"
		}
		qui fitmodel_bayesian `outcome' `total' if `touse', `modelopts' model(bayesfixed) regexpression(`neoregexpression') ///
			sid(`sid') studyid(`studyid') level(`level') nested(`first') `abnetwork' `comparative' `mpair' cov(`cov') link(`link') p(`p')  ///
			bayesest(`bayesfixedest')  refsampling(`refsampling') `progress' `interaction'
		
		qui estimates store metapreg_Null
		
		capture bayestest model metapreg_modest metapreg_Null
		
		if _rc == 0 {
			mat `bayestest' = r(test)
			local MLdiff = `bayestest'[2,2] - `bayestest'[1,2] //Difference in marginal likelihood
			local postprob = `bayestest'[1,4]  // posterior prob of the model
		}
		
		capture bayesstats ic  metapreg_Null metapreg_modest 
		if _rc == 0 {
			mat `bayesstats' = r(ic)
			local BF = `bayesstats'[2,4] //log Bayes factor
		}
		estimates drop metapreg_Null
		rm "`bayesfixedest'" 
	}
	
	//FE
	local TAU21 = 0
	local TAU22 = 0
	local ISQ1 = .
	local ISQ2 = .
	local rho = .
	
	if "`getmodel'" == "random" {
	
		local npar = colsof(`coefmat')
		if "`predcmd'" == "meqrlogit_p" {
			local scalefn "exp"
			local scalepow "2"
		}
		else {
			local scalepow "1"
		}
		
		if "`abnetwork'`cov'" == "" {
			local TAU21 = `covmat'[1, 1] //Between study variance	1
			local TAU22 = 0
		}
		if "`abnetwork'`cov'" != ""  {
			local TAU21 = `covmat'[1, 1]
			local TAU22 = `covmat'[2, 1]
		}
		if "`cov'" == "unstructured" {
			local rho = `covmat'[3, 1]/sqrt(`covmat'[2, 1]*`covmat'[1, 1])		  
		}
	}
	
	if "`getmodel'" == "bayesrandom" {
		qui estimate restore metapreg_modest
		
		if `lnvar' {
			local parmsigma2 = `"(exp({lnsigma})^2)"'
			local parmtau2 = `"(exp({lntau})^2)"'
		}
		else if `sd' {
			local parmsigma2 = `"({sigma}^2)"'
			local parmtau2 = `"({tau}^2)"'
		}
		else  {
			local parmsigma2 = `"{sigmasq}"'
			local parmtau2 = `"{tausq}"'
		}
		
		if "`abnetwork'`cov'" == "" {
			qui bayesstats summary `parmtau2'
			mat `covmat' = r(summary)
		
			local TAU21 = `covmat'[1, 4] //Median Between study variance	1
			local TAU22 = 0
		}
		else if "`abnetwork'" != "" |  "`cov'" == "independent" {
			#delimit ;
			qui bayesstats summary `parmtau2' `parmsigma2'
				(isq1:`parmtau2'/(`parmtau2' + `parmsigma2'))
				(isq2:`parmsigma2'/(`parmtau2' + `parmsigma2'))
			;
			#delimit cr	
			mat `covmat' = r(summary) //Take medians
			local TAU21 = `covmat'[1, 4] 
			local TAU22 = `covmat'[2, 4] 
			local ISQ1 = `covmat'[3, 4]*100
			local ISQ2 = `covmat'[4, 4]*100 
		}
		else if (("`cov'" == "commonint") | ("`cov'" == "freeint")) {	
			qui bayesstats summary `parmsigma2'
			mat `covmat' = r(summary)
			local dim :colsof(`covmat')
			mat `covmat' = J(1, `dim', 0) \ `covmat'
			mat rownames `covmat' = `parmtau2' `parmsigma2'
			
			if "`cov'" == "commonint" {
				local TAU21 = 0
			}
			else {
				local TAU21 = .
			}
			local TAU22 = `covmat'[2, 4] //Median Between study variance	2
		}
		else if "`cov'" == "commonslope" {
			qui bayesstats summary `parmtau2'
			mat `covmat' = r(summary)
		
			local TAU21 = `covmat'[1, 4] //Median Between study variance	1
			local TAU22 = 0
			
			local dim :colsof(`covmat')
			mat `covmat' = `covmat' \ J(1, `dim', 0) 
			mat rownames `covmat' = `parmtau2' `parmsigma2'
		}
		else if "`cov'" == "unstructured" {			
			#delimit ;
			qui bayesstats summary 
				{Sigma_1_1} 
				{Sigma_2_2} 
				(rho:{Sigma_2_1}/sqrt({Sigma_2_2}*{Sigma_1_1}))
				(isq1:{Sigma_1_1}/({Sigma_1_1} + {Sigma_2_2}))
				(isq2:{Sigma_2_2}/({Sigma_1_1} + {Sigma_2_2}))
			;
			#delimit cr

			mat `covmat' = r(summary)	//Take medians			
			local TAU21 = `covmat'[1, 4]
			local TAU22 = `covmat'[2, 4]			
			local rho = `covmat'[3, 4]
			local ISQ1 = `covmat'[4, 4]*100
			local ISQ2 = `covmat'[5, 4]*100  
		}
	}

	if (`p' == 0) & (strpos("`getmodel'",  "random") != 0) & ("`pcbnetwork'`mcbnetwork'" == "") & "`link'" == "logit" {
		/*Compute I2*/				
		qui gen `invtotal' = 1/`total'
		qui summ `invtotal' if `touse'
		
		local avgN = r(mean)
		if (strpos("`getmodel'",  "bayes") != 0) {
			qui bayesstats summary {`event':mu}
			mat `coefmat' = r(summary)
			local Esigma = (exp(`TAU21'*0.5 + `coefmat'[1, 4]) + exp(`TAU21'*0.5 - `coefmat'[1, 4]) + 2) * `avgN'
		}
		else {
			local Esigma = (exp(`TAU21'*0.5 + `coefmat'[1, 1]) + exp(`TAU21'*0.5 - `coefmat'[1, 1]) + 2) * `avgN'
		}		
		local ISQ1 = `TAU21'/(`Esigma' + `TAU21')*100	
	}
	if ("`abnetwork'`cov'" != "") & ("`cov'" != "commonslope") & (strpos("`getmodel'",  "random") != 0) {
		local ISQ1 = `TAU21'/(`TAU21' + `TAU22')*100
		local ISQ2 = `TAU22'/(`TAU21' + `TAU22')*100		
	}
		
	//Raw estimates in logit/cloglog/loglog scale
	if "`inference'" == "frequentist" {
		cap freqsummary, event(`event') total(`total') studyid(`studyid') estimates(metapreg_modest) ///
			`interaction' catreg(`catreg') contreg(`contreg') level(`level') model(`getmodel') scimethod(`scimethod')  ///
			varx(`varx') typevarx(`typevarx') by(`by') regexpression(`regexpression') ///
			`mcbnetwork' `comparative' `pcbnetwork' `abnetwork' `stratify' `mpair'  ///
			comparator(`comparator') link(`link')  total(`total') 
			
		mat `rawest' = r(outmatrix)
		mat `exactabsout' = r(exactabsout)
			
		//Conditional ABS
		estp, rawestmat(`rawest') link(`link') scimethod(`scimethod') model(`getmodel')
		mat `absout' = r(outmatrix)
	}
	else {
		//Conditional odds/abs
		cap bayessummary, event(`event') total(`total') studyid(`studyid') estimates(metapreg_modest) ///
			`interaction' catreg(`catreg') contreg(`contreg') level(`level') model(`getmodel') scimethod(`scimethod')  ///
			varx(`varx') typevarx(`typevarx') by(`by') regexpression(`regexpression') ///
			`mcbnetwork' `comparative' `pcbnetwork' `abnetwork' `stratify' `mpair'  ///
			comparator(`comparator') link(`link') cov(`cov')
		
		mat `rawest' = r(loddsout)
		if "`r(exactabsout)'" != "" mat `exactabsout' = r(exactabsout)
		mat `absout' = r(absout)
	}
		
	//Population abs
	if "`getmodel'" != "hexact" & "`getmodel'" != "crbetabin"  {
		//simulations ABS
		if "`inference'" == "frequentist" {
			cap noi qui postsim_frequentist, event(`event') total(`total') orderid(`rid') studyid(`studyid') todo(p) estimates(metapreg_modest) rawest(`rawest') ///
				level(`level')  model(`getmodel')  by(`by') `comparative' `interaction' `abnetwork' `mpair' catreg(`catreg')  ///
				modeles(`modeles') modellci(`modellci') modeluci(`modeluci') `stratify' ///
				`mcbnetwork' varx(`varx') cov(`cov') nsims(`nsims') link(`link') p(`p') 
		}
		if "`inference'" == "bayesian" {
			cap postsim_bayesian, event(`event') total(`total') orderid(`rid') studyid(`studyid') todo(p) estimates(metapreg_modest) rawest(`rawest') ///
				level(`level')  model(`getmodel')  by(`by') `comparative' `interaction' `abnetwork' `mpair' catreg(`catreg')  ///
				modeles(`modeles') modellci(`modellci') modeluci(`modeluci') `stratify' ///
				`mcbnetwork' varx(`varx') cov(`cov') nsims(`nsims') link(`link') p(`p')  bayesreps(`bayesreps')
		}
		
		mat `popabsout' = r(outmatrix)
	}

	//Comparative summaries
	local rrsuccess 0
	if "`catreg'" != "" | "`typevarx'" == "i" | "$metapreg_atcontrast" != "" {
		if "`inference'" == "frequentist" {
			cap noi qui freqestr, event(`event') total(`total') studyid(`studyid') estimates(metapreg_modest)  catreg(`catreg') ///
				level(`level') comparator(`comparator') `interaction' scimethod(`scimethod') ///
				varx(`varx') typevarx(`typevarx') by(`by') `mcbnetwork' `pcbnetwork' `mpair' ///
				`comparative' `abnetwork' aliasdesign(`aliasdesign') `stratify' model(`getmodel')  ///
				regexpression(`regexpression') `baselevel' link(`link') inference(`inference') cov(`cov')
		}
		else {
			cap noi qui bayesestr, event(`event') catreg(`catreg') ///
				level(`level') comparator(`comparator') `interaction' scimethod(`scimethod') ///
				varx(`varx') typevarx(`typevarx') by(`by') `mcbnetwork' `pcbnetwork'  `mpair' ///
				`comparative' `abnetwork' `stratify' model(`getmodel') cov(`cov') ///
				regexpression(`regexpression') `baselevel' link(`link') sid(`studyid') contreg(`contreg')
		}	
			
		if _rc == 0 {
			if "`getmodel'" != "hexact" {
				mat `rrout' = r(rroutmatrix)
				mat `rdout' = r(rdoutmatrix)
				mat `orout' = r(oroutmatrix)
								
				if "`inference'" == "frequentist" {
					local inltest = r(inltest)
					if "`inltest'" == "yes" {
						mat `nltestRR' = r(nltestRR) //if RR by groups are equal
						mat `nltestRD' = r(nltestRD) //if RD by groups are equal
						mat `nltestOR' = r(nltestOR) //if RR by groups are equal
					}
				}
				if "`getmodel'" != "crbetabin" & ("`catreg'" != "" | "`typevarx'" == "i") {
					//simulations
					if "`inference'" == "frequentist" {						 
						cap noi qui postsim_frequentist, event(`event') total(`total') orderid(`rid') studyid(`studyid') todo(r) estimates(metapreg_modest) rawest(`rawest') rrout(`rrout') ///
							level(`level')  model(`getmodel')  by(`by') `comparative' `interaction' `abnetwork' `mpair' catreg(`catreg')  ///
							modeles(`modeles') modellci(`modellci') modeluci(`modeluci') `stratify' ///
							`mcbnetwork' varx(`varx') cov(`cov') nsims(`nsims') link(`link') p(`p') 	 
					
					}
					if "`inference'" == "bayesian" {
						cap  postsim_bayesian ,  event(`event') total(`total') orderid(`rid') studyid(`studyid') todo(r) estimates(metapreg_modest) rawest(`rawest') rrout(`rrout') ///
							level(`level')  model(`getmodel')  by(`by') `comparative' `interaction' `abnetwork' `mpair' catreg(`catreg')  ///
							modeles(`modeles') modellci(`modellci') modeluci(`modeluci') `stratify' ///
							`mcbnetwork' varx(`varx') cov(`cov') nsims(`nsims') link(`link') p(`p') bayesreps(`bayesreps')
					}
					
					mat `poprrout' = r(rroutmatrix)
					mat `poprdout' = r(rdoutmatrix)
					mat `poplrrout' = r(lrroutmatrix)
					mat `poporout' = r(oroutmatrix)
					mat `poplorout' = r(loroutmatrix)
					
				}
			}
			else {
				mat `exactorout' = r(exactorout)
				mat `exactlorout' = r(exactlorout)
			}
			
			local rrsuccess 1
		}
	}
	
	//Summaries of the included studies at values of covariates (at(), parsed above): per combination the covariates
	//are set to the values for the prediction only (study effects drawn given the observed data); the Overall row of
	//each summary is added as a row "_:<name>" (e.g. age_20) on top of the table, like the levels of a covariate.
	//Comparative designs: the population-averaged at() rows are not implemented (the arm simulation has no at()
	//pass: tempvars "not found", then a conformability error in the tables) -> conditional at() rows only, NOTE
	local atpop = ("`comparative'`mpair'`mcbnetwork'`pcbnetwork'`abnetwork'" == "")
	if "$metapreg_atn" != "0" & "$metapreg_atn" != "" & !`atpop' {
		noi di as txt "NOTE: at() in this design: conditional rows only (no population-averaged rows at the values)"
	}
	if "$metapreg_atn" != "0" & !inlist("`getmodel'", "hexact", "crbetabin") & `atpop' {
		tempname atm atp atrr atrd atlrr ator atlor
		foreach m in p rr rd lrr or lor {
			cap mat drop `at`m''
		}
		//Mean column of these rows: mean of the simulations (the model-based mean is at the observed values)
		global metapreg_atrun 1
		//general design: keep the draws of each at() Overall summary (same parameter draws, seed(1)), for the contrasts
		local atdraws = ("$metapreg_atcontrast" != "")
		if `atdraws' mata: metapreg_atdraws_clear()
		forvalues c = 1(1)$metapreg_atn {
			local atc "${metapreg_atcombo`c'}"
			local atnm "${metapreg_atname`c'}"
			if `atdraws' global metapreg_atcur `c'
			if "`inference'" == "frequentist" {
				cap noi qui postsim_frequentist, event(`event') total(`total') orderid(`rid') studyid(`studyid') todo(p) estimates(metapreg_modest) rawest(`rawest') ///
					level(`level')  model(`getmodel')  by(`by') `comparative' `interaction' `abnetwork' `mpair' catreg(`catreg')  ///
					modeles(`modeles') modellci(`modellci') modeluci(`modeluci') `stratify' ///
					`mcbnetwork' varx(`varx') cov(`cov') nsims(`nsims') link(`link') p(`p') at(`atc')
			}
			else {
				//Bayesian: the predictions at the at() values (bayespredict above)
				cap noi qui postsim_bayesian, event(`event') total(`total') orderid(`rid') studyid(`studyid') todo(p) estimates(metapreg_modest) rawest(`rawest') ///
					level(`level')  model(`getmodel')  by(`by') `interaction' catreg(`catreg')  ///
					modeles(`modeles') modellci(`modellci') modeluci(`modeluci') `stratify' ///
					varx(`varx') cov(`cov') nsims(`nsims') link(`link') p(`p')  bayesreps(`batf`c'')
			}
			if _rc == 0 {
				mat `atm' = r(outmatrix)
				mat `atm' = `atm'[rowsof(`atm'), 1...]
				mat rownames `atm' = _:`atnm'
				mat `atp' = nullmat(`atp') \ `atm'
			}
			global metapreg_atcur
			if `rrsuccess' & "`getmodel'" != "crbetabin" & !`atdraws' {
				cap noi qui postsim_frequentist, event(`event') total(`total') orderid(`rid') studyid(`studyid') todo(r) estimates(metapreg_modest) rawest(`rawest') rrout(`rrout') ///
					level(`level')  model(`getmodel')  by(`by') `comparative' `interaction' `abnetwork' `mpair' catreg(`catreg')  ///
					modeles(`modeles') modellci(`modellci') modeluci(`modeluci') `stratify' ///
					`mcbnetwork' varx(`varx') cov(`cov') nsims(`nsims') link(`link') p(`p') at(`atc')
				if _rc == 0 {
					foreach m in rr rd lrr or lor {
						cap mat `atm' = r(`m'outmatrix)
						if _rc continue
						mat `atm' = `atm'[rowsof(`atm'), 1...]
						mat rownames `atm' = _:`atnm'
						mat `at`m'' = nullmat(`at`m'') \ `atm'
					}
				}
			}
		}
		global metapreg_atrun
		if "`inference'" == "bayesian" {
			forvalues c = 1(1)$metapreg_atn {
				cap erase "`batf`c''.dta"
				cap erase "`batf`c''.ster"
			}
		}
		//contrasts of the at() values against the first, from the kept draws (reference row: RR 1, RD 0)
		if `atdraws' & `rrsuccess' {
			cap noi mata: metapreg_atcontrast($metapreg_atn, `level', "`atrr' `atrd' `atlrr' `ator' `atlor'")
			local atcrc = _rc
			local atrn
			forvalues c = 1(1)$metapreg_atn {
				local atrn "`atrn' _:${metapreg_atname`c'}"
			}
			foreach m in rr rd lrr or lor {
				//failed: empty rows (the tables keep their shape)
				if `atcrc' mat `at`m'' = J($metapreg_atn, 11, .)
				mat rownames `at`m'' = `atrn'
				mat colnames `at`m'' = Mean SE Median Lower Upper Simulation_size Pred_median Pred_25 Pred_75 Pred_lower Pred_upper
			}
			cap mata: metapreg_atdraws_clear()
		}
		foreach pair in "p popabsout" "rr poprrout" "rd poprdout" "lrr poplrrout" "or poporout" "lor poplorout" {
			gettoken m mat : pair
			local mat = strtrim("`mat'")
			cap confirm matrix `at`m''
			if _rc continue
			cap confirm matrix ``mat''
			//no other rows (e.g. at() only, no categorical covariates): the at() rows alone
			if _rc {
				if "`m'" != "p" mat ``mat'' = `at`m''
				continue
			}
			if colsof(`at`m'') > colsof(``mat'') mat `at`m'' = `at`m''[1..., 1..`=colsof(``mat'')']
			if colsof(`at`m'') != colsof(``mat'') continue
			//on top, as in the conditional summaries (continuous covariates first)
			mat ``mat'' = `at`m'' \ ``mat'' 
		}
	}
	
	//Smooth estimates
	//simulations
	if "`smooth'" != "" {
		if "`inference'" == "frequentist" {
		cap noi qui postsim_frequentist, event(`event') total(`total') orderid(`rid') studyid(`studyid') todo(smooth) estimates(metapreg_modest) rawest(`rawest') rrout(`rrout') ///
							level(`level')  model(`getmodel')  by(`by') `comparative' `interaction' `abnetwork' `mpair' catreg(`catreg')  ///
							modeles(`modeles') modellci(`modellci') modeluci(`modeluci') `stratify' ///
							`mcbnetwork' varx(`varx') cov(`cov') nsims(`nsims') link(`link') p(`p') outplot(`outplot') stat(`stat')
		}
		if "`inference'" == "bayesian" {
		cap postsim_bayesian, event(`event') total(`total') orderid(`rid') studyid(`studyid') todo(smooth) estimates(metapreg_modest) rawest(`rawest') rrout(`rrout') ///
							level(`level')  model(`getmodel')  by(`by') `comparative' `interaction' `abnetwork' `mpair' catreg(`catreg')  ///
							modeles(`modeles') modellci(`modellci') modeluci(`modeluci') `stratify' ///
							`mcbnetwork' varx(`varx') cov(`cov') nsims(`nsims') link(`link') p(`p') outplot(`outplot') bayesreps(`bayesreps') stat(`stat')
		}	
	}
	//===================================================================================
	//Return the matrices
	//cov(commonslope): one variance component (sigma2 = 0 by assumption), reported as the general design
	//cov(freeint): fixed study intercepts, no tau2 and no shares: only sigma2
	if "`cov'" == "freeint" & "`abnetwork'" == "" {
		if "`inference'" == "bayesian" {
			mat `hetout' = (`MLdiff', `BF', `postprob', `TAU22')
			mat colnames `hetout' = Delta_ML log(BF) Post_Prob sigma2
		}
		else {
			mat `hetout' = (`DF_BHET', `BHET' ,`P_BHET', `TAU22')
			mat colnames `hetout' = DF Chisq p sigma2
		}
	}
	else if "`abnetwork'" != "" | ("`cov'" != "" & "`cov'" != "commonslope") {
		if "`inference'" == "bayesian" {
			if "`cov'" == "unstructured" {
				mat `hetout' = (`MLdiff', `BF', `postprob', `TAU21', `TAU22', `rho', `ISQ1', `ISQ2')
				mat colnames `hetout' = Delta_ML log(BF) Post_Prob tau2 sigma2 rho tau2share sigma2share 
			}
			else {
				mat `hetout' = (`MLdiff', `BF', `postprob', `TAU21', `TAU22', `ISQ1', `ISQ2')
				mat colnames `hetout' = Delta_ML log(BF) Post_Prob tau2 sigma2 tau2share sigma2share 
			}
		}
		else {
			if "`cov'" == "unstructured" {
				mat `hetout' = (`DF_BHET', `BHET' ,`P_BHET', `TAU21', `TAU22', `rho', `ISQ1', `ISQ2')
				mat colnames `hetout' = DF Chisq p tau2 sigma2 rho tau2share sigma2share 
			}
			else {
				mat `hetout' = (`DF_BHET', `BHET' ,`P_BHET', `TAU21', `TAU22', `ISQ1', `ISQ2')
				mat colnames `hetout' = DF Chisq p tau2 sigma2 tau2share sigma2share 
			}
		}
	}
	else {
		if (`p' == 0) & strpos("`model'", "random") !=0 & "`pcbnetwork'`mcbnetwork'" == "" {
			if "`inference'" == "bayesian" {
				mat `hetout' = (`MLdiff', `BF', `postprob', `TAU21', `ISQ1')
				mat colnames `hetout' = Delta_ML log(BF) Post_Prob tau2 I2tau 
			}
			else {
				mat `hetout' = (`DF_BHET', `BHET' ,`P_BHET', `TAU21', `ISQ1')
				mat colnames `hetout' = DF Chisq p tau2 I2tau 
			}
		}
		else {
			if "`inference'" == "bayesian" {
				mat `hetout' = (`MLdiff', `BF', `postprob', `TAU21')
				mat colnames `hetout' = Delta_ML log(BF) Post_Prob tau2 
			}
			else {
			
				mat `hetout' = (`DF_BHET', `BHET' ,`P_BHET', `TAU21')
				mat colnames `hetout' = DF Chisq p tau2 
			}
		}
	}
	
	if strpos("`getmodel'", "betabin") != 0 {
		mat `hetout' = (`DF_BHET', `BHET', `P_BHET', `SIGMA')
		if "`getmodel'" == "crbetabin" {
			mat colnames `hetout' = DF chibar2 p phi
		}
		else {
			mat colnames `hetout' = DF chibar2 p rho
		}
	}
	
	mat rownames `hetout' = Model
	return matrix hetout = `hetout'
	return local inltest = "`inltest'"
	
	cap confirm matrix `covmat'
	if _rc == 0 {
		return matrix covmat = `covmat'
	}
										
	cap confirm matrix `rawest'
	if _rc == 0 {
		return matrix rawest = `rawest'
	}
	
	cap confirm matrix `popabsout'
	if _rc == 0 {
		return matrix popabsout = `popabsout'
	}
	cap confirm matrix `absout'
	if _rc == 0 {
		return matrix absout = `absout'
	}
	cap confirm matrix `absoutp'
	if _rc == 0 {
		return matrix absoutp = `absoutp'
	}
	cap confirm matrix `exactabsout'
	if _rc == 0 {
		return matrix  exactabsout = `exactabsout'
	}
	cap confirm matrix `rrout'
	if _rc == 0 {
		return matrix rrout = `rrout'
	}
	cap confirm matrix `poprrout'
	if _rc == 0 {
		return matrix poprrout = `poprrout'
		return matrix poplrrout = `poplrrout'
	}
	cap confirm matrix `rdout'
	if _rc == 0 {
		return matrix rdout = `rdout'
	}
	cap confirm matrix `poprdout'
	if _rc == 0 {
		return matrix poprdout = `poprdout'
	}
	cap confirm matrix `orout'
	if _rc == 0 {
		return matrix orout = `orout'
	}
	cap confirm matrix `poporout'
	if _rc == 0 {
		return matrix poporout = `poporout'
		return matrix poplorout = `poplorout'
	}
	cap confirm matrix `exactorout'
	if _rc == 0 {
		return matrix exactorout = `exactorout'
		return matrix exactlorout = `exactlorout'
	}
	
	if "`inltest'" == "yes" {
		return matrix nltestRR = `nltestRR'
		return matrix nltestRD = `nltestRD'
		return matrix nltestOR = `nltestOR'
	}
	
	return scalar mdf = `mdf'
	return local model = "`getmodel'"
	return local rrsuccess = "`rrsuccess'"

	//drop the named random-slope covariate (a tempvar would be dropped automatically)
	if "`zsname'" != "" & "`zslope'" == "`zsname'" cap drop `zslope'
end

/**************************************************************************************************
								MCPREG - BREGRESSIONS FOR MODEL COMPARISON
**************************************************************************************************/
capture program drop mcpreg
program define mcpreg, rclass
	#delimit ;

	syntax varlist(min=3) [if] [in], sid(varname)  [
		studyid(varname) regexpression(string) nu(string) baselevel(passthru) 
		regressors(varlist) varx(varname) typevarx(string) comparator(varname) catreg(varlist) contreg(varlist)
		scimethod(string) cov(string)
		level(integer 95)
		DP(integer 2)
		progress 
		model(string) modelopts(string) command0(string)
		noMC noCONstant
		interaction	
		comparative mcbnetwork pcbnetwork abnetwork mpair
		link(string) inference(string) refsampling(string) 
		bayesest(string asis) 
			*];

	#delimit cr
	marksample touse, strok 
	
	tempvar event nonevent total
	
	tempname coefmat coefvar testlr V logodds absout absoutp rrout orout nltestRR nltestOR  ///
			 hetout mctest absexact newobs matgof popabsout poprrout poporout poplorout rosevar rawvar rawest bayesstats bayestest
			 
	tokenize `varlist'
	
	local event = "`1'"
	local nonevent = "`2'"
	local total = "`3'"
	//fit the model
	if "`progress'" != "" {
		local echo noi
	}
	else {
		local echo qui
	}
	//Just initialize
	gettoken first confounders : regressors
	local p: word count `regressors'
	
	//Covariate of the random treatment effect (study slope), as in preg: centred (default) or 0/1 (coding(indicator))
	tempvar zslope
	local slopevar
	if ("`comparative'`mpair'" != "") & !inlist("`cov'", "", "commonslope") & ("$metapreg_coding" == "centred") {
		//readable name (shows in var()/cov() of the fit and in estimates replay); tempvar if the name is taken
		local zsname = substr("`first'", 1, 30) + "_c"
		cap confirm new variable `zsname'
		if _rc == 0 local zslope "`zsname'"
		qui gen double `zslope' = 2.`first' - $metapreg_zshift
		local slopevar "slopevar(`zslope')"
	}
	
	if "`mcbnetwork'`pcbnetwork'" != "" {		
		tokenize `regexpression'
		local one "`1'"
		local two "`2'"
		local three "`3'"
		
		if "`interaction'" != "" {
			tokenize `one', parse("#")
			tokenize `1', parse(".")
			local ipair "`3'"
			
			tokenize `two', parse(".")
			local index "`3'"
		}
		else {
			tokenize `two', parse(".")
			local ipair "`3'"
		
			tokenize `three', parse(".")
			local index "`3'"
		}
	}
	//Which outcome to model
	if "`link'" == "loglog" & "`model'" != "crbetabin" {
		local outcome "`nonevent'"
	}
	else {
		local outcome "`event'"
	}
		
	if "`inference'" == "frequentist" {
		qui estimates restore metapreg_modest
		qui estat ic
		mat `matgof' = r(S)
		local BIC =  `matgof'[1, 6]
		//LR tests need the same likelihood approximation in every model: the fallback chain can end in laplace for
		//the full model but fit a reduced model with quadrature (bcg: null 139.69 vs 142.29 with laplace throughout)
		local fullnq = "`e(n_quad)'"
		local fullint = "`e(intmethod)'"   //melogit: the adaptive quadrature with 7 or 15 points is the same approximation
		local mcintopt
		if ("`e(intmethod)'" == "laplace" | "`e(laplace)'" != "" | "`fullnq'" == "1") & strpos(`"`modelopts'"', "lapl") == 0 & strpos(`"`modelopts'"', "intme") == 0 {
			local mcintopt "intmethod(laplace)"
		}
	}
	local redindex 0
	
	if "`abnetwork'`interaction'" !="" {
		if "`mcbnetwork'`pcbnetwork'" != "" {
			local confariates "`comparator'"	
		}
		else {
			local confariates "`confounders'"
		}
	}
	else {
		local confariates "`regressors'"
	}
	
	local initial 1
	foreach c of local confariates {
		local nureduced	
		if ("`interaction'" != "" & "`pcbnetwork'`mcbnetwork'" != "")  {
				local omterm = "`c'*`ipair'"
				
				gettoken start end : regexpression
				
				local nureduced "mu i.`ipair' `end'"
				
		}
		else {						
			foreach term of local regexpression {
				if "`interaction'" != "" {
					if strpos("`term'", "`c'#") != 0 & strpos("`term'", "`first'") != 0 {
						local omterm = "`c'*`first'"
					}
					else {
						local nureduced "`nureduced' `term'"
					}
				}
				else {
					if "`model'" == "cbbetabin" {
						if ("`term'" == "i.`c'#c.mu")|("`term'" == "c.`c'#c.mu") {
							local omterm = "`c'"
						} 
						else {
							local nureduced "`nureduced' `term'"
						}
					}
					else {
						if ("`term'" == "i.`c'")|("`term'" == "c.`c'")|("`term'" == "`c'") {
							local omterm = "`c'"
						} 
						else {
							local nureduced "`nureduced' `term'"
						}
					}
				}
			}
		}
		
		if "`omterm'" == "`first'" {
			local newcov 
		}
		else {
			local newcov "`cov'"
		}
		
		
		/*`echo' fitmodel `outcome' `total' if `touse', `modelopts' model(`model')  ///
			regexpression(`nureduced') sid(`sid') studyid(`studyid') level(`level')  nested(`first') `abnetwork'  `comparative' `mpair' ///
			cov(`newcov') link(`link') p(`p') inference(`inference') ///
			refsampling(`refsampling') bayesest(`bayesest'_mc) `progress'*/
		 if "`inference'" == "frequentist" {	
			//same engine as the full model (fitmodel_frequentist: fallback chain melogit -> other starts/points -> laplace)
			`echo' fitmodel_frequentist `outcome' `total' if `touse', `modelopts' model(`model')  ///
				regexpression(`nureduced') sid(`sid') studyid(`studyid') level(`level')  nested(`first') `abnetwork'  `comparative' `mpair' ///
				cov(`newcov') link(`link') p(`p') `progress' `slopevar' `mcintopt'
		}
			
		if "`inference'" == "bayesian" {	
			//same engine as the full model (fitmodel_bayesian: starting values, blocks), not the older fitmodel code
			`echo' fitmodel_bayesian `outcome' `total' if `touse', `modelopts' model(`model')  ///
				regexpression(`nureduced') sid(`sid') studyid(`studyid') level(`level')  nested(`first') `abnetwork'  `comparative' `mpair' ///
				cov(`newcov') link(`link') p(`p') ///
				refsampling(`refsampling') bayesest(`bayesest'_mc) `progress' `slopevar'
		}	
		
		if "`inference'" == "frequentist" {
			qui estat ic
			mat `matgof' = r(S)
			local BICmc = `matgof'[1, 6]
		}
		estimates store metapreg_Null
		
		if "`inference'" == "frequentist" {
			//Do not compare if different commands
			
			//LR test the model
			//same approximation as the full model (n_quad), else no LR test
			local mcsameq = ("`e(n_quad)'" == "`fullnq'") | ("`fullint'" != "" & "`e(intmethod)'" == "`fullint'") | ("`mcintopt'" != "" & ("`e(intmethod)'" == "laplace" | "`e(laplace)'" != ""))
			capture lrtest metapreg_modest metapreg_Null, force
			if _rc == 0 & `mcsameq' {
				local lrp :di %10.`dp'f chi2tail(r(df), r(chi2))
				local lrchi2 = r(chi2)
				local lrdf = r(df)
			}
			else {
				local lrp = .
				local lrchi2 = .
				local lrdf = .
			}
		}
		else {
			foreach m in MLdiff BF postprob DICdiff {
				local `m' = .
			}
			capture bayestest model metapreg_modest metapreg_Null
		
			if _rc == 0 {
				mat `bayestest' = r(test)
				local MLdiff = `bayestest'[2,2] - `bayestest'[1,2] //Difference in marginal likelihood
				local postprob = `bayestest'[2,4]  // posterior prob of the model
				
			}
			
			capture bayesstats ic  metapreg_modest metapreg_Null 
			if _rc == 0 {
				mat `bayesstats' = r(ic)
				local DICdiff = `bayesstats'[1,2] - `bayesstats'[2,2] //Difference in DIC
				local BF = `bayesstats'[2,4]
			}
		}
		estimates drop metapreg_Null
		foreach m in MLdiff BF postprob DICdiff lrchi2 lrdf lrp BIC BICmc {
			if "``m''" == "" local `m' = .
		}
		
		if `initial' == 1  {
			if "`inference'" == "frequentist" {
					mat `mctest' = [`lrchi2', `lrdf', `lrp', `=`BIC' -`BICmc'']
			}
			else {
				mat `mctest' = [`MLdiff', `BF', `postprob', `DICdiff']
			}
		}
		else {
			if "`inference'" == "frequentist" {
				mat `mctest' =  `mctest' \ [`lrchi2', `lrdf', `lrp', `=`BIC' -`BICmc'']
			}
			else {
				mat `mctest' =  `mctest' \ [`MLdiff', `BF', `postprob', `DICdiff']
			}
		}
		local rownameslr "`rownameslr' `omterm'"
		
		local initial 0
	}
	//Ultimate null model
	if (`p' > 1 & "`abnetwork'" == "") | (`p' > 2 & "`abnetwork'" != "")  {
		
		if "`abnetwork'" != ""  {
			local regexpression "ibn.`first'"
		}
		else if "`pcbnetwork'`mcbnetwork'" != "" {
			local regexpression "mu i.`ipair' i.`index'"
		}
		else {
			local regexpression "mu"
		}
		
		/*
		`echo' fitmodel `outcome' `total' if `touse', `modelopts' model(`model') regexpression(mu) ///
			sid(`sid') studyid(`studyid') level(`level')  nested(`first') `abnetwork' `comparative' `mpair' link(`link') p(`p')  ///
			inference(`inference') refsampling(`refsampling') bayesest(`bayesest'_mc) `progress'
		*/
		if "`inference'" == "frequentist" {
			`echo' fitmodel_frequentist `outcome' `total' if `touse', `modelopts' model(`model') regexpression(`regexpression') ///
			sid(`sid') studyid(`studyid') level(`level')  nested(`first') `abnetwork' `comparative' `mpair' link(`link') p(`p')  ///
			`progress' `mcintopt'
		}
		if "`inference'" == "bayesian" {
			`echo' fitmodel_bayesian `outcome' `total' if `touse', `modelopts' model(`model') regexpression(`regexpression') ///
			sid(`sid') studyid(`studyid') level(`level')  nested(`first') `abnetwork' `comparative' `mpair' link(`link') p(`p')  ///
			 refsampling(`refsampling') bayesest(`bayesest'_mc) `progress'
		}
		
		
		if "`inference'" == "frequentist" {
			qui estat ic
			mat `matgof' = r(S)
			local BICmc = `matgof'[1, 6]
		}
		
		estimates store metapreg_Null
		if "`inference'" == "frequentist" {
			//same approximation as the full model (n_quad), else no LR test
			local mcsameq = ("`e(n_quad)'" == "`fullnq'") | ("`fullint'" != "" & "`e(intmethod)'" == "`fullint'") | ("`mcintopt'" != "" & ("`e(intmethod)'" == "laplace" | "`e(laplace)'" != ""))
			capture lrtest metapreg_modest metapreg_Null, force
			
			if _rc == 0 & `mcsameq' {
				local lrchi2 = r(chi2)
				local lrdf = r(df)
				local lrp :di %10.`dp'f r(p)
			}
			else {
				local lrp = .
				local lrchi2 = .
				local lrdf = .
			}
		}
		else {
			foreach m in MLdiff BF postprob DICdiff {
				local `m' = .
			}
			capture bayestest model metapreg_modest metapreg_Null
		
			if _rc == 0 {
				mat `bayestest' = r(test)
				local MLdiff = `bayestest'[2,2] - `bayestest'[1,2] //Difference in marginal likelihood
				local postprob = `bayestest'[2,4]  // posterior prob of the model
			}
			
			capture bayesstats ic metapreg_modest metapreg_Null
			if _rc == 0 {
				mat `bayesstats' = r(ic)
				local DICdiff = `bayesstats'[1,2] - `bayesstats'[2,2] //Difference in DIC
				local BF = `bayesstats'[2,4]
			}
		}
		
		estimates drop metapreg_Null
		if "`inference'" == "frequentist" {
			mat `mctest' = `mctest' \ [`lrchi2', `lrdf', `lrp', `=`BIC' -`BICmc'']
		}
		else {
			mat `mctest' =  `mctest' \ [`MLdiff', `BF', `postprob', `DICdiff']
		}
		local rownameslr "`rownameslr' All"
	}
	
	mat rownames `mctest' = `rownameslr'
	if "`inference'" == "frequentist" {
		mat colnames `mctest' =  chi2 df p Delta_BIC
	}
	else {
		mat colnames `mctest' =  Delta_ML log(BF) Post_Prob Delta_DIC
	}
	
	if "`inference'" == "bayesian" cap erase "`bayesest'_mc.dta"
	cap confirm matrix `mctest'
	if _rc == 0 {
		mat metapreg_mctest = `mctest'
		return matrix mctest = `mctest'
	}
	//drop the named random-slope covariate (a tempvar would be dropped automatically)
	if "`zsname'" != "" & "`zslope'" == "`zsname'" cap drop `zslope'
end
/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS: myncod +++++++++++++++++++++++++
								Decode by order of data
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/	
cap program drop my_ncod
program define my_ncod
	syntax newvarname(gen), oldvar(varname)
	
	qui {
		cap confirm numeric var `oldvar'
		tempvar by_num 
		
		if _rc == 0 {
			decode `oldvar', gen(`by_num')
			drop `oldvar'
			rename `by_num' `oldvar'
		}

		//Remove spaces if present
		replace `oldvar' =  strtrim(`oldvar') 
		
		* The _by variable is generated according to the original
		* sort order of the data, and not done alpha-numerically

		qui count
		local N = r(N)
		cap drop `varlist'
		gen `varlist' = 1 in 1
		local lab = `oldvar'[1]
		cap label drop `oldvar'
		if "`lab'" != ""{
			label define `oldvar' 1 "`lab'"
		}
		local found1 "`lab'"
		local max = 1
		forvalues i = 2/`N'{
			local thisval = `oldvar'[`i']
			local already = 0
			forvalues j = 1/`max'{
				if "`thisval'" == "`found`j''"{
					local already = `j'
				}
			}
			if `already' > 0{
				replace `varlist' = `already' in `i'
			}
			else{
				local max = `max' + 1
				replace `varlist' = `max' in `i'
				local lab = `oldvar'[`i']
				if "`lab'" != ""{
					label define `oldvar' `max' "`lab'", modify
				}
				local found`max' "`lab'"
			}
		}

		label values `varlist' `oldvar'
		label copy `oldvar' `varlist', replace
	}
end
**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: Frequentist estimation
cap program drop fitmodel_frequentist
program define fitmodel_frequentist, rclass

	#delimit ;
	syntax varlist [if] [in], 
		[model(string) progress regexpression(string) sid(varname) studyid(varname) p(string) interaction
		level(integer 95) mpair mcbnetwork pcbnetwork abnetwork general comparative nested(string) cov(string) link(string) 		
		slopevar(string)
		*]
	;
	#delimit cr
	marksample touse, strok 
	
	local modelopts `"`options'"'
	
	if "`progress'" != "" {
		local echo noisily
	}
	
	//Prepare common macros
	tokenize `varlist'
	local events = "`1'"
	local total = "`2'"
	
	if "`cov'" != "" {	
		if ("`comparative'`mpair'" != "" ) & ("`cov'" != "commonslope")  {
			local slope "2.`nested'"
			//centred coding: the random slope on -0.5/+0.5 (slopevar); the fixed part keeps 0/1
			if "`slopevar'" != "" local slope "`slopevar'"
		}

		local varx "`nested'"
	}
	else {
		local varx
	}
	
	if (strpos("`regexpression'", "mu") != 0) | ("`abnetwork'" != "" & "`model'" == "random"){
		local intercept "mu"
	}
	
	if "`comparative'`mpair'" != "" & ("`cov'" == "commonint" | "`cov'" == "freeint")  { 
		local intercept
	}
	local lnvar = 0
	local sd = 0
	
	if "`cov'" != "" {
		if "`cov'" == "unstructured" {
			local cov "cov(`cov')"
		}
		else {				
			//if free intercepts, then remove mu and base for study
			if "`cov'" == "freeint" {			
				fvset base none `sid'	
				gettoken mu regexpression: regexpression
				local regexpression = "i.`sid' `regexpression'"
			}
			local cov
		}
	}
	else {
		local cov
	}

	if "`abnetwork'" != ""  {
		fvset base none `nested'
		
		if "`model'" == "random" {
			local nested = `"|| (`nested': mu, noconstant)"'
		}
	}
	else {
		local nested
	}
	//Specify the engine
	if "`link'" == "logit" {	
		//melogit in every version (15.12.2026; before: meqrlogit in Stata 14-15, which could not fit bcg with
		//cov(independent), so a fixed-effects model was reported, and whose AIC differed from Stata 16+)
		local fitcommand "melogit"
	}
	else if "`link'" == "log" {
		local fitcommand "mepoisson"
	} 
	else {
		local fitcommand "mecloglog"
	}
	
		/*===========================Frequentist models===========================================*/
	//Fit cbbetabin - common beta beta-binomial
	if "`model'" == "cbbetabin" {
		//Default iterations
		if strpos(`"`modelopts'"', "iterate") == 0  {
			local iterate = `"iterate(100)"'
		}
			
		qui xtset `sid'
		
		capture `echo' xtnbreg `events' `regexpression' if `touse', fe `modelopts' `iterate' l(`level')	
		local success = _rc	
		if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
	}
	
	//Fit crbetabin - common rho beta-binomial
	if "`model'" == "crbetabin" {
		//Default iterations
		if strpos(`"`modelopts'"', "iterate") == 0  {
			local iterate = `"iterate(100)"'
		}
				
		if "`comparative'" != "" {
			local nterms = wordcount("`regexpression'")
			if `nterms' > 1 {
				local term2 : word 3 of `regexpression'
				if strpos("`term2'", ".`studyid'") == 2 {
					qui xtset `sid'				
					local regexpression = subinword("`regexpression'", "`term2'", "`sid'", 1)
				}
			}
		}
		
		//if saturated, then remove mu and base for study
		if strpos("`regexpression'" , "`studyid'") != 0 & "`comparative'" == "" {			
			fvset base none `studyid'	
			gettoken mu regexpression: regexpression
		}
				
		capture `echo' betabin `events' `regexpression' if `touse', noconstant n(`total') link(`link') `modelopts' `iterate' l(`level')	
		local success = _rc
		if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
	}
			
	//Fit the FE model
	if ("`model'" == "fixed") |("`model'" == "hexact"){		
		if "`link'" == "logit" { 
			capture `echo' binreg `events' `regexpression' if `touse', noconstant n(`total') ml `modelopts' l(`level')
		}
		else {
			capture `echo' glm `events' `regexpression' if `touse', noconstant family(binomial `total') link(cloglog) ml `modelopts' l(`level')	
		}
		local success = _rc
		if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
	}
	
	//Fit the ME model
	if ("`model'" == "random") {
		if (strpos(`"`modelopts'"', "intpoi") == 0) & (strpos(`"`modelopts'"', "lapl") == 0)  {
			qui count if `touse'
			if `=r(N)' < 7 {
				local ipoints = `"intpoints(`=r(N)')"'
			}
		}
		else {
			qui count if `touse'
			local nobs =r(N)
			
			local oldopts `"`modelopts'"'
			local modelopts
			while `"`oldopts'"' != "" {
				gettoken first oldopts : oldopts
				if strpos(`"`first'"', "intpoi")!= 0  {
					local b1 = strpos(`"`first'"', "(") + 1
					local b2 = strpos(`"`first'"', ")") 
					local oldpoints = substr(`"`first'"', `b1', `=`b2'-`b1'')
					if `oldpoints' > `nobs' {
						local ipoints = `"intpoints(`nobs')"'
					}
					local first
				}
				local modelopts "`modelopts' `first'"
				if "`first'" == "" {
					local local modelopts "`modelopts' `oldopts'"
					continue, break
				}
			}
		}
		//Default iterations
		if strpos(`"`modelopts'"', "iterate") == 0  {
			if "`fitcommand'" == "meqrlogit" {
				local iterate = `"iterate(30)"'
			}
			else {
				local iterate = `"iterate(100)"'
			}
		}
		
		//First trial
		local try = 1
		if "`link'" == "log" {
			#delim ;
			capture `echo' `fitcommand' (`events' `regexpression' if `touse', noconstant exposure(`total'))|| 
			  (`sid': `slope'  `intercept', `cov' noconstant) `nested',
			  `ipoints' `modelopts' l(`level') `iterate';
			#delimit cr 

		}
		else {
			#delim ;
			capture `echo' `fitcommand' (`events' `regexpression' if `touse', noconstant)|| 
			  (`sid': `slope'  `intercept', `cov' noconstant) `nested' ,
			  binomial(`total') `ipoints' `modelopts' l(`level') `iterate';
			#delimit cr 
		}
		
		local success = _rc
		if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
		local converged = e(converged)
		
		//Try dnumerical and intmethod(gh) second time
		/*
		if  ("`fitcommand'" == "melogit") & (`success' != 0) & strpos(`"`modelopts'"', "dnumerical") == 0 & strpos(`"`modelopts'"', "intme") == 0 {
			
			local ++try
			#delim ;
			capture `echo' `fitcommand' (`events' `regexpression' if `touse', noconstant)|| 
			  (`sid': `slope' `intercept', `cov' noconstant) `nested' ,
			  binomial(`total') `ipoints' dnumerical intmethod(gh) `modelopts' l(`level') `iterate';
			#delimit cr 
			
			local success = _rc
			if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
			local converged = e(converged)
		}
		*/
		
		//melogit fails (often r(1400), initial values not feasible: large binomial denominators): other starting values or
		//more integration points, still with the adaptive quadrature (exact log likelihood); then the Laplace approximation.
		//meqrlogit (unofficial since Stata 16) is the last resort, with Laplace: its quadrature gives a wrong log
		//likelihood with large studies (arbyn2009: AIC 325.6 with 7 points; Laplace 321.3; exact and melogit 321.2).
		//Only converged fits are accepted: melogit, intmethod(laplace) can stop without converging and without an error.
		local lapdone
		if  ("`fitcommand'" == "melogit") & (`success' != 0)  {
			local lapdone "done"
			local lapopts = ustrregexra(`"`modelopts'"', "\b(intpoi|intme|startv|startg)[a-z]*(\([^)]*\))?", "")
			local lapopts = ustrregexra(`"`lapopts'"', "\blapl[a-z]*\b", "")
			local melalt1 `"startvalues(zero) `ipoints' `modelopts'"'
			local melalt2 `"intpoints(15) `lapopts'"'
			local melalt3 `"startvalues(zero) intpoints(15) `lapopts'"'
			local melalt4 `"intmethod(laplace) startgrid `lapopts'"'
			forvalues alt = 1/4 {
				if `success' == 0 continue, break
				local ++try
				#delim ;
				capture `echo' melogit (`events' `regexpression' if `touse', noconstant)|| 
				  (`sid': `slope' `intercept', `cov' noconstant) `nested' ,
				  binomial(`total') `melalt`alt'' l(`level') `iterate';
				#delimit cr 
				
				local success = _rc
				if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
				if `success' == 0 {
					local converged = e(converged)
					if `converged' != 1 local success 430
				}
			}
			if `success' != 0 {
				local fitcommand = "meqrlogit"
				local converged 0
				foreach mqopts in "" "matlog refineopts(iterate(50))" {
					if `success' == 0 & `converged' == 1 continue, break
					local ++try
					#delim ;
					capture `echo' meqrlogit (`events' `regexpression' if `touse', noconstant)|| 
					  (`sid': `slope' `intercept', `cov' noconstant) `nested' ,
					  binomial(`total') laplace `mqopts' l(`level') iterate(30);
					#delimit cr 
					
					local success = _rc
					if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
					local converged = cond(`success' == 0, e(converged), 0)
				}
			}
		}
		
		//meqrlogit as the first engine (not used since 15.12.2026): other starting values
		if (`success' != 0) & ("`fitcommand'" == "meqrlogit") & ("`lapdone'" == "") & (strpos(`"`modelopts'"', "from") == 0) {
			//First fit laplace to get better starting values
			noi di _n"*********************************** ************* ***************************************" 
			noi di as txt _n "Just a moment - Obtaining better initial values "
			noi di   "*********************************** ************* ***************************************" 
			local lapsuccess 1
			
			local ++try	
			#delim ;
			capture `echo'  `fitcommand' (`events' `regexpression' if `touse', noconstant)|| 
				(`sid': `slope' `intercept', `cov' noconstant) `nested' ,
				binomial(`total') laplace l(`level') `iterate';
			#delimit cr 
			
			local lapsuccess = _rc //0 is success
			if `lapsuccess' == 1 exit 1  //Break: stop, do not treat as a failed fit
			local converged = e(converged)
			
			if `lapsuccess' == 0 {
				qui estimates table
				tempname initmat
				mat `initmat' = r(coef)

				local ninits = rowsof(`initmat')
				forvalues e = 1(1)`ninits' {
					local init = `initmat'[`e', 1]
					if `init' != .b {
						if `e' == 1 {
							local inits = `"`init'"'
						}
						else {
							local inits = `"`inits', `init'"'
						}
					}
				}
				mat `initmat' = (`inits')
			
				local inits = `"from(`initmat', copy)"'
				
					
				//second trial with initial values
				local ++try
				#delim ;
				capture `echo'  `fitcommand' (`events' `regexpression' if `touse', noconstant)|| 
				  (`sid': `slope' `intercept', `cov' noconstant) `nested' ,
				  binomial(`total') `ipoints'  `inits' l(`level') `iterate';
				#delimit cr 
				
				local success = _rc
				if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
				local converged = e(converged)
			}
		}
		
		/*//Try to refineopts 3 times
		if strpos(`"`modelopts'"', "refineopts") == 0 & ("`fitcommand'" == "meqrlogit") {
			local try = 1
			while `try' < 3 & `converged' == 0 {
			
				#delim ;					
				capture noisily  `fitcommand' (`events' `regexpression' if `touse', noconstant)|| 
					(`sid': `varx' , `cov') `nested' ,
					binomial(`total') `ipoints'  l(`level') refineopts(iterate(`=10 * `try'')) `iterate';
				#delimit cr 
				
				local success = _rc
				if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
				local converged = e(converged)
				local try = `try' + 1
			}
		}*/
		
		*Try matlog + refineopts if still difficult
		if (strpos(`"`modelopts'"', "matlog") == 0) & ("`fitcommand'" == "meqrlogit") & ("`lapdone'" == "") & ((`converged' == 0) | (`success' != 0)) {
			if strpos(`"`modelopts'"', "refineopts") == 0 {
				local refineopts = "refineopts(iterate(50))"
			}
			local ++try
			#delim ;
			capture `echo'  `fitcommand' (`events' `regexpression' if `touse', noconstant )|| 
				(`sid': `slope' `intercept', `cov' noconstant) `nested' ,
				binomial(`total') `ipoints'  l(`level') `refineopts' matlog `iterate';
			#delimit cr
			
			local success = _rc 
			if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
			
			local converged = e(converged)
		}
		
		*Try laplace if not for other commands
		if (`success' != 0) & ("`fitcommand'" != "meqrlogit") & ("`lapdone'" == "") & (strpos(`"`modelopts'"', "laplac") == 0) {
			#delim ;
			capture `echo'  `fitcommand' (`events' `regexpression' if `touse', noconstant )|| 
				(`sid': `slope'  `intercept', `cov' noconstant) `nested' ,
				binomial(`total') `modelopts' l(`level') intmethod(laplace) `iterate';
			#delimit cr
			
			local success = _rc 
			if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
			local converged = e(converged)		
		}
	}
	//Revert to FE if ME fails
	if (`success' != 0) & ("`model'" == "random") {	
		noi di as error _n "NOTE: the random-effects model could not be fitted (last error r(`success')); a fixed-effects model is fitted instead."
		noi di as error "      Results below are from the fixed-effects model. Consider a simpler covariance (cov()) or fewer interaction terms.
		if "`link'" == "logit" { 
			capture `echo' binreg `events' `regexpression' if `touse', noconstant n(`total') ml `modelopts' l(`level')
		}
		else {
			capture `echo' glm `events' `regexpression' if `touse', noconstant family(binomial `total') link(cloglog) ml `modelopts' l(`level')	
		}
		local success = _rc
		if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
		local model "fixed"
	}
	*If not converged, exit and offer possible solutions
	if `success' != 0 {
		di as error "Model fitting failed"
		di as error "Try fitting a simpler model or better model option specifications"
		exit `success'
	}
	
	return local model "`model'"
	return local lnvar = "`lnvar'"
	return local sd = "`sd'"
end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: Bayesian estimation
cap program drop fitmodel_bayesian
program define fitmodel_bayesian, rclass

	#delimit ;
	syntax varlist [if] [in], 
		[model(string) progress regexpression(string) sid(varname) studyid(varname) p(string) interaction
		level(integer 95) mpair mcbnetwork pcbnetwork abnetwork general comparative nested(string) cov(string) link(string) 
		bayesest(string asis)  
		refsampling(string) 
		slopevar(string)
		feprior(string asis)
		varprior(string asis)
		nchains(integer 3)
		thinning(integer 5) /*5*/
		burnin(integer 5000) /*5000*/
		mcmcsize(integer 3000) /*3000*/
		rseed(integer 1)		
		*]
	;
	#delimit cr
	marksample touse, strok 
	
	local modelopts `"`options'"'
	
	if "`progress'" != "" {
		local echo noisily
	}
	
	//Prepare common macros
	tokenize `varlist'
	local events = "`1'"
	local total = "`2'"
	
	if "`cov'" != "" {	
		if ("`comparative'`mpair'" != "" ) & ("`cov'" != "commonslope")  {
			local slope "2.`nested'"
			//centred coding: the random slope on -0.5/+0.5 (slopevar); the fixed part keeps 0/1
			if "`slopevar'" != "" local slope "`slopevar'"
		}

		local varx "`nested'"
	}
	else {
		local varx
	}
	
	if (strpos("`regexpression'", "mu") != 0) {
		local intercept "mu"
	}
	
	//Study slopes: 0/1 coding -> {i.sid#2.varx} ~ N({2.varx}, sigmasq) (2.varx a hyperparameter);
	//centred coding -> 2.varx a fixed effect and the study deviations {i.sid#c.slopevar} ~ N(0, sigmasq),
	//as the frequentist fit (mu, 2.varx and the summaries keep their meaning)
	local bcent = ("`slopevar'" != "") & ("`slope'" == "`slopevar'")
	local bslp "i.`sid'#2.`varx'"
	local bslpmean "{`events':2.`varx'}"
	local bxfix
	if `bcent' {
		local bslp "i.`sid'#c.`slopevar'"
		local bslpmean "0"
		if "`interaction'" == "" local bxfix "2.`varx'"
	}
	//Centred coding, cov(independent|freeint), no interaction: hierarchically centred form (same model). With
	//z = 2.varx - shift: a_k + b*2.varx + u_k*z = (a_k + shift*b) + (b + u_k)*z, so the study slopes s_k = b + u_k ~
	//N(b, sigmasq) and the intercepts a_k + shift*b ~ N(mu + shift*b, tausq); b leaves the likelihood. In the
	//non-centred form (2.varx in the likelihood next to the study deviations) b and the deviations trade off:
	//predbayes 01.12 bcg cov(independent): sigma2 55, conditional RR 0.00. mu, b and the summaries keep their meaning.
	//cov(independent): the intercepts' prior mean is {mu} + shift*b, and bayesmh rejects a factor-variable parameter
	//inside an expression ("invalid expression {cases_tb:mu}+0.5*{cases_tb:2.bcgn}", slpprobe 04.12). There b is a
	//plain free parameter {events:b_varx} (bxpar); the summaries read it in place of {events:2.varx} (returned as
	//r(bxfrom)/r(bxto) -> globals metapreg_bxfrom/metapreg_bxto, substituted in the bayesstats expressions).
	local slphc = `bcent' & ("`interaction'" == "") & inlist("`cov'", "freeint", "independent")
	local bxpar "2.`varx'"
	if `slphc' {
		local bxfix
		if "`cov'" == "independent" local bxpar = substr("b_`varx'", 1, 32)
		local bslpmean "{`events':`bxpar'}"
	}
	
	if "`comparative'`mpair'" != "" & ("`cov'" == "commonint" | "`cov'" == "freeint")  { 
		local intercept
	}
	local lnvar = 0
	local sd = 0
	
	//Set default
	if  "`bayesest'" != "" {
		local saving = `"saving(`bayesest', replace)"'
	}
			
	if "`feprior'" == "" {
		local feprior = "normal(0, 10)"
		*local feprior = "uniform(-10, 10)"
	}
	
	if "`link'" == "log" {
		local lkll "likelihood(poisson, exposure(`total'))"
	}
	
	if "`link'" == "logit" {
		local lkll "likelihood(binomial(`total'))"	
	}
	
	//fit bayesian fixed
	if "`model'" == "bayesfixed" {
		if "`link'" == "log" {
			local inits "init1({`events':}  runiform(0, 0.1)) init2({`events':}  runiform(-0.1, 0)) init3({`events':}  runiform(-0.01, 0.01))"
		}
		
		//if saturated, then remove mu and base for study
		if strpos("`regexpression'" , "`studyid'") != 0 {			
			fvset base none `studyid'	
			gettoken mu regexpression: regexpression
		}
		
		local priorfe = `" prior({`events':`regexpression'}, `feprior')"'
		local blockfe = `"block({`events':`regexpression'})"'
			
		#delim ;
		capture `echo' $metapreg_bver bayesmh `events' `regexpression' if `touse', noconstant  `lkll'  /*likelihood(binomial(`total'))*/ 
			`priormu' `priorfe' 
			`blockfe' `blockmu' `inits'
			nchains(`nchains') thinning(`thinning') burnin(`burnin') mcmcsize(`mcmcsize') rseed(`rseed')
			`saving'
			;
		#delimit cr 
		local success = _rc			
		if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
	}
	
	//fit bayesian re

	if "`model'" == "bayesrandom" {
			
		if "`varprior'" == "" {
			if "`cov'" == "unstructured" {
				local varprior = "iwishart(2,3,I(2))"
				*local varprior = "wishart(2,3,I(2))"
			}
			else {
				local varprior "igamma(0.01, 0.01)"
				*local varprior "igamma(0.1, 0.1)"
				if "$metapreg_varprior" != "" local varprior "$metapreg_varprior"
				
				if "`cov'" != "commonslope" &  "`comparative'" != "" {
					local expsigma = `"{sigmasq}"'
					local parmsigma = `"{sigmasq}"'
					local priorsigma =  "`varprior'"
				}
				if "`cov'" != "commonint" & "`cov'" != "freeint" {
					local exptau = `"{tausq}"'
					local parmtau = `"{tausq}"'
					local priortau =  "`varprior'"
				}
			}
		}
		else {
			if ("`cov'" != "unstructured") & ("`cov'" != "") {
				if "`cov'" != "commonslope" {
					local expsigma = `"{sigmasq}"'
					local parmsigma = `"{sigmasq}"'
					local priorsigma =  "`varprior'"
				}
				if "`cov'" != "commonint" & "`cov'" != "freeint" {				
					local exptau = `"{tausq}"'
					local parmtau = `"{tausq}"'
					local priortau =  "`varprior'"
				}
			}
		}

		fvset base none `sid'
			
		gettoken mu variableterms: regexpression
						
		if "`cov'" != "" {
			tokenize `variableterms'
			macro shift
			local variableterms `*'
			
			if "`interaction'" != "" {
				//Rewrite the regexpression if interaction terms are present; discard the main terms and add hash to the interaction term
				local neoterms
				foreach term of local variableterms {
					if strpos("`term'", "#") != 0 {					
						local term = subinstr("`term'", "#", "##", 1)					
						local neoterms "`neoterms' `term'"
					}
				}
				local variableterms "`neoterms'"
			}
			
			if 	"`cov'" == "commonint" {
				local neoregexpression = `"mu `bxfix' `bslp' `variableterms'"'
			}
			else if "`cov'" == "commonslope" {
				if "`interaction'" == "" { 
					local neoregexpression = `"i.`sid' 2.`varx' `variableterms'"'
				}
				else {
					local neoregexpression = `"i.`sid' `variableterms'"'
				}
			}
			else {
				//freeint, independent or unstructured
				local neoregexpression = `"i.`sid' `bxfix' `bslp' `variableterms'"'
			}
			
			//Assign re priors
			if "`cov'" == "commonint"  |  "`cov'" == "freeint"{
				local priorslopes = `"prior({`events':`bslp'}, normal(`bslpmean', `expsigma'))"'
				local priorsigma = `"prior(`parmsigma', `priorsigma')"'
			}
			else if "`cov'" == "commonslope" {
				local priorsid = `"prior({`events':i.`sid'}, normal({`events':mu}, `exptau'))"'			
				local priortau = `"prior(`parmtau', `priortau')"'
			}
			else if "`cov'" == "independent" {
				local priorslopes = `"prior({`events':`bslp'}, normal(`bslpmean', `expsigma'))"'
				local priorsid = `"prior({`events':i.`sid'}, normal({`events':mu}, `exptau'))"'	
				if `slphc' local priorsid = `"prior({`events':i.`sid'}, normal({`events':mu} + $metapreg_zshift*{`events':`bxpar'}, `exptau'))"'
				
				local priorsigma = `"prior(`parmsigma', `priorsigma')"'
				local priortau = `"prior(`parmtau', `priortau')"'
			}
			else if "`cov'" == "unstructured" {
				local priorre = `"prior({`events':i.`sid' `bslp'}, mvnormal(2, {`events':mu}, `bslpmean', {Sigma, matrix}))"'
				local priorvarcov = `"prior({Sigma, matrix}, `varprior')"'
			}
						
			if "`interaction'" == "" {
				//prior
				local priorvarx = `"prior({`events':`bxpar'}, `feprior')"'
				
				//block
				local blockvarx = `"block({`events':`bxpar'})"'
			}
			
			if "`cov'" == "commonint" | "`cov'" == "freeint"  {
				if	`refsampling' == 1 {
					local blockslopes = `"block({`events':`bslp'}, split)"'
				}
				else if `refsampling' == 2  {
					local blockslopes = `"block({`events':`bslp'}, reffects)"'
				}
				if strpos("`varprior'", "gamma") != 0 { 
					local blocksigma = `"block(`parmsigma', gibbs)"'
				}
				else {
					local blocksigma = `"block(`parmsigma')"'
				}
			}			
			else if "`cov'" == "commonslope" {
				if	`refsampling' == 1 {
					local blocksid = `"block({`events':i.`sid'}, split)"'
				}
				else if `refsampling' == 2 {
					local blocksid = `"block({`events':i.`sid'}, reffects)"'
				}
				else if `refsampling' == 3 {
					local blocksid = `"reffects(`sid')"'
				}
				if strpos("`varprior'", "gamma") != 0 { 
					local blocktau = `"block(`parmtau', gibbs)"'
				}
				else {
					local blocktau = `"block(`parmtau')"'
				}
			}
			else if "`cov'" == "independent" {
				//study intercepts one by one as well (one joint block: Rc up to 29 for the intercepts, bxprobe 06.12)
				local blocksid = `"block({`events':i.`sid'}, split)"'
				if	`refsampling' == 1 {
					local blockslopes = `"block({`events':`bslp'}, split)"'
				}
				else if `refsampling' == 2  {
					local blockslopes = `"block({`events':`bslp'}, reffects)"'
				}
				if strpos("`varprior'", "igamma") != 0 { 
					local blocksigma = `"block(`parmsigma', gibbs)"'
					local blocktau = `"block(`parmtau', gibbs)"'
				}
				else {
					local blocksigma = `"block(`parmsigma')"'
					local blocktau = `"block(`parmtau')"'
				}
				//hierarchically centred (slphc): the intercepts' prior mean is mu + shift*b, an expression -> tausq by MH
				//(the Gibbs update needs a plain parameter as the mean; all Bayesian independent/centred fits failed, 02.12)
				if `slphc' local blocktau = `"block(`parmtau')"'
				//b as a free parameter (bxpar) in the slopes' prior mean: sigmasq by MH as well (Gibbs refused, slpprobe (b))
				if `slphc' local blocksigma = `"block(`parmsigma')"'
			}
			else if "`cov'" == "unstructured" {
				local blockvarcov = `"block({Sigma, matrix}, gibbs)"'
				//one block per study (intercept and slope together): much better mixing than one block for all
				local blockre
				qui levelsof `sid' if `touse', local(sidlevels)
				local kfirst 1
				foreach k of local sidlevels {
					local kb "`k'"
					if `kfirst' local kb "`k'bn"
					local kfirst 0
					local bslpk "`kb'.`sid'#2.`varx'"
					if `bcent' local bslpk "`kb'.`sid'#c.`slopevar'"
					local blockre `"`blockre' block({`events':`kb'.`sid'} {`events':`bslpk'})"'
				}
			}
		}
		//general design
		if "`cov'" == "" & strpos("`model'", "random") != 0 {
			*tokenize `variableterms'
			*macro shift
			*local variableterms `*'
			
			if "`interaction'" != "" {
				//Rewrite the regexpression if interaction terms are present; discard the main terms and add hash to the interaction term
				local neoterms
				foreach term of local variableterms {
					if strpos("`term'", "#") != 0 {					
						local term = subinstr("`term'", "#", "##", 1)					
						local neoterms "`neoterms' `term'"
					}
				}
				local variableterms "`neoterms'"
			}
			
			local neoregexpression = `"i.`sid' `variableterms'"'
			
			//Assign re priors
			local priorsid = `"prior({`events':i.`sid'}, normal({`events':mu}, `exptau'))"'			
			local priortau = `"prior(`parmtau', `priortau')"'
			
			//Hierarchical centring (default; nohcentre switches it off): a continuous covariate constant within studies
			//leaves the likelihood and enters the prior mean of the study intercepts, intercept_k ~ N(mu + b*x_k, tau2).
			//Same model, but b no longer competes with the study intercepts in the likelihood: far better mixing
			//(bcg + lat: Rc 1.69 -> 1.01, lat 0.061 = frequentist). The study intercepts then carry b*x_k; mu and b keep
			//their meaning. Study intercepts sampled one by one (split; one joint block does not mix), tausq by MH.
			//Not with interaction, at() or prediction: their predictions change the covariate in the likelihood.
			//hcterms: the terms as in the regression expression (c.lat or lat), for removal; hcterms then holds the
			//variable names (= parameter names {events:lat})
			local hcterms
			local hcraw
			if "$metapreg_nohc" == "" & "`interaction'" == "" & inlist("`link'", "", "logit", "log") {
				foreach t of local variableterms {
					local tv "`t'"
					if substr("`tv'", 1, 2) == "c." local tv = substr("`tv'", 3, .)
					if strpos("`tv'", ".") | strpos("`tv'", "#") continue
					cap confirm numeric variable `tv', exact
					if _rc continue
					tempvar hmin hmax
					qui egen double `hmin' = min(`tv') if `touse', by(`sid')
					qui egen double `hmax' = max(`tv') if `touse', by(`sid')
					qui count if `touse' & `hmin' != `hmax'
					local hcconst = (r(N) == 0)
					drop `hmin' `hmax'
					if `hcconst' {
						local hcterms "`hcterms' `tv'"
						local hcraw "`hcraw' `t'"
					}
				}
				local hcterms = strtrim("`hcterms'")
				if "`hcterms'" != "" & ((!inlist("$metapreg_atn", "", "0")) | ("$metapreg_bpseudo" == "1")) {
					noi di as txt "NOTE: no hierarchical centring of `hcterms' with at() or prediction: check the Gelman-Rubin Rc"
					local hcterms
				}
			}
			if "`hcterms'" != "" {
				local lterms : list variableterms - hcraw
				local neoregexpression = `"i.`sid' `lterms'"'
				qui levelsof `sid' if `touse', local(hcslev)
				local priorsid
				local kfirst 1
				foreach k of local hcslev {
					local kb "`k'"
					if `kfirst' local kb "`k'bn"
					local kfirst 0
					local hcmean "{`events':mu}"
					foreach t of local hcterms {
						qui sum `t' if `touse' & `sid' == `k', meanonly
						local hcmean "`hcmean' + {`events':`t'}*(`=r(mean)')"
					}
					local priorsid `"`priorsid' prior({`events':`kb'.`sid'}, normal(`hcmean', `exptau'))"'
				}
			}
													
			if	`refsampling' == 1 {
				local blocksid = `"block({`events':i.`sid'}, split)"'
			}
			else if `refsampling' == 2 {
				local blocksid = `"block({`events':i.`sid'}, reffects)"'
			}
			else if `refsampling' == 3 {
				local blocksid = `"reffects(`sid')"'
			}
			if strpos("`varprior'", "igamma") != 0 { 
				local blocktau = `"block(`parmtau', gibbs)"'
			}
			else {
				local blocktau = `"block(`parmtau')"'
			}
		}

		//assign fe priors			
		if "`variableterms'" != "" {
			local priorfe = `"prior({`events':`variableterms'}, `feprior')"'
		}
		//hierarchical centring: the centred covariates are free parameters {events:lat} (not c.lat), outside the likelihood
		if "`hcterms'" != "" {
			local priorfe
			if "`lterms'" != "" local priorfe = `"prior({`events':`lterms'}, `feprior')"'
			local priorfe = `"`priorfe' prior({`events':`hcterms'}, `feprior')"'
		}
		
		if "`cov'" != "freeint" {
			local priormu = `"prior({`events':mu}, `feprior')"'
		}
		if "`cov'" == "freeint" {
			local priormu = `"prior({`events':i.`sid'}, `feprior')"'
		}
		
		//block
		if "`cov'" == "unstructured" {
			local blockmu = `"block({`events':mu})"'
		}
		else if "`cov'" == "freeint" {
			local blockmu = `"block({`events':i.`sid'})"'
		}
		else  { 
			local blockmu = `"block({`events':mu})"'
		}
		//cov(independent), hierarchically centred: mu and b enter the intercepts' prior mean together (mu + shift*b),
		//so their posteriors are strongly correlated -> one block (separate blocks: long tails in b, codingtests 06.12)
		if `slphc' & "`cov'" == "independent" {
			local blockmu = `"block({`events':mu} {`events':`bxpar'})"'
			local blockvarx
		}
		
		if "`variableterms'" != "" {
			local blockfe = `"block({`events':`variableterms'})"'
		}
		//hierarchical centring: the centred covariates with mu (they enter the same prior means), study intercepts one
		//by one, tausq by MH (gibbs needs a common prior mean)
		if "`hcterms'" != "" {
			local blockmu = `"block({`events':mu} {`events':`hcterms'})"'
			local blockfe
			if "`lterms'" != "" local blockfe = `"block({`events':`lterms'})"'
			local blocksid = `"block({`events':i.`sid'}, split)"'
			local blocktau = `"block(`parmtau')"'
		}
		
		if strpos("`modelopts'", "adapt") == 0 {
			local adapt "adaptation(maxiter(50))"
		}
		if "`link'" == "log" {
			local inits "init1({`events':}  runiform(0, 0.1)) init2({`events':}  runiform(-0.1, 0)) init3({`events':}  runiform(-0.01, 0.01))"
		}
		
		//Starting values for all chains from a frequentist fit of the same fixed part with a study random intercept
		//(melogit): fixed effects, tau2 (and sigma2 = tau2), study intercepts at mu. Logit link, no interaction.
		//Without them some chains can start far away and get stuck (e.g. bcg with lat). If the fit or bayesmh with
		//these values fails, the default starting values are used.
		local initall
		if "`link'" == "logit" & "`interaction'" == "" & strpos("`modelopts'", "init") == 0 {
			tempname fb
			//same specification as the frequentist fit: a variable of ones for mu (fixed and the study random intercept);
			//melogit, else meqrlogit
			tempvar one
			qui gen byte `one' = 1
			local fxterms
			foreach t of local regexpression {
				if "`t'" == "mu" local fxterms "`fxterms' `one'"
				else local fxterms "`fxterms' `t'"
			}
			cap qui melogit (`events' `fxterms' if `touse' & `total' > 0, noconstant) || (`sid': `one', noconstant), binomial(`total') intpoints(7)
			local frc = _rc
			if `frc' {
				cap qui meqrlogit (`events' `fxterms' if `touse' & `total' > 0, noconstant) || (`sid': `one', noconstant), binomial(`total') intpoints(7)
				local frc = _rc
			}
			if `frc' {
				cap qui melogit (`events' `fxterms' if `touse' & `total' > 0, noconstant) || (`sid': `one', noconstant), binomial(`total') intmethod(laplace)
				local frc = _rc
			}
			if `frc' {
				cap qui meqrlogit (`events' `fxterms' if `touse' & `total' > 0, noconstant) || (`sid': `one', noconstant), binomial(`total') laplace
				local frc = _rc
			}
			if `frc' noi di as txt "NOTE: no frequentist fit for the starting values; default starting values used"
			if `frc' == 0 {
				mat `fb' = e(b)
				local fnames : colnames `fb'
				local feqs : coleq `fb'
				local initspec
				local bmu
				local bvx
				local ftau2
				local k 0
				foreach nm of local fnames {
					local ++k
					local eq : word `k' of `feqs'
					local v = `fb'[1, `k']
					//fixed part: equation = depvar (melogit/meqrlogit); robust to other equation names (bxprobe2 07.12:
					//cov(unstructured) got no fixed-effect starting values)
					if "`eq'" == "`events'" | (substr("`eq'", 1, 1) != "/" & substr("`eq'", 1, 3) != "lns" & !strpos("`nm'", "var(") & !strpos("`nm'", "cov(")) {
						if strpos("`nm'", "b.") | strpos("`nm'", "o.") continue
						if "`nm'" == "_cons" continue
						if "`nm'" == "`one'" local nm "mu"
						if "`nm'" == "mu" {
							local bmu = `v'
							if "`cov'" == "freeint" continue
						}
						if "`varx'" != "" & "`nm'" == "2.`varx'" local bvx = `v'
						if "`varx'" != "" & "`nm'" == "2.`varx'" local nm "`bxpar'"
						local initspec "`initspec' {`events':`nm'} `v'"
						if "`hcterms'" != "" & `: list nm in hcterms' local hb_`nm' = `v'
					}
					else if strpos("`nm'", "var(") local ftau2 = max(`v', 0.05)
					else if "`eq'" == "lns1_1_1" local ftau2 = max(exp(2*`v'), 0.05)
				}
				if "`ftau2'" != "" {
					if "`exptau'" != "" local initspec "`initspec' {tausq} `ftau2'"
					if "`expsigma'" != "" local initspec "`initspec' {sigmasq} `ftau2'"
					//cov(unstructured): Sigma at diag(tau2) (unset, chains 2+ draw it from the iWishart prior: "invalid
					//initial state", chains stuck, bxprobe 06.12)
					if "`cov'" == "unstructured" {
						tempname sinit
						mat `sinit' = (`ftau2', 0 \ 0, `ftau2')
						local initspec "`initspec' {Sigma,m} `sinit'"
					}
				}
				//study intercepts at mu, named one by one (first level has the bn base: fvset base none)
				if "`bmu'" != "" & "`cov'" != "freeint" {
					qui levelsof `sid' if `touse', local(slev)
					local kfirst 1
					foreach k of local slev {
						local kb "`k'"
						if `kfirst' local kb "`k'bn"
						local kfirst 0
						local smu = `bmu'
						foreach t of local hcterms {
							qui sum `t' if `touse' & `sid' == `k', meanonly
							if "`hb_`t''" != "" local smu = `smu' + `hb_`t''*r(mean)
						}
						if `slphc' & "`bvx'" != "" local smu = `smu' + $metapreg_zshift*`bvx'
						local initspec "`initspec' {`events':`kb'.`sid'} `smu'"
						//study slopes (cov(independent/commonint)) at the common slope
						if `"`priorslopes'"' != "" & "`bvx'" != "" & !`bcent' local initspec "`initspec' {`events':`kb'.`sid'#2.`varx'} `bvx'"
						//centred: study deviations start at 0
						if `"`priorslopes'"' != "" & `bcent' & !`slphc' local initspec "`initspec' {`events':`kb'.`sid'#c.`slopevar'} 0"
						//hierarchically centred: study slopes start at the common slope
						if `"`priorslopes'"' != "" & `slphc' & "`bvx'" != "" local initspec "`initspec' {`events':`kb'.`sid'#c.`slopevar'} `bvx'"
						//cov(unstructured): study slopes at their prior mean (0 centred, the common slope 0/1)
						if "`cov'" == "unstructured" & `bcent' local initspec "`initspec' {`events':`kb'.`sid'#c.`slopevar'} 0"
						if "`cov'" == "unstructured" & !`bcent' & "`bvx'" != "" local initspec "`initspec' {`events':`kb'.`sid'#2.`varx'} `bvx'"
					}
				}
				if "`initspec'" != "" local initall "initall(`initspec')"
			}
		}
						
		#delim ;
		capture `echo' $metapreg_bver bayesmh `events' `neoregexpression' if `touse', noconstant `lkll'  
			`priorre' `priorvarcov' `priorslopes' `priorsid'  `priormu' `priorvarx' `priortau' `priorsigma' `priorfe'
			`blockfe' `blockvarx' `blockmu' `blockslopes' `blocksid' `blocksigma' `blocktau' `blockvarcov' `blockre' `inits' `initall'
			nchains(`nchains') thinning(`thinning') burnin(`burnin') mcmcsize(`mcmcsize') rseed(`rseed')
			`saving' `adapt' `modelopts'
			;
		#delimit cr 
		local success = _rc	
		if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
		if `success' != 0 & "`initall'" != "" {
			noi di as txt "NOTE: starting values from the frequentist fit not accepted; default starting values used"
			#delim ;
			capture `echo' $metapreg_bver bayesmh `events' `neoregexpression' if `touse', noconstant `lkll'  
				`priorre' `priorvarcov' `priorslopes' `priorsid'  `priormu' `priorvarx' `priortau' `priorsigma' `priorfe'
				`blockfe' `blockvarx' `blockmu' `blockslopes' `blocksid' `blocksigma' `blocktau' `blockvarcov' `blockre' `inits'
				nchains(`nchains') thinning(`thinning') burnin(`burnin') mcmcsize(`mcmcsize') rseed(`rseed')
				`saving' `adapt' `modelopts'
				;
			#delimit cr 
			local success = _rc	
			if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
		}
	}
	
		*If not converged, exit and offer possible solutions
	if `success' != 0 {
		di as error "Model fitting failed"
		di as error "Try fitting a simpler model or better model option specifications"
		exit `success'
	}
	
	return local model "`model'"
	return local lnvar = "`lnvar'"
	return local sd = "`sd'"
	if "`bxpar'" != "" & "`bxpar'" != "2.`varx'" {
		return local bxfrom "{`events':2.`varx'}"
		return local bxto "{`events':`bxpar'}"
	}
end
	
/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS: FITMODEL +++++++++++++++++++++++++
							Fit the regression model
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
	 
cap program drop fitmodel
program define fitmodel, rclass
	#delimit ;
	syntax varlist [if] [in], 
		[model(string) progress regexpression(string) sid(varname) studyid(varname) p(string) interaction
		level(integer 95) mpair mcbnetwork pcbnetwork abnetwork general comparative nested(string) cov(string) link(string) 
		bayesest(string asis) inference(string) 
		slopevar(string)
		refsampling(string) 
		feprior(string asis)
		varprior(string asis)
		nchains(integer 3)
		thinning(integer 5) /*5*/
		burnin(integer 5000) /*5000*/
		mcmcsize(integer 3000) /*3000*/
		rseed(integer 1)		
		*]
	;
	#delimit cr
	marksample touse, strok 
	
	local modelopts `"`options'"'
	
	if "`progress'" != "" {
		local echo noisily
	}
	
	//Prepare common macros
	tokenize `varlist'
	local events = "`1'"
	local total = "`2'"
	
	if "`cov'" != "" {	
		if ("`comparative'`mpair'" != "" ) & ("`cov'" != "commonslope")  {
			local slope "2.`nested'"
			//centred coding: the random slope on -0.5/+0.5 (slopevar); the fixed part keeps 0/1
			if "`slopevar'" != "" local slope "`slopevar'"
		}

		local varx "`nested'"
	}
	else {
		local varx
	}
	
	if (strpos("`regexpression'", "mu") != 0) | ("`abnetwork'" != "" & "`model'" == "random"){
		local intercept "mu"
	}
	
	if "`comparative'`mpair'" != "" & ("`cov'" == "commonint" | "`cov'" == "freeint")  { 
		local intercept
	}

	if "`inference'" == "frequentist" {
		if "`cov'" != "" {
			if "`cov'" == "unstructured" {
				local cov "cov(`cov')"
			}
			else {				
				//if free intercepts, then remove mu and base for study
				if "`cov'" == "freeint" {			
					fvset base none `sid'	
					gettoken mu regexpression: regexpression
					local regexpression = "i.`sid' `regexpression'"
				}
				local cov
			}
		}
		else {
			local cov
		}
	
		if "`abnetwork'" != ""  {
			fvset base none `nested'
			
			if "`model'" == "random" {
				local nested = `"|| (`nested': mu, noconstant)"'
			}
		}
		else {
			local nested
		}
		//Specify the engine
		if "`link'" == "logit" {	
			if _caller() >= 16 {
				local fitcommand "melogit"
			}
			else {
				local fitcommand "meqrlogit"
			}
		}
		else if "`link'" == "log" {
			local fitcommand "mepoisson"
		} 
		else {
			local fitcommand "mecloglog"
		}
	}
	
	if "`inference'" == "bayesian" {
		if  "`bayesest'" != "" {
			local saving = `"saving(`bayesest', replace)"'
		}
				
		if "`feprior'" == "" {
			local feprior = "normal(0, 10)"
			*local feprior = "uniform(-10, 10)"
		}
		
		if "`link'" == "log" {
			local lkll "likelihood(poisson, exposure(`total'))"
		}
		
		if "`link'" == "logit" {
			local lkll "likelihood(binomial(`total'))"	
		}
	}
	
	//fit bayesian fixed
	if "`model'" == "bayesfixed" {
		if "`link'" == "log" {
			local inits "init1({`events':}  runiform(0, 0.1)) init2({`events':}  runiform(-0.1, 0)) init3({`events':}  runiform(-0.01, 0.01))"
		}
		
		//if saturated, then remove mu and base for study
		if strpos("`regexpression'" , "`studyid'") != 0 {			
			fvset base none `studyid'	
			gettoken mu regexpression: regexpression
		}
		
		local priorfe = `" prior({`events':`regexpression'}, `feprior')"'
		local blockfe = `"block({`events':`regexpression'})"'
			
		#delim ;
		capture `echo' bayesmh `events' `regexpression' if `touse', noconstant  `lkll'  /*likelihood(binomial(`total'))*/ 
			`priormu' `priorfe' 
			`blockfe' `blockmu' `inits'
			nchains(`nchains') thinning(`thinning') burnin(`burnin') mcmcsize(`mcmcsize') rseed(`rseed')
			`saving'
			;
		#delimit cr 
		local success = _rc			
		if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
	}
	
	//fit bayesian re
	local lnvar = 0
	local sd = 0
	if "`model'" == "bayesrandom" {
			
		if "`varprior'" == "" {
			if "`cov'" == "unstructured" {
				local varprior = "iwishart(2,3,I(2))"
				*local varprior = "wishart(2,3,I(2))"
			}
			else {
				local varprior "igamma(0.01, 0.01)"
				*local varprior "igamma(0.1, 0.1)"
				
				if "`cov'" != "commonslope" &  "`comparative'" != "" {
					local expsigma = `"{sigmasq}"'
					local parmsigma = `"{sigmasq}"'
					local priorsigma =  "`varprior'"
				}
				if "`cov'" != "commonint" & "`cov'" != "freeint" {
					local exptau = `"{tausq}"'
					local parmtau = `"{tausq}"'
					local priortau =  "`varprior'"
				}
			}
		}
		else {
			if ("`cov'" != "unstructured") & ("`cov'" != "") {
				if "`cov'" != "commonslope" {
					local expsigma = `"{sigmasq}"'
					local parmsigma = `"{sigmasq}"'
					local priorsigma =  "`varprior'"
				}
				if "`cov'" != "commonint" & "`cov'" != "freeint" {				
					local exptau = `"{tausq}"'
					local parmtau = `"{tausq}"'
					local priortau =  "`varprior'"
				}
			}
		}

		fvset base none `sid'
			
		gettoken mu variableterms: regexpression
						
		if "`cov'" != "" {
			tokenize `variableterms'
			macro shift
			local variableterms `*'
			
			if "`interaction'" != "" {
				//Rewrite the regexpression if interaction terms are present; discard the main terms and add hash to the interaction term
				local neoterms
				foreach term of local variableterms {
					if strpos("`term'", "#") != 0 {					
						local term = subinstr("`term'", "#", "##", 1)					
						local neoterms "`neoterms' `term'"
					}
				}
				local variableterms "`neoterms'"
			}
			
			if 	"`cov'" == "commonint" {
				local neoregexpression = `"mu i.`sid'#2.`varx' `variableterms'"'
			}
			else if "`cov'" == "commonslope" {
				if "`interaction'" == "" { 
					local neoregexpression = `"i.`sid' 2.`varx' `variableterms'"'
				}
				else {
					local neoregexpression = `"i.`sid' `variableterms'"'
				}
			}
			else {
				//freeint, independent or unstructured
				local neoregexpression = `"i.`sid' i.`sid'#2.`varx' `variableterms'"'
			}
			
			//Assign re priors
			if "`cov'" == "commonint"  |  "`cov'" == "freeint"{
				local priorslopes = `"prior({`events':i.`sid'#2.`varx'}, normal({`events':2.`varx'}, `expsigma'))"'
				local priorsigma = `"prior(`parmsigma', `priorsigma')"'
			}
			else if "`cov'" == "commonslope" {
				local priorsid = `"prior({`events':i.`sid'}, normal({`events':mu}, `exptau'))"'			
				local priortau = `"prior(`parmtau', `priortau')"'
			}
			else if "`cov'" == "independent" {
				local priorslopes = `"prior({`events':i.`sid'#2.`varx'}, normal({`events':2.`varx'}, `expsigma'))"'
				local priorsid = `"prior({`events':i.`sid'}, normal({`events':mu}, `exptau'))"'	
				
				local priorsigma = `"prior(`parmsigma', `priorsigma')"'
				local priortau = `"prior(`parmtau', `priortau')"'
			}
			else if "`cov'" == "unstructured" {
				local priorre = `"prior({`events':i.`sid' i.`sid'#2.`varx'}, mvnormal(2, {`events':mu}, {`events':2.`varx'}, {Sigma, matrix}))"'
				local priorvarcov = `"prior({Sigma, matrix}, `varprior')"'
			}
						
			if "`interaction'" == "" {
				//prior
				local priorvarx = `"prior({`events':2.`varx'}, `feprior')"'
				
				//block
				local blockvarx = `"block({`events':2.`varx'})"'
			}
			
			if "`cov'" == "commonint" | "`cov'" == "freeint"  {
				if	`refsampling' == 1 {
					local blockslopes = `"block({`events':i.`sid'#2.`varx'}, split)"'
				}
				else if `refsampling' == 2  {
					local blockslopes = `"block({`events':i.`sid'#2.`varx'}, reffects)"'
				}
				if strpos("`varprior'", "gamma") != 0 { 
					local blocksigma = `"block(`parmsigma', gibbs)"'
				}
				else {
					local blocksigma = `"block(`parmsigma')"'
				}
			}			
			else if "`cov'" == "commonslope" {
				if	`refsampling' == 1 {
					local blocksid = `"block({`events':i.`sid'}, split)"'
				}
				else if `refsampling' == 2 {
					local blocksid = `"block({`events':i.`sid'}, reffects)"'
				}
				else if `refsampling' == 3 {
					local blocksid = `"reffects(`sid')"'
				}
				if strpos("`varprior'", "gamma") != 0 { 
					local blocktau = `"block(`parmtau', gibbs)"'
				}
				else {
					local blocktau = `"block(`parmtau')"'
				}
			}
			else if "`cov'" == "independent" {
				if	`refsampling' == 1 {
					local blockslopes = `"block({`events':i.`sid'#2.`varx'}, split)"'
				}
				else if `refsampling' == 2  {
					local blockslopes = `"block({`events':i.`sid'#2.`varx'}, reffects)"'
				}
				if strpos("`varprior'", "gamma") != 0 { 
					local blocksigma = `"block(`parmsigma', gibbs)"'
					local blocktau = `"block(`parmtau', gibbs)"'
				}
				else {
					local blocksigma = `"block(`parmsigma')"'
					local blocktau = `"block(`parmtau')"'
				}
			}
			else if "`cov'" == "unstructured" {
				local blockvarcov = `"block({Sigma, matrix}, gibbs)"'
				//one block per study (intercept and slope together): much better mixing than one block for all
				local blockre
				qui levelsof `sid' if `touse', local(sidlevels)
				local kfirst 1
				foreach k of local sidlevels {
					local kb "`k'"
					if `kfirst' local kb "`k'bn"
					local kfirst 0
					local blockre `"`blockre' block({`events':`kb'.`sid'} {`events':`kb'.`sid'#2.`varx'})"'
				}
			}
		}
		//general design
		if "`cov'" == "" & strpos("`model'", "random") != 0 {
			*tokenize `variableterms'
			*macro shift
			*local variableterms `*'
			
			if "`interaction'" != "" {
				//Rewrite the regexpression if interaction terms are present; discard the main terms and add hash to the interaction term
				local neoterms
				foreach term of local variableterms {
					if strpos("`term'", "#") != 0 {					
						local term = subinstr("`term'", "#", "##", 1)					
						local neoterms "`neoterms' `term'"
					}
				}
				local variableterms "`neoterms'"
			}
			
			local neoregexpression = `"i.`sid' `variableterms'"'
			
			//Assign re priors
			local priorsid = `"prior({`events':i.`sid'}, normal({`events':mu}, `exptau'))"'			
			local priortau = `"prior(`parmtau', `priortau')"'
													
			if	`refsampling' == 1 {
				local blocksid = `"block({`events':i.`sid'}, split)"'
			}
			else if `refsampling' == 2 {
				local blocksid = `"block({`events':i.`sid'}, reffects)"'
			}
			else if `refsampling' == 3 {
				local blocksid = `"reffects(`sid')"'
			}
			if strpos("`varprior'", "gamma") != 0 { 
				local blocktau = `"block(`parmtau', gibbs)"'
			}
			else {
				local blocktau = `"block(`parmtau')"'
			}
		}

		//assign fe priors			
		if "`variableterms'" != "" {
			local priorfe = `"prior({`events':`variableterms'}, `feprior')"'
		}
		
		if "`cov'" != "freeint" {
			local priormu = `"prior({`events':mu}, `feprior')"'
		}
		if "`cov'" == "freeint" {
			local priormu = `"prior({`events':i.`sid'}, `feprior')"'
		}
		
		//block
		if "`cov'" == "unstructured" {
			local blockmu = `"block({`events':mu})"'
		}
		else if "`cov'" == "freeint" {
			local blockmu = `"block({`events':i.`sid'})"'
		}
		else  { 
			local blockmu = `"block({`events':mu})"'
		}
		
		if "`variableterms'" != "" {
			local blockfe = `"block({`events':`variableterms'})"'
		}
		
		if strpos("`modelopts'", "adapt") == 0 {
			local adapt "adaptation(maxiter(50))"
		}
		if "`link'" == "log" {
			local inits "init1({`events':}  runiform(0, 0.1)) init2({`events':}  runiform(-0.1, 0)) init3({`events':}  runiform(-0.01, 0.01))"
		}
						
		#delim ;
		capture `echo' bayesmh `events' `neoregexpression' if `touse', noconstant `lkll' /*likelihood(binomial(`total')) */ 
			`priorre' `priorvarcov' `priorslopes' `priorsid'  `priormu' `priorvarx' `priortau' `priorsigma' `priorfe'
			`blockfe' `blockvarx' `blockmu' `blockslopes' `blocksid' `blocksigma' `blocktau' `blockvarcov' `blockre' `inits'
			nchains(`nchains') thinning(`thinning') burnin(`burnin') mcmcsize(`mcmcsize') rseed(`rseed')
			`saving' `adapt' `modelopts'
			;
		#delimit cr 
		local success = _rc	
		if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
	}

	/*===========================Frequentist models===========================================*/
	//Fit cbbetabin - common beta beta-binomial
	if "`model'" == "cbbetabin" {
		//Default iterations
		if strpos(`"`modelopts'"', "iterate") == 0  {
			local iterate = `"iterate(100)"'
		}
			
		qui xtset `sid'
		
		capture `echo' xtnbreg `events' `regexpression' if `touse', fe `modelopts' `iterate' l(`level')	
		local success = _rc	
		if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
	}
	
	//Fit crbetabin - common rho beta-binomial
	if "`model'" == "crbetabin" {
		//Default iterations
		if strpos(`"`modelopts'"', "iterate") == 0  {
			local iterate = `"iterate(100)"'
		}
				
		if "`comparative'" != "" {
			local nterms = wordcount("`regexpression'")
			if `nterms' > 1 {
				local term2 : word 3 of `regexpression'
				if strpos("`term2'", ".`studyid'") == 2 {
					qui xtset `sid'				
					local regexpression = subinword("`regexpression'", "`term2'", "`sid'", 1)
				}
			}
		}
		
		//if saturated, then remove mu and base for study
		if strpos("`regexpression'" , "`studyid'") != 0 & "`comparative'" == "" {			
			fvset base none `studyid'	
			gettoken mu regexpression: regexpression
		}		
		capture `echo' betabin `events' `regexpression' if `touse', noconstant n(`total') link(`link') `modelopts' `iterate' l(`level')	
		local success = _rc
		if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
	}
			
	//Fit the FE model
	if ("`model'" == "fixed") |("`model'" == "hexact"){		
		if "`link'" == "logit" { 
			capture `echo' binreg `events' `regexpression' if `touse', noconstant n(`total') ml `modelopts' l(`level')
		}
		else if "`link'" == "log" { 
			capture `echo' poisson `events' `regexpression' if `touse', noconstant  exposure(`total') `modelopts' l(`level')	
		}
		else {
			capture `echo' glm `events' `regexpression' if `touse', noconstant family(binomial `total') link(cloglog) ml `modelopts' l(`level')	
		}
		local success = _rc
		if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
	}
	
	//Fit the ME model
	if ("`model'" == "random") {
		if (strpos(`"`modelopts'"', "intpoi") == 0) & (strpos(`"`modelopts'"', "lapl") == 0)  {
			qui count if `touse'
			if `=r(N)' < 7 {
				local ipoints = `"intpoints(`=r(N)')"'
			}
		}
		else {
			qui count if `touse'
			local nobs =r(N)
			
			local oldopts `"`modelopts'"'
			local modelopts
			while `"`oldopts'"' != "" {
				gettoken first oldopts : oldopts
				if strpos(`"`first'"', "intpoi")!= 0  {
					local b1 = strpos(`"`first'"', "(") + 1
					local b2 = strpos(`"`first'"', ")") 
					local oldpoints = substr(`"`first'"', `b1', `=`b2'-`b1'')
					if `oldpoints' > `nobs' {
						local ipoints = `"intpoints(`nobs')"'
					}
					local first
				}
				local modelopts "`modelopts' `first'"
				if "`first'" == "" {
					local local modelopts "`modelopts' `oldopts'"
					continue, break
				}
			}
		}
		//Default iterations
		if strpos(`"`modelopts'"', "iterate") == 0  {
			if "`fitcommand'" == "meqrlogit" {
				local iterate = `"iterate(30)"'
			}
			else {
				local iterate = `"iterate(100)"'
			}
		}
		
		//First trial
		local try = 1
		if "`link'" == "log" {
			#delim ;
			capture `echo' `fitcommand' (`events' `regexpression' if `touse', noconstant exposure(`total'))|| 
			  (`sid': `slope'  `intercept', `cov' noconstant) `nested',
			  `ipoints' `modelopts' l(`level') `iterate';
			#delimit cr 

		}
		else {
			#delim ;
			capture `echo' `fitcommand' (`events' `regexpression' if `touse', noconstant)|| 
			  (`sid': `slope'  `intercept', `cov' noconstant) `nested' ,
			  binomial(`total') `ipoints' `modelopts' l(`level') `iterate';
			#delimit cr 
		}
		
		local success = _rc
		if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
		local converged = e(converged)
		
		//Try dnumerical and intmethod(gh) second time
		if  ("`fitcommand'" == "melogit") & (`success' != 0) & strpos(`"`modelopts'"', "dnumerical") == 0 & strpos(`"`modelopts'"', "intme") == 0 {
			
			local ++try
			#delim ;
			capture `echo' `fitcommand' (`events' `regexpression' if `touse', noconstant)|| 
			  (`sid': `slope' `intercept', `cov' noconstant) `nested' ,
			  binomial(`total') `ipoints' dnumerical intmethod(gh) `modelopts' l(`level') `iterate';
			#delimit cr 
			
			local success = _rc
			if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
			local converged = e(converged)
		}
		
		//Got to meqrlogit if melogit fails
		if  ("`fitcommand'" == "melogit") & (`success' != 0)  {
			local fitcommand = "meqrlogit"
			local iterate = `"iterate(30)"'
			
			local ++try
			#delim ;
			capture `echo' `fitcommand' (`events' `regexpression' if `touse', noconstant)|| 
			  (`sid': `slope' `intercept', `cov' noconstant) `nested' ,
			  binomial(`total') `ipoints' `modelopts' l(`level') `iterate';
			#delimit cr 
			
			local success = _rc
			if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
			local converged = e(converged)
		}
		
		if (`success' != 0) & ("`fitcommand'" == "meqrlogit") & (strpos(`"`modelopts'"', "from") == 0) {
			//First fit laplace to get better starting values
			noi di _n"*********************************** ************* ***************************************" 
			noi di as txt _n "Just a moment - Obtaining better initial values "
			noi di   "*********************************** ************* ***************************************" 
			local lapsuccess 1
			
			local ++try	
			#delim ;
			capture `echo'  `fitcommand' (`events' `regexpression' if `touse', noconstant)|| 
				(`sid': `slope' `intercept', `cov' noconstant) `nested' ,
				binomial(`total') laplace l(`level') `iterate';
			#delimit cr 
			
			local lapsuccess = _rc //0 is success
			if `lapsuccess' == 1 exit 1  //Break: stop, do not treat as a failed fit
			local converged = e(converged)
			
			if `lapsuccess' == 0 {
				qui estimates table
				tempname initmat
				mat `initmat' = r(coef)

				local ninits = rowsof(`initmat')
				forvalues e = 1(1)`ninits' {
					local init = `initmat'[`e', 1]
					if `init' != .b {
						if `e' == 1 {
							local inits = `"`init'"'
						}
						else {
							local inits = `"`inits', `init'"'
						}
					}
				}
				mat `initmat' = (`inits')
			
				local inits = `"from(`initmat', copy)"'
				
					
				//second trial with initial values
				local ++try
				#delim ;
				capture `echo'  `fitcommand' (`events' `regexpression' if `touse', noconstant)|| 
				  (`sid': `slope' `intercept', `cov' noconstant) `nested' ,
				  binomial(`total') `ipoints'  `inits' l(`level') `iterate';
				#delimit cr 
				
				local success = _rc
				if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
				local converged = e(converged)
			}
		}
		
		/*//Try to refineopts 3 times
		if strpos(`"`modelopts'"', "refineopts") == 0 & ("`fitcommand'" == "meqrlogit") {
			local try = 1
			while `try' < 3 & `converged' == 0 {
			
				#delim ;					
				capture noisily  `fitcommand' (`events' `regexpression' if `touse', noconstant)|| 
					(`sid': `varx' , `cov') `nested' ,
					binomial(`total') `ipoints'  l(`level') refineopts(iterate(`=10 * `try'')) `iterate';
				#delimit cr 
				
				local success = _rc
				if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
				local converged = e(converged)
				local try = `try' + 1
			}
		}*/
		
		*Try matlog + refineopts if still difficult
		if (strpos(`"`modelopts'"', "matlog") == 0) & ("`fitcommand'" == "meqrlogit") & ((`converged' == 0) | (`success' != 0)) {
			if strpos(`"`modelopts'"', "refineopts") == 0 {
				local refineopts = "refineopts(iterate(50))"
			}
			local ++try
			#delim ;
			capture `echo'  `fitcommand' (`events' `regexpression' if `touse', noconstant )|| 
				(`sid': `slope' `intercept', `cov' noconstant) `nested' ,
				binomial(`total') `ipoints'  l(`level') `refineopts' matlog `iterate';
			#delimit cr
			
			local success = _rc 
			if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
			
			local converged = e(converged)
		}
		
		*Try laplace if not for other commands
		if (`success' != 0) & ("`fitcommand'" != "meqrlogit") & (strpos(`"`modelopts'"', "laplac") == 0) {
			#delim ;
			capture `echo'  `fitcommand' (`events' `regexpression' if `touse', noconstant )|| 
				(`sid': `slope'  `intercept', `cov' noconstant) `nested' ,
				binomial(`total') `modelopts' l(`level') intmethod(laplace) `iterate';
			#delimit cr
			
			local success = _rc 
			if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
			local converged = e(converged)		
		}
	}
	//Revert to FE if ME fails
	if (`success' != 0) & ("`model'" == "random") {	
		noi di as error _n "NOTE: the random-effects model could not be fitted (last error r(`success')); a fixed-effects model is fitted instead."
		noi di as error "      Results below are from the fixed-effects model. Consider a simpler covariance (cov()) or fewer interaction terms.
		if "`link'" == "logit" { 
			capture `echo' binreg `events' `regexpression' if `touse', noconstant n(`total') ml `modelopts' l(`level')
		}
		else if "`link'" == "log"   {
			capture `echo' glm `events' `regexpression' if `touse', noconstant family(poisson) exposure(`total') link(log) ml `modelopts' l(`level')	
		}
		else {
			capture `echo' glm `events' `regexpression' if `touse', noconstant family(binomial `total') link(cloglog) ml `modelopts' l(`level')	
		}
		local success = _rc
		if `success' == 1 exit 1  //Break: stop, do not treat as a failed fit
		local model "fixed"
	}
	*If not converged, exit and offer possible solutions
	if `success' != 0 {
		di as error "Model fitting failed"
		di as error "Try fitting a simpler model or better model option specifications"
		exit `success'
	}

	return local model "`model'"
	return local lnvar = "`lnvar'"
	return local sd = "`sd'"
	/*if "`model'" == "hexact" {
		return matrix absexact = `absexact'
	}*/
end

	/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS: metadta_PROPCI +++++++++++++++++++++++++
								CI for proportions
	++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
	cap program drop metapreg_propci
	program define metapreg_propci

		syntax varlist [if] [in], p(name) se(name)lowerci(name) upperci(name) [icimethod(string) level(real 95)]
		
		qui {	
			tokenize `varlist'
			gen `p' = .
			gen `lowerci' = .
			gen `upperci' = .
			gen `se' = .
			
			count `if' `in'
			forvalues i = 1/`r(N)' {
				local N = `1'[`i']
				local n = `2'[`i']

				cii proportions `N' `n', `icimethod' level(`level')
				
				replace `p' = r(proportion) in `i'
				replace `lowerci' = r(lb) in `i'
				replace `upperci' = r(ub) in `i'
				replace `se' =  r(se) in `i'
			}
		}
	end
/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS: LONGSETUP +++++++++++++++++++++++++
							Transform data to long format
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
cap program drop longsetup
program define longsetup

syntax varlist, rid(name) [assignment(name) event(name) total(name) idpair(name) mpair  mcbnetwork pcbnetwork abnetwork general comparative panelize]

	qui {
	
		tokenize `varlist'
		
		if "`mcbnetwork'" != "" {		
			/*4 variables per study : a b c d*/
			gen `event'1 = `1' + `2'  /* a + b */
			gen `event'0 = `1' + `3'  /* a + c */
			gen `total'1 = `1' + `2' + `3' + `4'  /* n */
			gen `total'0 = `1' + `2' + `3' + `4'  /* n */
			gen `assignment'1 = `5'
			gen `assignment'0 = `6'
		}
		if "`mpair'" != "" {		
			/*4 variables per study : a b c d*/
			gen `event'1 = `1' + `2'  /* a + b */
			gen `event'0 = `1' + `3'  /* a + c */
			gen `total'1 = `1' + `2' + `3' + `4'  /* n */
			gen `total'0 = `1' + `2' + `3' + `4'  /* n */
		}
		else if "`pcbnetwork'" != ""  {
			/*3 variables per study : n1 n2 N*/
			gen `event'1 = `1'  /* n1 */
			gen `event'0 = `2'  /* n2 */
			gen `total'1 = `3'  /* N */
			gen `total'0 = `3'  /* N */
			gen `assignment'1 = `4'
			gen `assignment'0 = `5'
		}
		else if "`panelize'" != "" {
			gen `event'1 = `1'  /* successes */
			gen `event'0 = `2'  /* failures */
		}
		
		gen `rid' = _n	
		if "`panelize'" != ""  {
			reshape long `event', i(`rid') j(`idpair')
		}
		else {		
			reshape long `event' `total' `assignment', i(`rid') j(`idpair')
		}
	}	
end	


/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS: WIDESETUP +++++++++++++++++++++++++
							Transform data to wide format
	+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
	cap program drop widesetup
	program define widesetup, rclass

	syntax varlist, sid(varlist) idpair(varname) [sortby(varlist) jvar(varname) mpair mcbnetwork pcbnetwork abnetwork general comparative]

		qui {
			tokenize `varlist'

			tempvar modey diffy
			*if "`mcbnetwork'" == "" {
				tempvar jvar
				gen `jvar' = `idpair' - 1
			*}
			
			/*Check for varying variable and store them*/
			ds
			local vnames = r(varlist)
			local vlist
			foreach v of local vnames {	
				cap drop `modey' `diffy'
				bysort `sid': egen `modey' = mode(`v'), minmode
				egen `diffy' = diff(`v' `modey')
				sum `diffy'
				local sumy = r(sum)

				local in 0
				foreach str of local varlist {
					if `in' {
					continue, break	
					}
					if "`v'" =="`str'" {
						local in 1
					}
				}
				
				if (!`in') & (`sumy' > 0) & "`v'" != "`jvar'" & "`v'" != "`idpair'" {
					local vlist "`vlist' `v'"
				}
			}
			cap drop `modey' `diffy'
			
			sort `sid' `jvar' `sortby'
			
			/*2 variables per study : n N*/			
			reshape wide `1' `2'  `idpair' `vlist', i(`sid') j(`jvar')
			local cc0 = `idpair'0[1]
			local cc1 = `idpair'1[1]
			local idpair0 : lab `idpair' `cc0'
			local idpair1 : lab `idpair' `cc1'
			
			return local vlist = "`vlist'"
			return local cc0 = "`idpair0'"
			return local cc1 = "`idpair1'"
		}
	end	
/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS: PREP4SHOW +++++++++++++++++++++++++
							Prepare data for display table and graph
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
cap program drop prep4show
program define prep4show

	#delimit ;
	syntax varlist, [exactorout(name) poprrout(name) poprdout(name) poplrrout(name) rrout(name) rdout(name)  poporout(name) poplorout(name) orout(name) 
		popabsout(name)  exactabsout(name) absout(name) absoutp(name) sortby(varlist)  by(varname) hetout(name) model(string) 
		groupvar(varname) se(varname) summaryonly nooverall nosubgroup outplot(string) grptotal(name) download(string asis) 
		indvars(varlist) depvars(varlist) dp(integer 2) stratify pcont(integer 0) level(integer 95)  inference(string)
		comparative abnetwork general pcbnetwork mpair mcbnetwork aliasdesign(string) enhance stat(string) prediction
		]
	;
	#delimit cr
	tempvar  expand serror
	
	//at() rows are for the summary tables only: the forest plot and itable use copies without them
	if "$metapreg_atn" != "" & "$metapreg_atn" != "0" {
		foreach m in exactorout poprrout poprdout poplrrout rrout rdout poporout poplorout orout popabsout exactabsout absout absoutp {
			if "``m''" == "" continue
			cap confirm matrix ``m''
			if _rc continue
			tempname noat`m'
			at_droprows ``m'', out(`noat`m'')
			local `m' `noat`m''
		}
	}
	//summary matrix of the plotted measure (prediction columns 7-11)
	local predmat
	if "`outplot'" == "abs" local predmat "`popabsout'"
	else if "`outplot'" == "rr" local predmat "`poprrout'"
	else if "`outplot'" == "lrr" local predmat "`poplrrout'"
	else if "`outplot'" == "rd" local predmat "`poprdout'"
	else if "`outplot'" == "or" local predmat "`poporout'"
	else if "`outplot'" == "lor" local predmat "`poplorout'"
	
	tokenize `varlist'
	 
	local id = "`1'"
	local cid = "`2'"
	local use = "`3'"
	local label = "`4'"
	local es = "`5'"
	local lci = "`6'"
	local uci = "`7'"
	local modeles = "`8'"
	local modellci = "`9'"
	local modeluci = "`10'"
	
	if "`se'" !="" {
		gen `serror' = `se'
	}
	else{
		gen `serror' = 0
	}
	
	if "`outplot'" != "abs" & "`abnetwork'" != "" & "`aliasdesign'" == "" {
		local summaryonly "summaryonly"
	}
	
	if "`stat'" == "Median" {
		local statscol = 3
	}
	else {
		local statscol = 1
	}
	
	if "`outplot'" == "lor" | "`outplot'" == "lrr"  {
		local transform "ln"
	}
	
	if "`inference'" == "bayesian" {
		local enhance 
	}
	
	qui {	
		gen `expand' = 1
	
		//Groups
		if "`groupvar'" != "" {	
			
			bys `groupvar' : egen `grptotal' = count(`id') //# studies in each group
			gsort `groupvar' `sortby' `id'
			bys `groupvar' : replace `expand' = 1 + 1*(_n==1) + 3*(_n==_N) 
			expand `expand'
			
			gsort `groupvar' `sortby' `id' `expand'
			bys `groupvar' : replace `use' = -2 if _n==1  //group label
			bys `groupvar' : replace `use' = 2 if _n==_N-2  //summary
			bys `groupvar' : replace `use' = 4 if _n==_N-1  //prediction
			bys `groupvar' : replace `use' = 3 if _n==_N //blank */
			replace `id' = `id' + 1 if `use' == 1
			replace `id' = `id' + 2 if `use' == 2  //summary 
			replace `id' = `id' + 3 if `use' == 4  //Prediction
			replace `id' = `id' + 4 if `use' == 3 //blank
			
			*replace `label' = "Summary" if `use' == 2 
			//Label: say which statistic summarises the simulations (median/mean)
			local grplab "Group summary"
			local grpisqopen " ("
			if !inlist("`model'", "hexact", "crbetabin") & "`stat'" != "" {
				local grplab "Group summary (`=lower("`stat'")')"
				local grpisqopen " (`=lower("`stat'")'; "
			}
			replace `label' = "`grplab'" if `use' == 2 
			replace _WT = . if `use' == 2 
						
			*qui label list `groupvar'
			*local nlevels = r(max)
			
			qui levelsof `groupvar', local(codelevels)
			local nlevels : word count `r(levels)'
			
			*foreach l of local codelevels {
			forvalues l = 1/`nlevels' {
				local groupcode : word `l' of `codelevels'
				local lab:label `groupvar' `groupcode'
				
				if "`outplot'" == "abs" {
					if "`model'" == "hexact" {
						local S_1 = `exactabsout'[`l', 1]
						local S_3 = `exactabsout'[`l', 5]
						local S_4 = `exactabsout'[`l', 6]
					}
					else {
						if "`model'" != "crbetabin" {
							local S_1 = `popabsout'[`l', `statscol']
							local S_3 = `popabsout'[`l', 4]
							local S_4 = `popabsout'[`l', 5]
							
							
							//Get Conditional CI
							local C_1 = `absout'[`=`pcont' +`l'', 1]
							local C_3 = `absout'[`=`pcont' +`l'', 5]
							local C_4 = `absout'[`=`pcont' +`l'', 6]
						}
						else {
							//Get Conditional CI
							local S_1 = `absout'[`=`pcont' +`l'', 1]
							local S_3 = `absout'[`=`pcont' +`l'', 5]
							local S_4 = `absout'[`=`pcont' +`l'', 6]
						}
						

						if "`enhance'" != "" {
							if "`model'" != "crbetabin" {
								//if simulated RE more than 5 times larger, replace with conditional stats 
								if (`=(`S_4' - `S_3')/(`C_4' - `C_3')' > 5) & (`C_4' == .) & (`C_3' == .)  {
									local S_3 = `C_3'
									local S_4 = `C_4'
								}
							}
							
							//if simulated FE variance 5 times larger replace with exact
							cap confirm matrix `exactabsout'
							if _rc == 0 {
							
								//Get exact estimates
								local E_1 = `exactabsout'[`l', 1]
								local E_3 = `exactabsout'[`l', 5]
								local E_4 = `exactabsout'[`l', 6]
								local nstudies = `exactabsout'[`l', 9]   //number of studies
								local np0 = `exactabsout'[`l', 10]    //number of zero p's
								local np1 = `exactabsout'[`l', 11]   //number of 1 p's
								
								if  (`nstudies' == `np0') | (`nstudies' == `np1')  {
									local S_3 = `E_3'
									local S_4 = `E_4'
								}
							}
						}
					}
					
					//Prediction for a new study in the group (columns 7, 10, 11 of the summary of the plotted measure)
					local S_5 = .
					local S_6 = .
					local S_7 = .
					if "`prediction'" != "" & "`model'" != "hexact" & "`model'" != "crbetabin" & "`predmat'" != "" {
						cap confirm matrix `predmat'
						if _rc == 0 {
							if colsof(`predmat') >= 11 & rowsof(`predmat') >= `l' {
								local S_7 = `predmat'[`l', 7]
								local S_5 = `predmat'[`l', 10]
								local S_6 = `predmat'[`l', 11]
							}
						}
					}
					if "`model'" == "random" & "`indvars'" == "" & "`stratify'" !="" {
						local isq = `hetout'[`l', 5]
						local phet = `hetout'[`l', 3]
						replace `label' = "Group summary" + "`grpisqopen'Isq = " + string(`isq', "%10.`=`dp''f") + "%, p = " + string(`phet', "%10.`=`dp''f") + ")" if (`use' == 2) & (`groupvar' == `groupcode') & (`grptotal' > 2)  & (`isq' != .)	
					}	 
				}
				else {
					if "`model'" == "hexact" {
						local S_1 = `transform'(`exactorout'[`l', 1])
						local S_3 = `transform'(`exactorout'[`l', 3])
						local S_4 = `transform'(`exactorout'[`l', 4])
					}
					else {
						if strpos("`outplot'", "rd") != 0 {
							if "`model'" != "crbetabin" {
								local S_1 = `poprdout'[`l', `statscol']
								local S_3 = `poprdout'[`l', 4]
								local S_4 = `poprdout'[`l', 5]
																						
								//Conditional stats
								local C_1 = (`rdout'[`l', 1])
								local C_3 = (`rdout'[`l', 5])
								local C_4 = (`rdout'[`l', 6])
							}
							else {
								//Conditional stats
								local S_1 = (`rdout'[`l', 1])
								local S_3 = (`rdout'[`l', 5])
								local S_4 = (`rdout'[`l', 6])
							}
						}
						if strpos("`outplot'", "rr") != 0 {
							if "`model'" != "crbetabin" {
								if "`outplot'" == "rr" {
									local S_1 = `poprrout'[`l', `statscol']
									local S_3 = `poprrout'[`l', 4]
									local S_4 = `poprrout'[`l', 5]
								}
								else {
									local S_1 = `poplrrout'[`l', `statscol']
									local S_3 = `poplrrout'[`l', 4]
									local S_4 = `poplrrout'[`l', 5]
								}
								
								//Conditional stats
								local C_1 = `transform'(`rrout'[`l', 1])
								local C_3 = `transform'(`rrout'[`l', 5])
								local C_4 = `transform'(`rrout'[`l', 6])
							}
							else {
								//Conditional stats
								local S_1 = `transform'(`rrout'[`l', 1])
								local S_3 = `transform'(`rrout'[`l', 5])
								local S_4 = `transform'(`rrout'[`l', 6])
							}
						}
						if strpos("`outplot'", "or") != 0 {
							if "`model'" != "crbetabin" {
								if "`outplot'" == "or" {
									local S_1 = `poporout'[`l', `statscol']
									local S_3 = `poporout'[`l', 4]
									local S_4 = `poporout'[`l', 5]
								}
								else {
									local S_1 = `poplorout'[`l', `statscol']
									local S_3 = `poplorout'[`l', 4]
									local S_4 = `poplorout'[`l', 5]
								}
								
								//Conditional stats
								local C_1 = `transform'(`orout'[`l', 1])
								local C_3 = `transform'(`orout'[`l', 5])
								local C_4 = `transform'(`orout'[`l', 6])
							}
							else {
								//Conditional stats
								local S_1 = `transform'(`orout'[`l', 1])
								local S_3 = `transform'(`orout'[`l', 5])
								local S_4 = `transform'(`orout'[`l', 6])
							}
						}
					}
					
					if "`enhance'" != "" & "`model'" != "crbetabin" {
					//if simulated more than 5 times larger, replace with conditional stats 
						if `=(`S_4' - `S_3')/(`C_4' - `C_3')' > 5 {
							local S_3 = `C_3'
							local S_4 = `C_4'
						}
					}
				}
				
				replace `label' = "`groupvar' = `lab'" if `use' == -2 & `groupvar' == `groupcode' & (("`abnetwork'" == "") |("`outplot'" == "abs" & "`abnetwork'" != ""))	
				replace `label' = "`lab'" if `use' == 2 & `groupvar' == `groupcode' & "`outplot'" != "abs" & "`abnetwork'" != ""		
				replace `es'  = `S_1' if `use' == 2 & `groupvar' == `groupcode'	
				replace `lci' = `S_3' if `use' == 2 & `groupvar' == `groupcode'	
				replace `uci' = `S_4' if `use' == 2 & `groupvar' == `groupcode'	
				if "`prediction'" != "" {
					//new study in the group: row l of the summary of the plotted measure (columns 7, 10, 11)
					foreach q in 5 6 7 {
						local S_`q' = .
					}
					if !inlist("`model'", "hexact", "crbetabin") & "`predmat'" != "" {
						cap confirm matrix `predmat'
						if _rc == 0 {
							if colsof(`predmat') >= 11 & rowsof(`predmat') >= `l' {
								local S_7 = `predmat'[`l', 7]
								local S_5 = `predmat'[`l', 10]
								local S_6 = `predmat'[`l', 11]
							}
						}
					}
					replace `lci' = `S_5' if `use' == 4 & `groupvar' == `groupcode'
					replace `uci' = `S_6' if `use' == 4 & `groupvar' == `groupcode'
					replace `es' = `S_7' if `use' == 4 & `groupvar' == `groupcode'
				}

				//Weights
				sum _WT if `use' == 1 & `groupvar' == `groupcode'
				local groupwt = r(sum)
				replace _WT = `groupwt' if `use' == 2 & `groupvar' == `groupcode'	
			}	
		}
		else {
			egen `grptotal' = count(`id') //# studies total
		}
		//Overall
		if "`overall'" == "" {		
			gsort  `groupvar' `sortby' `id' 
			replace `expand' = 1 + 3*(_n==_N)
			expand `expand'
			gsort  `groupvar' `sortby' `id' `expand'
			replace `use' = 4 if _n==_N  //Prediction
			replace `use' = 5 if _n==_N-1  //Overall
			replace `use' = 3 if _n==_N-2 //blank
			replace `id' = `id' + 3 if _n==_N  //Prediction
			replace `id' = `id' + 2 if _n==_N-1  //Overall
			replace `id' = `id' + 1 if _n==_N-2 //blank

			//Fill in the right info
			if "`outplot'" == "abs" {				
				if "`model'" == "hexact" {
					local nrows = rowsof(`exactabsout')
					local S_1 = `exactabsout'[`nrows', 1]
					local S_3 = `exactabsout'[`nrows', 5]
					local S_4 = `exactabsout'[`nrows', 6]
				}
				else if "`model'" == "crbetabin" {
					local nrows = rowsof(`absout')
					local S_1 = `absout'[`nrows', 1]
					local S_3 = `absout'[`nrows', 5]
					local S_4 = `absout'[`nrows', 6]
				}
				else {
					local nrows = rowsof(`popabsout')
					local S_1 = `popabsout'[`nrows', `statscol']
					local S_3 = `popabsout'[`nrows', 4]
					local S_4 = `popabsout'[`nrows', 5]
				}		
			}
			else {
				if "`model'" == "hexact" {
					local nrows = rowsof(`exactorout')
					local S_1 = `transform'(`exactorout'[`nrows', 1])
					local S_3 = `transform'(`exactorout'[`nrows', 3])
					local S_4 = `transform'(`exactorout'[`nrows', 4])
				}
				else if "`model'" == "crbetabin" {
					if strpos("`outplot'", "rd") != 0 {
						local nrows = rowsof(`rdout')
						
						local S_1 = `rdout'[`nrows', 1]
						local S_3 = `rdout'[`nrows', 4]
						local S_4 = `rdout'[`nrows', 5]
					}
					
					if strpos("`outplot'", "rr") != 0 {
						local nrows = rowsof(`rrout')
						local S_1 = `transform'(`rrout'[`nrows', 1])
						local S_3 = `transform'(`rrout'[`nrows', 5])
						local S_4 = `transform'(`rrout'[`nrows', 6])
					}
					
					if strpos("`outplot'", "or") != 0 {
						local nrows = rowsof(`orout')
						
						local S_1 = `transform'(`orout'[`nrows', 1])
						local S_3 = `transform'(`orout'[`nrows', 5])
						local S_4 = `transform'(`orout'[`nrows', 6])
					}
				}
				else {
					if strpos("`outplot'", "rd") != 0 {
						local nrows = rowsof(`poprdout')
						
						local S_1 = `poprdout'[`nrows', `statscol']
						local S_3 = `poprdout'[`nrows', 4]
						local S_4 = `poprdout'[`nrows', 5]
					}
					
					if strpos("`outplot'", "rr") != 0 {
						local nrows = rowsof(`poprrout')
						if "`outplot'" == "rr" {
							local S_1 = `poprrout'[`nrows', `statscol']
							local S_3 = `poprrout'[`nrows', 4]
							local S_4 = `poprrout'[`nrows', 5]
						}
						else {
							local S_1 = `poplrrout'[`nrows', `statscol']
							local S_3 = `poplrrout'[`nrows', 4]
							local S_4 = `poplrrout'[`nrows', 5]
						}
					}
					
					if strpos("`outplot'", "or") != 0 {
						local nrows = rowsof(`poporout')
						if "`outplot'" == "or" {
							local S_1 = `poporout'[`nrows', `statscol']
							local S_3 = `poporout'[`nrows', 4]
							local S_4 = `poporout'[`nrows', 5]
						}
						else {
							local S_1 = `poplorout'[`nrows', `statscol']
							local S_3 = `poplorout'[`nrows', 4]
							local S_4 = `poplorout'[`nrows', 5]
						}
					}
				}
			}
			//Label: say which statistic summarises the simulations (median/mean)
			local sumlab "Overall summary"
			local isqopen "("
			if !inlist("`model'", "hexact", "crbetabin") & "`stat'" != "" {
				local sumlab "Overall summary (`=lower("`stat'")')"
				local isqopen "(`=lower("`stat'")'; "
			}
			replace `label' = "`sumlab'" if `use' == 5
			
			if "`model'" == "random" & "`indvars'" == ""  & "`outplot'" == "abs" {
				local nrows = rowsof(`hetout')
				local isq = `hetout'[`nrows', 5]
				local phet = `hetout'[`nrows', 3]
				*replace `label' = "Overall (Isq = " + string(`isq', "%10.`=`dp''f") + "%, p = " + string(`phet', "%10.`=`dp''f") + ")" if `use' == 3
				*replace `label' = "Population `stat' (Isq = " + string(`isq', "%10.`=`dp''f") + "%, p = " + string(`phet', "%10.`=`dp''f") + ")" if `use' == 5 & (`isq' != .)	
				replace `label' = "Overall summary `isqopen'Isq = " + string(`isq', "%10.`=`dp''f") + "%, p = " + string(`phet', "%10.`=`dp''f") + ")" if `use' == 5 & (`isq' != .)	
			}
					
			replace `es' = `S_1' if `use' == 5	
			replace `lci' = `S_3' if `use' == 5
			replace `uci' = `S_4' if `use' == 5
			replace _WT = . if (`use' == 5) & ("`stratify'" != "")
			replace _WT = 100 if (`use' == 5) & ("`stratify'" == "")
			//Predictions
			if "`prediction'" != "" & !inlist("`model'", "hexact", "crbetabin") & "`predmat'" != "" {
				cap confirm matrix `predmat'
				if _rc == 0 {
					if colsof(`predmat') >= 11 {
						local nrows = rowsof(`predmat')
						replace `es' = `predmat'[`nrows', 7] if `use' == 4 & _n==_N
						replace `lci' = `predmat'[`nrows', 10] if `use' == 4 & _n==_N
						replace `uci' = `predmat'[`nrows', 11] if `use' == 4 & _n==_N
					}
				}
			}
		}
		count if `use'==1 
		replace `grptotal' = `=r(N)' if `use'==5
		replace `grptotal' = `=r(N)' if _n==_N
		
		replace `label' = "" if `use' == 3
		//4 is prediction: its own row under the summary, es = median of the new-study distribution
		replace `label' = "Prediction (new study)" if `use' == 4
		replace `es' = . if `use' == 3 | `use' == -2
		replace `lci' = . if `use' == 3 | `use' == -2
		replace `uci' = . if `use' == 3 | `use' == -2
				
		gsort `groupvar' `sortby'  `id' 
	}
	qui {
		replace `modeles' = . if `use' != 1
		replace `modellci' = . if `use' != 1
		replace `modeluci' = . if `use' != 1
		replace _WT = . if `use'==3 | `use'==-2 | `use'==4
	}	
	if `"`download'"' != "" {
		local ZOVE -invnorm((100-`level')/200)
		preserve
		qui {
			cap drop _ES  _SE _LCI _UCI _USE _LABEL _MODELES _MODELLCI _MODELUCI
			gen _ES = `es'
			gen _SE = `serror'
			gen _LCI = `lci'
			gen _UCI = `uci'
			gen _USE = `use'
			gen _LABEL = `label'
			gen _ID = `id'
			gen _MODELES = `modeles'
			gen _MODELLCI = `modellci'
			gen _MODELUCI = `modeluci'
			replace _ID = _n
			replace _SE = ( `uci' - `lci')/(2*`ZOVE') if _SE == 0
			
			*keep if _USE == 1
			keep `depvars' `indvars' `groupvar' _ES _SE _LCI _UCI _USE _ESAMPLE _WT _LABEL _ID _MODELES _MODELLCI _MODELUCI 
		}
		di "*********************************************************************"
		di _n "Saving data....."
		di "Note: For n=N or n=0, _SE=0"
		di "and approximated with _SE = (_UCI – _LCI)/(2*Z(`level'))"
		noi save `download', replace
		
		restore, preserve
	}
	qui {
				
		if "`abnetwork'" == "" | ("`abnetwork'" != "" & "`outplot'" == "abs") {
			drop if (`use' == 2 | `use' == 5) & (`grptotal' == 1)  //drop summary if 1 study
		}
		drop if (`use' == 1 & "`summaryonly'" != "" & `grptotal' > 1) | (`use' == 2 & "`subgroup'" != "") | (`use' == 5 & "`overall'" != "") | (`use' == 4 & ("`prediction'" == "" | `lci' == . | `uci' == .)) //Drop unnecessary rows
		
		if "`abnetwork'" != "" & "`outplot'" != "abs" & "`aliasdesign'" != "comparative" {
			drop if `use' == 1 | `use' == -2
			replace `use' = 1 if `use' == 2
		}

		gsort `groupvar' `sortby' `id'
				
		replace `id' = _n
		
		gsort `groupvar' `use' -`es'
		
		replace `cid' = _n		
	}
end	
/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS: DISPTAB +++++++++++++++++++++++++
							Prepare data for display table and graph
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
cap program drop disptab
program define disptab
	#delimit ;
	syntax varlist, [noSUBgroup noOVErall level(integer 95) sumstat(string asis) model(string)
	dp(integer 2) power(integer 0) nowt smooth icimethod(string) scimethod(string) groupvar(varname) 
	design(string) aliasdesign(string) outplot(string) summaryonly stat(string) inference(string) leftcollabel(string asis)]
	;
	#delimit cr
	
	tempvar rid id use label es lci uci grptotal modeles modellci modeluci
	tokenize `varlist'
	qui {
		gen `id' = `1'
		gen `use' = `2'
		gen `label' = `3'
		gen double `es' = `4'
		gen double `lci' = `5'
		gen double `uci' = `6'
		gen `grptotal' = `7'
		
		if "`smooth'" !="" {
			gen double `modeles' = `8'
			gen double `modellci' = `9'
			gen double `modeluci' = `10'
		}
	}
	
	if "`outplot'" != "abs" & "`design'" == "abnetwork" & "`aliasdesign'" == "" {
		local summaryonly "summaryonly"
	}
		
	preserve
		tempvar tlabellen 
		//study label
		local studylb: variable label `label'
		if "`studylb'" == "" {
			local studylb "`leftcollabel'"
		}		
		local studylen = strlen("`studylb'")
	 
		qui gen `tlabellen' = strlen(`label')
		qui summ `tlabellen' if `use' == 1 
			
		//+3: the longest label fits before "|" with one space (was +2: the longest label always wrapped)
		//at least as wide as "Overall summary (median)" (24): summary labels did not fit and wrapped
		local nlen = `=max(r(max), 24) + 3' 
		local nlens = strlen("`sumstat'")
		
		local level: displ %2.0f `level'
		local start: displ %2.0f `=`nlen'/2 - `studylen'/2 + 2'
		
		di as res _n "***********************************************************************"
		if "`smooth'" != "" {
			di as res "{pmore2} Stratum specific `sumstat' :  Observed (Smoothed) {p_end}"
		}
		else {
			di as res "{pmore2} Stratum specific `sumstat'  {p_end}"
		}
		di as res    "***********************************************************************" 
		
		local colstat = int(`=`nlen' + `nlens'*0.5')
		
		
		if "`wt'" =="" {
			local dispwt "% Weight"
		}
		
		//Find the length of the estimates
		qui {
			tempvar hold holdstr slimest
			
			gen `hold' = `uci'*(10^`power')
			replace `hold' = `lci'*(10^`power') if `hold' == .
			replace `hold' = `es'*(10^`power') if `hold' == .
			
			tostring `hold', gen(`holdstr') format(%10.`dp'f) force
			gen `slimest' = strlen(strltrim(`holdstr'))
			sum `slimest'
			local est_i_len = r(max)
		}
		
		if "`smooth'" !="" {
			local open " ("
			local close ")"
			local aesclose "%1s"
			local aes "%`=`est_i_len''.`=`dp''f"
		}
		if "`summaryonly'"  == "" {
			if "`smooth'" == "" {
				local citext "- `icimethod' CI -"
			}
			else  {
				local citext "- `icimethod' (Wald) CI - "
			}
		}
		else {
			local citext "- Centile CI - "
		}
		if "`outplot'" == "abs" {
			if "`summaryonly'"  == "" {
				if "`smooth'" == "" {
					local citext "- `icimethod' CI -"
				}
				else  {
					if "`inference'" == "bayesian" {
						local citext "- `icimethod' (Centile) CI - "
					}
					else {
						local citext "- `icimethod' (Wald) CI - "
					}
				}
			}
			else {
				local citext "- Centile CI - "
			}
		}
		else {
			if "`smooth'" == "" {
				local citext "- `icimethod' CI -"
			}
			else  {
				local citext "- `icimethod' (Centile) CI - "
			}
		}	
		//several rows per study arm: the study rows are conditional margins (delta method), not n/N
		if "$metapreg_cond" != "" & "`summaryonly'" == "" {
			local citext = subinstr("`citext'", "`icimethod'", "conditional", 1)
			//without the dashes, so the header fits before "% Weight"
			local citext = strtrim(subinstr("`citext'", "-", "", .))
		}
		
		if "`outplot'" =="abs" & ("`design'" == "mpair" | "`design'" == "comparative" | "`aliasdesign'" == "comparative")  & "`groupvar'" != "" {
			qui {
				if "`smooth'" == "" {
					keep `id'  `use' `label' `es' `lci' `uci' `grptotal'  `groupvar' _WT
				}
				else {
					keep `id'  `use' `label' `es' `lci' `uci' `grptotal' `modeles' `modellci' `modeluci' `groupvar' _WT
				}
				bys `groupvar': egen `rid' = seq()
				//arms 0/1 whatever the coding of the first covariate (was groupvar - 1: assumed 1/2)
				tempvar garm
				egen `garm' = group(`groupvar')
				replace `groupvar' = `garm' - 1
				drop `garm'
				duplicates drop `groupvar' if `use'==3, force
				if "`smooth'" == "" {
					reshape wide `id' `label' `es' `lci' `uci' `grptotal' _WT, i(`rid') j(`groupvar')
				}
				else {
					reshape wide `id' `label' `es' `lci' `uci' `grptotal' `modeles' `modellci' `modeluci' _WT, i(`rid') j(`groupvar')
				}
				local label0 = `label'0[1]
				local label1 = `label'1[1]

				local nlen0 = strlen("`label0'")
				local nlen1 = strlen("`label1'")
				
				replace _WT0 = _WT0 + _WT1
				rename _WT0 _WT				
			}
			
			//Layout: per group Estimate, Lower, Upper in fixed-width cells
			local cw = cond("`smooth'" != "", 20, 10)
			local b0 = `nlen'
			local e0 = `b0' + 2
			local b1 = `e0' + 3*`cw' + 2
			local e1 = `b1' + 2
			local b2 = `e1' + 3*`cw' + 2
			local blk = `b1' - `b0' - 1
			
			local statlab
			if !inlist("`model'", "hexact", "crbetabin") & "`stat'" != "" {
				local statlab " (`=lower("`stat'")')"
			}
			if "`wt'" == "" {
				local wtsep `""+" _dup(10) "-""'
			}
			local sepline `"_dup(`=`b0'-1') "-" "+" _dup(`blk') "-" "+" _dup(`=`b2'-`b1'-1') "-" `wtsep'"'
			
			di _n as txt _col(`b0') "|" _col(`=`b0' + max(1, round((`blk' - `nlen0')/2))') "`label0'" ///
				_col(`b1') "|" _col(`=`b1' + max(1, round((`blk' - `nlen1')/2))') "`label1'" _col(`b2') "|"
			di as txt _col(`start') "`studylb'" _col(`b0') "|" ///
				_col(`e0') %`cw's "Estimate" %`cw's "`level'% Lower" %`cw's "`level'% Upper" _col(`b1') "|" ///
				_col(`e1') %`cw's "Estimate" %`cw's "`level'% Lower" %`cw's "`level'% Upper" _col(`b2') "|" "  `dispwt'"
			di as txt `sepline'
			
			qui count
			local N = r(N)
			local fmt "%10.`dp'f"
			local sc = 10^`power'
			
			forvalues i = 1(1)`N' {
				//Studies and summaries
				if inlist(`use'[`i'], 1, 2) {
					forvalues g = 0/1 {
						foreach s in es lci uci {
							local c`s'`g' = strtrim(string(``s''`g'[`i']*`sc', "`fmt'"))
							if "`smooth'" != "" & `use'[`i'] == 1 {
								if "`s'" == "es" local ms "`modeles'"
								if "`s'" == "lci" local ms "`modellci'"
								if "`s'" == "uci" local ms "`modeluci'"
								local c`s'`g' = "`c`s'`g''" + " (" + strtrim(string(`ms'`g'[`i']*`sc', "`fmt'")) + ")"
							}
						}
					}
					if `use'[`i'] == 1 {
						local rowlab = `label'0[`i']
					}
					else {
						di as txt `sepline'
						local rowlab "Summary`statlab'"
					}
					//Wrap a label wider than the label column onto its own line
					if strlen(`"`rowlab'"') > `nlen' - 3 {
						di _col(2) as txt `"`rowlab'"'
						local rowlab
					}
					local wtpart
					if "`wt'" == "" {
						local wtpart = string(_WT[`i'], "%10.`dp'f")
					}
					di _col(2) as txt `"`rowlab'"' _col(`b0') "|" ///
						as res _col(`e0') %`cw's "`ces0'" %`cw's "`clci0'" %`cw's "`cuci0'" ///
						as txt _col(`b1') "|" ///
						as res _col(`e1') %`cw's "`ces1'" %`cw's "`clci1'" %`cw's "`cuci1'" ///
						as txt _col(`b2') "|" as res %10s "`wtpart'"
				}
				//Blanks
				if (`use'[`i'] == 0 ){
					di as txt `sepline'
				}
			}
			if "`statlab'" != "" {
				di as txt "NOTE: Summaries are the `=lower("`stat'")' of the simulated posterior distribution"
			}
			if "$metapreg_degenobs" != "" {
				di as txt "NOTE: * no conditional estimate (degenerate fit, e.g. zero events): observed estimate with `icimethod' CI"
			}
		}
		else {		
		
			if "`smooth'" !=""  {			  
				di  _n  as txt _col(`start') "`studylb'" _col(`nlen') "|  "   _skip(5) "Estimate" ///
				  _col(`=`nlen' + `nlens' + 20') "`=(100-`level')/2'% "`"`citext'"'" `=100 - (100-`level')/2'%" _col(`=`nlen' + `nlens' + 60') "`dispwt'"  
				
				local colwt = int(`=`nlen' + `nlens' + 58')
			}
			else{
				di  _n  as txt _col(`start') "`studylb'" _col(`nlen') "|  "   _skip(5) "Estimate" ///
				  _col(`=`nlen' + `nlens' + 10') "`=(100-`level')/2'% "`"`citext'"'" `=100 - (100-`level')/2'%" _col(`=`nlen' + `nlens' + 37') "`dispwt'"
			
				local colwt = int(`=`nlen' + `nlens' + 35')
			}
			//% Weight right-aligned over the %10 weight values (header at colwt + 2); separator to the end of that column
			di  _dup(`=`nlen'-1') "-" "+" _dup(`=`colwt' + 10 - `nlen'') "-" 
			
			qui count
			local N = r(N)
			
			//Summary statistic in the summary labels (median/mean of the simulations)
			local statlab
			if !inlist("`model'", "hexact", "crbetabin") & "`stat'" != "" {
				local statlab " (`=lower("`stat'")')"
			}
			local lastsep 1
					
			forvalues i = 1(1)`N' {
				//Weight
				if "`wt'" =="" {
					local ww = _WT[`i']
				}
				//Group labels
				if ((`use'[`i']== -2)){ 
					di _col(2) as txt `label'[`i'] _col(`nlen') /*"|  "*/
					local lastsep 0
				}
				
				//Studies 
				if ((`use'[`i'] ==1)) {
							
					//Smooth estimates
					if "`smooth'" !="" {						
						local mes = "`=`modeles'[`i']*(10^`power')'"
						local mlci = "`=`modellci'[`i']*(10^`power')'"
						local muci = "`=`modeluci'[`i']*(10^`power')'"
					}
					
					//Wrap a label wider than the label column onto its own line
					local rowlab = `label'[`i']
					if strlen(`"`rowlab'"') > `nlen' - 3 {
						di _col(2) as txt `"`rowlab'"'
						local rowlab
					}
					di _col(2) as txt `"`rowlab'"' _col(`nlen') "|  "  ///
					_col(`colstat')  as res  %10.`=`dp''f  `es'[`i']*(10^`power')  "`open'" `aes' `mes' "`close'"  /// 
					_col(`=`nlen' + `nlens' + 5') %10.`=`dp''f `lci'[`i']*(10^`power') "`open'" `aes' `mlci'  `aesclose' "`close'"  ///
					_skip(5) %10.`=`dp''f `uci'[`i']*(10^`power') "`open'" `aes' `muci' "`close'"   _col(`colwt') %10.`=`dp''f `ww'
				}
				//Summaries
				if ( (`use'[`i']== 5) | ((`use'[`i']== 2) & (`grptotal'[`i'] > 1))){
					if ((`use'[`i']== 2) & (`grptotal'[`i'] > 1)) {
						di _col(2) as txt _col(`nlen') "|  " 
					}
					if (`use'[`i']== 2)	{
						local sumtext = "Group summary`statlab'"
					}
					else {
						local sumtext = "Overall summary`statlab'"			
					}
					//Wrap a label wider than the label column onto its own line
					if strlen("`sumtext'") > `nlen' - 3 {
						di _col(2) as txt "`sumtext'"
						local sumtext
					}
					if "`smooth'" != "" {
						di _col(2) as txt "`sumtext'" _col(`nlen') "|  "  ///
							_col(`=`colstat'+8') as res  %`=`est_i_len''.`=`dp''f  `es'[`i']*(10^`power') /// 
							_col(`=`nlen' + `nlens' + 22') %`=`est_i_len''.`=`dp''f `lci'[`i']*(10^`power') ///
							_skip(14) %`=`est_i_len''.`=`dp''f `uci'[`i']*(10^`power') _col(`colwt')  %10.`=`dp''f `ww'
					}
					else {
						di _col(2) as txt "`sumtext'" _col(`nlen') "|  "  ///
						_col(`colstat') as res  %10.`=`dp''f  `es'[`i']*(10^`power') /// 
						_col(`=`nlen' + `nlens' + 5') %10.`=`dp''f `lci'[`i']*(10^`power') ///
						_skip(5) %10.`=`dp''f `uci'[`i']*(10^`power') _col(`colwt')  %10.`=`dp''f `ww'
					}
				}
				//Prediction interval for a new study (under the summary it belongs to)
				if (`use'[`i'] == 4) & (`lci'[`i'] != .) & (`uci'[`i'] != .) {
					local predcol = cond("`smooth'" != "", `=`nlen' + `nlens' + 22', `=`nlen' + `nlens' + 5')
					local predfmt = cond("`smooth'" != "", "%`=`est_i_len''.`=`dp''f", "%10.`=`dp''f")
					local predskip = cond("`smooth'" != "", 14, 5)
					local predescol = cond("`smooth'" != "", `=`colstat'+8', `colstat')
					di _col(2) as txt "Prediction" _col(`nlen') "|  "  ///
						_col(`predescol') as res `predfmt' `es'[`i']*(10^`power') ///
						_col(`predcol') `predfmt' `lci'[`i']*(10^`power') ///
						_skip(`predskip') `predfmt' `uci'[`i']*(10^`power')
				}
				//Blanks: no two separator lines in a row
				if (`use'[`i'] == 0 | `use'[`i'] == 3  ){
					if !`lastsep' di as txt _dup(`=`nlen'-1') "-" "+" _dup(`=`colwt' + 10 - `nlen'') "-"		
					local lastsep 1
				}
				else if inlist(`use'[`i'], 1, 2, 5) {
					local lastsep 0
				}
			}
			if "`statlab'" != "" {
				di as txt "NOTE: Summaries are the `=lower("`stat'")' of the simulated posterior distribution"
			}
			if "$metapreg_degenobs" != "" {
				di as txt "NOTE: * no conditional estimate (degenerate fit, e.g. zero events): observed estimate with `icimethod' CI"
			}
			qui count if `use' == 4 & `lci' != . & `uci' != .
			if r(N) > 0 {
				local predwhat "proportion"
				if inlist("`outplot'", "rr", "lrr") local predwhat "proportion ratio"
				else if "`outplot'" == "rd" local predwhat "proportion difference"
				else if inlist("`outplot'", "or", "lor") local predwhat "odds ratio"
				di as txt "NOTE: Prediction: median and `level'% limits of the true `predwhat' in a new study"
			}
		}		
	restore, preserve
end

	/*++++++++++++++++	SUPPORTING FUNCTIONS: BUILDEXPRESSIONS +++++++++++++++++++++
				buildexpressions the regression and estimation expressions
	+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
	cap program drop buildregexpr
	program define buildregexpr, rclass
		
		syntax varlist, [interaction alphasort mcbnetwork pcbnetwork abnetwork general mpair comparative ipair(varname) ///
		inference(string) comparator(varname) baselevel(string) studyid(varname) model(string)]
		
		tempvar holder
		tokenize `varlist'

		if "`mcbnetwork'`pcbnetwork'`mpair'" == "" {
			macro shift 2
			local regressors "`*'"
		}
		else if "`mpair'"  != "" {
			macro shift 4
			local regressors "`*'"
			
			my_ncod `holder', oldvar(`ipair')
			drop `ipair'
			rename `holder' `ipair'
		}
		else {
			if "`mcbnetwork'" != "" {
				local Index = "`5'"
				local Comparator = "`6'"
				macro shift 6
				}
			else {
				local Index = "`4'"
				local Comparator = "`5'"
				macro shift 5
			}			
			local regressors "`*'"
			
			my_ncod `holder', oldvar(`Index')
			drop `Index'
			rename `holder' `Index'

			my_ncod `holder', oldvar(`ipair')
			drop `ipair'
			rename `holder' `ipair'
			
			my_ncod `holder', oldvar(`Comparator')
			drop `Comparator'
			rename `holder' `Comparator'
		}
		
		local p: word count `regressors'
		
		local catreg " "
		local contreg " "
		
		if ("`general'`comparative'" != "") {
			local regexpression = "mu"
		}
		else if "`mpair'" != "" {
			local regexpression = "mu i.`ipair'"	
		}
		else if "`mcbnetwork'`pcbnetwork'" != "" {
			if "`interaction'" != "" {				
				local regexpression = "ibn.`ipair'#ibn.`Comparator' i.`Index'"
				//nulllify
				local interaction
			}
			else {				
				if "`mcbnetwork'" != "" {
					*local regexpression = "mu i.`comparator' i.`index'"
					local regexpression = "mu i.`ipair' i.`Index'"						
				}
				else {
					local regexpression = "mu i.`ipair' i.`Index'"	
				}
			}
		}
		else { 
			*abnetwork 
			local regexpression 
		}
		if ("`model'" == "cbbetabin") {
			local regexpression2 = "mu"
			
			if "`abnetwork'" != "" {
				local regexpression2
			}
		}
		
		local basecode 1
		tokenize `regressors'
		local fvcont "$metapreg_fvcont"
		forvalues i = 1(1)`p' {	
		
			cap label list ``i'' //see if labelled
			local lrc = _rc
			//c.var: continuous whatever its label
			local vname "``i''"
			if `: list vname in fvcont' {
				local prefix_`i' "c"
			}
			else if `lrc' != 0 {
				cap confirm string variable ``i''  //check if string
				if _rc == 0 {
					if "`alphasort'" != "" {
						sort ``i''
					}
					my_ncod `holder', oldvar(``i'')
					drop ``i''
					rename `holder' ``i''
					local prefix_`i' "i"
				}
				else {
					capture confirm numeric var ``i''
					if _rc == 0 {
						local prefix_`i' "c"
						//few integer values: probably categorical without a value label (once per variable)
						local fvnoted "$metapreg_fvnoted"
						if !`: list vname in fvnoted' & "``i''" != "`studyid'" {
							cap assert ``i'' == round(``i'') if !missing(``i'')
							if _rc == 0 {
								qui levelsof ``i'', local(fvlev)
								local fvnlev : word count `fvlev'
								if `fvnlev' <= 5 {
									di as txt "NOTE: ``i'' has `fvnlev' integer values and no value label: treated as continuous; use i.``i'' if it is categorical"
								}
							}
							global metapreg_fvnoted "$metapreg_fvnoted ``i''"
						}
					}
				}
			}
			else {
				local prefix_`i' "i"
				
				//Labelled numeric: recode to 1..k (keeping the order and labels); downstream code assumes codes 1..k
				qui levelsof ``i'', local(levs)
				local nlevs : word count `levs'
				local firstlev : word 1 of `levs'
				local lastlev : word `nlevs' of `levs'
				if (`firstlev' != 1) | (`lastlev' != `nlevs') {
					tempvar recoded
					tempname newlab
					qui gen `recoded' = .
					local j = 0
					foreach l of local levs {
						local ++j
						local lab : label (``i'') `l'
						qui replace `recoded' = `j' if ``i'' == `l'
						label define `newlab' `j' `"`lab'"', modify
					}
					local vlab : variable label ``i''
					drop ``i''
					rename `recoded' ``i''
					if `"`vlab'"' != "" label var ``i'' `"`vlab'"'
					label copy `newlab' ``i'', replace
					label values ``i'' ``i''
				}
			}
			
			if "`baselevel'" != "" & `i'==1 {
				//Find the base level
			
				qui levelsof ``i'', local(codelevels)
				local nlevels : word count `r(levels)'
				
				local found = 0
				
				foreach l of local codelevels {
					local lab:label ``i'' `l'
					if "`lab'" == "`baselevel'" {
						local found = 1
						local basecode `l'
					}
					if `found' {
						continue, break
					}
				}
				if "`general'`comparative'" != "" {
					local prefix_`i' "ib`basecode'"
				}
			}
			//09.12.2026 Comparative: a continuous covariate constant in one arm and varying in the other (treated-only,
			//e.g. cone depth = 0 for all controls): the arm effect is then the effect at that constant. Warn (once per
			//variable); the user may centre it beforehand with armcentre.
			if "`comparative'" != "" & `i' > 1 & "`prefix_`i''" == "c" metapreg_armcheck `1' ``i''
			
			/*Add the proper expression for regression*/
			local regexpression2 = "`regexpression2' `prefix_`i''.``i''#c.mu"     //for cbbetabin
			local regexpression = "`regexpression' `prefix_`i''.``i''"   //for other models
				
			if `i' > 1 & "`interaction'" != "" {
				local regexpression = "`regexpression' `prefix_`i''.``i''#`prefix_1'.`1'"   //for cbbetabin
				local regexpression2 = "`regexpression2' `prefix_`i''.``i''#`prefix_1'.`1'#c.mu"	 //for other models			
			}
						
			if "``i''" == "`studyid'" {
				continue
			}
			//Pick out the interactor variable
			if `i' == 1 & "`interaction'" != "" {
				local varx = "``i''"
				local typevarx = "`prefix_`i''"
			}
			if strpos("`prefix_`i''","i")  != 0 {
				local catreg "`catreg' ``i''"
			}
			else {
				local contreg "`contreg' ``i''"
			}
		}
		
		if  "`comparative'" != "" {
			gettoken varx catreg : catreg
			local typevarx = "i"
			if `basecode' == 1 {
				local indexcode "2"
			}
			else {
				local indexcode "1"
			}
			local indexlab:label `varx' `indexcode'
			
			if strpos("`outplot'", "r") != 0 {
				local varxlabs "`varx' `indexlab' `baselab'"
			}
		}
			 
		if  "`pcbnetwork'`mcbnetwork'`mpair'" != "" { 
			/*if "`inference'" == "bayesian" & "`mcbnetwork'" != ""  {
				local varx = "`comparator'"
			}
			else {
				local varx = "`ipair'"	
			}*/
			local varx = "`ipair'"	
			local typevarx = "i"		
		}
		

		local pcont: word count `contreg'
		if "`typevarx'" != "" & "`typevarx'" == "c" {
			local ++pcont
		} 
		if `pcont' > 0 {
			local continuous = "continuous"
		}
		
		return local varx = "`varx'"
		return local typevarx  = "`typevarx'"			
		return local  regexpression = "`regexpression'"
		return local  regexpression2 = "`regexpression2'"
		if "`catreg'" != "" return local  catreg = "`catreg'"
		if "`contreg'" != "" return local  contreg = "`contreg'"
		return local basecode = "`basecode'"
		return local pcont = "`pcont'"
	end

/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS:  estp +++++++++++++++++++++++++
							Proportions after modelling
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
cap program drop estp
	program define estp, rclass
	
	syntax, rawestmat(name)  [link(string) scimethod(string) model(string)]
	
	if "`link'" == "cloglog" {
		local invfn "invcloglog"
	}
	else if "`link'" == "loglog" {
		if "`model'" == "crbetabin" {
			local invfn "exp(-exp(-"
			local closebracket "))"
		}
		else {
			local invfn "1 - invcloglog"
		}
	}
	else {
		local invfn "invlogit"
	}
	
	if "`scimethod'"== "t" {
		local statistic "t"
	}
	else {
		local statistic "z"
	}
	
	tempname matrixout
	mat `matrixout' = `rawestmat'
	
	local nrows = rowsof(`matrixout')
	local ncols = colsof(`matrixout')
			
	if `ncols' > 2 {	
		forvalues r = 1(1)`nrows' {
			mat `matrixout'[`r', 1] = `invfn'(`matrixout'[`r', 1])`closebracket' //p
			
			if "`link'" == "loglog" & "`model'" != "crbetabin" {
				mat `matrixout'[`r', 5] = `invfn'(`rawestmat'[`r', 6])`closebracket' //lower
				mat `matrixout'[`r', 6] = `invfn'(`rawestmat'[`r', 5])`closebracket' //upper
				mat `matrixout'[`r', 8] = `invfn'(`rawestmat'[`r', 9])`closebracket' //lower
				mat `matrixout'[`r', 9] = `invfn'(`rawestmat'[`r', 8])`closebracket' //upper
			}
			else {
				mat `matrixout'[`r', 5] = `invfn'(`matrixout'[`r', 5])`closebracket' //lower
				mat `matrixout'[`r', 6] = `invfn'(`matrixout'[`r', 6])`closebracket' //upper
				mat `matrixout'[`r', 8] = `invfn'(`matrixout'[`r', 8])`closebracket' //lower
				mat `matrixout'[`r', 9] = `invfn'(`matrixout'[`r', 9])`closebracket' //upper
			}
		}
		mat colnames `matrixout' = Mean SE(`link') `statistic'(`link') P>|z| z_Lower z_Upper P>|t| t_Lower t_Upper
	}
	else {
		forvalues r = 1(1)`nrows' {
			mat `matrixout'[`r', 1] = `invfn'(`matrixout'[`r', 1])`closebracket'  //lower
			mat `matrixout'[`r', 2] = `invfn'(`matrixout'[`r', 2])`closebracket'  //upper
		}
	}
	
	return matrix outmatrix = `matrixout' 
end	
	
	
/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS:  BAYEssummary +++++++++++++++++++++++++
							estimate log odds or proportions after modelling
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/	
	cap program drop bayessummary
	program define bayessummary, rclass
		syntax, estimates(string) studyid(varname) [event(varname) total(varname) DP(integer 2) model(string) varx(varname) typevarx(string) regexpression(string) ///
			comparator(varname) scimethod(string) mpair mcbnetwork pcbnetwork abnetwork general comparative stratify interaction ///
			catreg(varlist) contreg(varlist) power(integer 0) level(integer 95) by(varname) link(string) cov(string) baselevel(integer 1)]
		
		tempname absout loddsout exactabsout exactabsouti absexact etimat hpdmat
		tempvar subset insample hold holdleft holdright
		
		tokenize `regexpression'
		if "`mcbnetwork'`pcbnetwork'" != "" {
			 if "`interaction'" != "" {
				tokenize `2', parse(".")
			 }
			 else {
				tokenize `3', parse(".")
			 }
			local index "`3'"
			local catreg = "`3' `catreg'"
			local varx //nullify
		}
		if "`abnetwork'" != "" {
			tokenize `2', parse(".")
			local assignment "`3'"
			local catreg = "`3' `catreg'"
		}
		
		if "`interaction'" != "" & "`typevarx'" == "i" {
			local idpairconcat "#`varx'"
		}
		
		if "`typevarx'" == "i"  {
			if "`catreg'" == "" {
				local catreg = "`varx'"
			}
			else {
				if "`idpairconcat'" == "" & "`by'" != "`varx'" {
					local catreg "`varx' `catreg'"
				}
			}
		}
		else {
			if "`contreg'" == "" {
				local contreg = "`varx'"
			}
		}
		
		//Get the codes of varx
		if "`varx'" != "" & "`comparative'" != ""{
			qui levelsof `varx', local(varxcodes)
			
			local first : word 1 of `varxcodes'
			local second : word 2 of `varxcodes'
			
			if "`first'" == "`baselevel'" {
				local varxgrp1 "`first'"
				local varxgrp2 "`second'"
			}
			else {
				local varxgrp1 "`second'"
				local varxgrp2 "`first'"
			}
		}
		
		if "`mcbnetwork'`pcbnetwork'" != "" {
			local rownamesmaxlen : strlen local Index
			local rownamesmaxlen = max(`rownamesmaxlen', 10)
		}
		else {
			local rownamesmaxlen = 10 /*Default*/
		}
		
		local invfn "invlogit"
						
		local ncatreg 0
		local parmlodds
		local parmp
		
		local catvars = "`catreg'"
		if strpos("`regexpression'", "`studyid'") != 0 {
			local mu "muoff"
		}  
		
		local ncatreg 0
		if  "`cov'" == "freeint" | "`mu'" == "muoff" {
			foreach c of local catvars {
				qui levelsof `c', local(codelevels)
				local nlevels : word count `r(levels)'
				
				foreach l of local 	codelevels {
					local lab:label `c' `l'
					local lab = ustrregexra("`lab'", " ", "_")
					local nlen : strlen local lab
					local rownamesmaxlen = max(`rownamesmaxlen', min(`nlen', 32)) //Check if there is a longer name
					local rownames = "`c':`lab' `rownames'" 
				}
				local ncatreg = `nlevels' + `ncatreg'
			}
			mat `loddsout' = J(`ncatreg', 8, .)
			mat `absout' = J(`ncatreg', 8, .)
			mat colnames `loddsout' = Mean SD MCSE Median eti_Lower eti_Upper hpd_Lower hpd_Upper
			mat colnames `absout' = Mean SD MCSE Median eti_Lower eti_Upper hpd_Lower hpd_Upper
		}
		else {
			//Continuous covariates: one row at their means (as the frequentist row), averaged over the observed patterns
			//of the categorical covariates (weights as $metapreg_mwt); placed after the categorical rows (before Overall)
			local meanparmp
			local meanparmlodds
			if "`contreg'" != "" {
				tempvar bsamp bpat bwv
				qui gen byte `bsamp' = e(sample)
				local wvar = ustrregexra(`"$metapreg_mwt"', "^\[aw=(.*)\]$", "$1")
				if `"$metapreg_mwt"' == "" | "`wvar'" == `"$metapreg_mwt"' qui gen double `bwv' = 1
				else qui gen double `bwv' = `wvar'
				local meanxb "{`event':mu}"
				local meanvars
				foreach c of local contreg {
					local meanvars "`meanvars' `c'"
					//centred in the Bayesian fit: 0 at the mean
					local bcentered "$metapreg_bcentered"
					if `: list c in bcentered' continue
					qui summ `c' [aw=`bwv'] if `bsamp', meanonly
					local meanxb "`meanxb' + {`event':`c'}*`r(mean)'"
				}
				local nmv : word count `meanvars'
				if `nmv' == 1 local meanrow = substr("at_mean_of_`=strtrim("`meanvars'")'", 1, 32)
				else local meanrow "at_covariate_means"
				local pcats
				if "`interaction'" == "" {
					foreach c of local catvars {
						local pcats "`pcats' `c'"
					}
				}
				if "`pcats'" != "" {
					qui egen `bpat' = group(`pcats') if `bsamp'
					qui summ `bwv' if `bsamp', meanonly
					local W = r(sum)
					qui levelsof `bpat', local(pats)
					local sumexp
					local sumlexp
					foreach q of local pats {
						qui summ `bwv' if `bpat' == `q', meanonly
						local wq = r(sum)/`W'
						local xq "`meanxb'"
						foreach c of local pcats {
							qui summ `c' if `bpat' == `q', meanonly
							local lq = r(min)
							if `lq' != `baselevel' local xq "`xq' + {`event':`lq'.`c'}"
						}
						local sumexp "`sumexp' + `wq'*`invfn'(`xq')"
						local sumlexp "`sumlexp' + `wq'*(`xq')"
					}
					local meanparmp "(`meanrow':0`sumexp')"
					local meanparmlodds "(`meanrow':logit(0`sumexp'))"
				}
				else {
					local meanparmp "(`meanrow':`invfn'(`meanxb'))"
					local meanparmlodds "(`meanrow':(`meanxb'))"
				}
			}
			
			if "`catvars'" != "" {
				foreach c of local catvars {				
					qui levelsof `c', local(codelevels)
					local nlevels : word count `r(levels)'
					foreach l of local 	codelevels {
						if "`interaction'" != "" & "`varx'" != "`c'" {								
							local xterm = " + {`event':`l'.`c'#`varxgrp2'.`varx'}"
													
							if `l' == `baselevel' {
								local parmp = "`parmp' (`c'_`l'_`varx'_1:`invfn'({`event':mu})) (`c'_`l'_`varx'_2:`invfn'({`event':mu} + {`event':`varxgrp2'.`varx'}))  "
								local parmlodds = "`parmlodds' (`c'_`l'_`varx'_1:({`event':mu})) (`c'_`l'_`varx'_2:({`event':mu} + {`event':`varxgrp2'.`varx'}))"
							} 
							else {
								local parmp = "`parmp' (`c'_`l'_`varx'_1:`invfn'({`event':`l'.`c'} + {`event':mu})) (`c'_`l'_`varx'_2:`invfn'({`event':`l'.`c'} + {`event':mu} + {`event':`varxgrp2'.`varx'} `xterm'))"
								local parmlodds = "`parmlodds' (`c'_`l'_`varx'_1:({`event':`l'.`c'} + {`event':mu})) (`c'_`l'_`varx'_2:({`event':`l'.`c'} + {`event':mu} + {`event':`varxgrp2'.`varx'} `xterm'))"
							}
						}
						else {
							if `l' == `baselevel' {
								local parmp = "`parmp' (`c'_`l':`invfn'({`event':mu}))"
								local parmlodds = "`parmlodds' (`c'_`l':({`event':mu}))"
							} 
							else {
								local parmp = "`parmp' (`c'_`l':`invfn'({`event':`l'.`c'} + {`event':mu}))"
								local parmlodds = "`parmlodds' (`c'_`l':({`event':`l'.`c'} + {`event':mu}))"
							}
						}
					}
				}
			}
			
			//at(): rows at the given values, on top (as the frequentist table); the covariate-means row only if some
			//continuous covariate is not set by at() (it stays the basis of the Overall row below)
			local atparmp
			local atparmlodds
			local meanrowp "`meanparmp'"
			local meanrowl "`meanparmlodds'"
			if "$metapreg_atn" != "" & "$metapreg_atn" != "0" & "`contreg'" != "" {
				bayes_atexpr, event(`event') catreg(`catvars') contreg(`contreg') baselevel(`baselevel') link(`link') `interaction'
				forvalues c = 1(1)$metapreg_atn {
					local atparmp "`atparmp' (${metapreg_atname`c'}:`r(p`c')')"
					local atparmlodds "`atparmlodds' (${metapreg_atname`c'}:logit(`r(p`c')'))"
				}
				local atvars
				foreach atpair of global metapreg_atcombo1 {
					gettoken atv : atpair, parse("=")
					local atvars "`atvars' `atv'"
				}
				local uncovered : list contreg - atvars
				if "`uncovered'" == "" {
					local meanrowp
					local meanrowl
				}
			}
			local parmp "`atparmp' `parmp' `meanrowp'"
			local parmlodds "`atparmlodds' `parmlodds' `meanrowl'"
			//continuous covariates only: an Overall row as well (as the frequentist table; the study summaries need it)
			if "`catvars'" == "" & "`meanparmp'" != "" {
				local parmp "`parmp' `=subinstr("`meanparmp'", "(`meanrow':", "(Overall:", 1)'"
				local parmlodds "`parmlodds' `=subinstr("`meanparmlodds'", "(`meanrow':", "(Overall:", 1)'"
			}
			
			if "`catvars'`contreg'" == ""  {
				//mu
				local parmlodds = "(Overall:{`event':mu})"
				local parmp = "(Overall:`invfn'({`event':mu}))"
			}
			
			if "`parmlodds'" != "" | (  "`parmlodds'" == "" & ("`abnetwork'`mcbnetwork'`pcbnetwork'" == "" )) {
				//eti
				if "$metapreg_bxfrom" != "" local parmlodds : subinstr local parmlodds "$metapreg_bxfrom" "$metapreg_bxto", all
				bayesstats summary `parmlodds', clevel(`level') 
				mat `etimat' = r(summary)	
				
				//hpd
				bayesstats summary `parmlodds', clevel(`level') hpd
				mat `hpdmat' = r(summary)
				mat `hpdmat' = `hpdmat'[1..., 5..6]
				
				mat `loddsout' = (`etimat' , `hpdmat') 
				local rnames :rownames `loddsout'
				local ncatreg = rowsof(`loddsout')
				
				//eti
				if "$metapreg_bxfrom" != "" local parmp : subinstr local parmp "$metapreg_bxfrom" "$metapreg_bxto", all
				bayesstats summary `parmp', clevel(`level') 
				mat `etimat'  = r(summary)
				
				//hpd
				bayesstats summary `parmp', clevel(`level') hpd
				mat `hpdmat'  = r(summary)
				mat `hpdmat' = `hpdmat'[1..., 5..6]

				mat `absout' = (`etimat' , `hpdmat')			
			}
																		
			//Nice labels
			forvalues r = 1(1)`ncatreg' {
				local rname`r':word `r' of `rnames'
				
				//the covariate-means row and the at() rows keep their names
				local isatrow 0
				if "$metapreg_atn" != "" & "$metapreg_atn" != "0" {
					forvalues c = 1(1)$metapreg_atn {
						if "`rname`r''" == "${metapreg_atname`c'}" local isatrow 1
					}
				}
				if strpos("`rname`r''", "at_mean_of_") == 1 | "`rname`r''" == "at_covariate_means" | `isatrow' {
					local rownames = "`rownames' `rname`r''"
					continue
				}
				
				tokenize `rname`r'', parse("_")	
								
				if "`mpair'" == "" {
					if "`7'" != "" {
						local leftvar = "`1'"
						local leftlab :label `1' `3' 
						local leftlab = ustrregexra("`leftlab'", " ", "_")
						local rightvar = "`5'"
						local rightlab : label `5' `7'
						local rightlab = ustrregexra("`rightlab'", " ", "_")
						
						local nlen1l:strlen local leftlab
						local nlenrl:strlen local rightlab
						local nlen1v:strlen local leftvar
						local nlenrv:strlen local rightvar
						
						local nlen = `nlen1l' + `nlenrl' + `nlen1v' + `nlenrv'
						local rownamesmaxlen = max(`rownamesmaxlen', min(`nlen', 32)) //Check if there is a longer name
						local rownames = "`rownames' `leftvar'*`rightvar':`leftlab'|`rightlab'" 
					}
					else if "`3'" != "" {
						local left = "`1'"
						local right = "`3'"
						local lab:label `left' `right'
						local lab = ustrregexra("`lab'", " ", "_")
						local nlen : strlen local lab
						local rownamesmaxlen = max(`rownamesmaxlen', min(`nlen', 32)) //Check if there is a longer name
						local rownames = "`rownames' `left':`lab'" 
					}
					else if "`3'" == "" {
						local rownames = "`rownames' `rname`r''" 
					}
				}
				else {
					local left = "`1'`2'`3'"
					local right = "`5'"
					local lab:label `left' `right'
					local lab = ustrregexra("`lab'", " ", "_")
					local nlen : strlen local lab
					local rownamesmaxlen = max(`rownamesmaxlen', min(`nlen', 32)) //Check if there is a longer name
					local rownames = "`rownames' `left':`lab'" 
				}
			}
		}

		mat rownames `loddsout' = `rownames'
		mat rownames `absout' = `rownames'
		
		mat colnames `loddsout' = Mean SD MCSE Median eti_Lower eti_Upper hpd_Lower hpd_Upper
		mat colnames `absout' = Mean SD MCSE Median eti_Lower eti_Upper hpd_Lower hpd_Upper
										
		//Get exact stats
		qui {
			gen `insample' = e(sample)
			local nrows = rowsof(`absout') //length of the vector
			local rnames :rownames `absout'
			local eqnames :roweq `absout'
			local newnrows = 0
			local mindex = 0
				
			foreach vari of local eqnames {		
				local ++mindex
				local group : word `mindex' of `rnames'
				
				//Skip if continous variable
				if (strpos("`vari'", "_") == 1) & ("`group'" != "Overall") & "`mpair'" == ""{
					continue
				}
				
				cap drop `subset' 
				
				if "`group'" != "Overall" {
					if strpos("`vari'", "*") == 0 {
					*if "`interaction'" == "" {
						cap drop `hold'
						decode `vari', gen(`hold')
						cap drop `subset'
						local latentgroup = ustrregexra("`group'", "_", " ")
						gen `subset' = 1 if `hold' == "`latentgroup'" & `insample' == 1 
					}
					else {
						tokenize `vari', parse("*")
						local leftvar = "`1'"
						local rightvar = "`3'"
						
						tokenize `group', parse("|")
						local leftgroup = "`1'"
						local rightgroup = "`3'"
						
						cap drop `holdleft' `holdright'
						decode `leftvar', gen(`holdleft')
						decode `rightvar', gen(`holdright')
						cap drop `subset'
						local latentleftgroup = ustrregexra("`leftgroup'", "_", " ")
						local latentrightgroup = ustrregexra("`rightgroup'", "_", " ")
						gen `subset' = 1 if (`holdleft' == "`latentleftgroup'") & (`holdright' == "`latentrightgroup'") & (`insample' == 1)
					}					
				}
				else {
					//All
					gen `subset' = 1 if `insample' == 1 
				}
				
				count if `subset' == 1 
				local nsubset = r(N)
				
				//Get the strata total
				sum `total' if `subset' == 1
				local stratatotal = r(sum)
				
				//Get the strata events
				sum `event' if `subset' == 1
				local strataevents = r(sum)
				
				//Get the strata size
				count if `subset' == 1
				local stratasize = r(N)
				
				tempvar ones zeros
				gen `ones' = `event'==`total' 
				sum `ones' if `subset' == 1 
				local sumones = r(sum)
				
				gen `zeros' = `event'==0 
				sum `zeros' if `subset' == 1  
				local sumzeros = r(sum)
				
				//Obtain the exact stats
				absexactci `stratatotal' `strataevents',  level(`level') //exact ci
				mat `absexact' = r(absexact)
				local modelp = `absexact'[1, 1]
				local postse = `absexact'[1, 2]
				local lowerp = `absexact'[1, 5]
				local upperp = `absexact'[1, 6]
				
				mat `exactabsouti' = (r(absexact), `stratatotal', `strataevents', `stratasize', `sumones', `sumzeros')
				mat rownames `exactabsouti' = `vari':`group'
				
				//Stack the matrices
				local ++newnrows
				if `newnrows' == 1 {
					mat `exactabsout' = `exactabsouti'	
				}
				else {
					mat `exactabsout' = `exactabsout'	\  `exactabsouti'
				}
			}
			if `newnrows' > 0 {
				mat colnames `exactabsout' = Mean SE z P>|z| Lower Upper Total Events Studies Ones Zeros
			}
		}
		if `newnrows' > 0 {
			return matrix exactabsout = `exactabsout'	
		}		
		return matrix loddsout = `loddsout'
		return matrix absout = `absout'
	end	
	
/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS:  freqsummary +++++++++++++++++++++++++
							estimate raw estimates after modelling
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/	
	cap program drop freqsummary
	program define freqsummary, rclass

		syntax, estimates(string) studyid(varname) [event(varname) total(varname) abs DP(integer 2) model(string) varx(varname) typevarx(string) regexpression(string) ///
			comparator(varname) scimethod(string) mpair mcbnetwork pcbnetwork abnetwork general comparative  stratify interaction ///
			catreg(varlist) contreg(varlist) power(integer 0) level(integer 95) by(varname) link(string) total(varname)]
		
		tempname coefmat outmatrix outmatrixp matrixout bycatregmatrixout catregmatrixout contregmatrixout row ///
		outmatrixr overall Vmatrix byVmatrix exactabsouti exactabsout absexact tstats
		tempvar subset insample hold holdleft holdright
		
		tokenize `regexpression'
		if "`mcbnetwork'`pcbnetwork'" != "" {
			if "`interaction'" != "" {
				tokenize `2', parse(".")
			}
			 else {
				tokenize `3', parse(".")
			}
			local index "`3'"
			local catreg = "`3' `catreg'"
			local varx //nullify
		}
		if "`abnetwork'" != "" {
			tokenize `2', parse(".")
			local assignment "`3'"
			local catreg = "`3' `catreg'"
		}
		
		if "`interaction'" != "" & "`typevarx'" == "i" {
			local idpairconcat "#`varx'"
		}
		
		if "`typevarx'" == "i"  {
			if "`catreg'" == "" {
				local catreg = "`varx'"
			}
			else {
				if "`idpairconcat'" == "" & "`by'" !=  "`varx'" {
					local catreg "`varx' `catreg'"
				}
			}
		}
		else {
			if "`contreg'" == "" {
				local contreg = "`varx'"
			}
		}
		
		if "`model'" == "cbbetabin" {
			local at "at(mu==1)"
			local atexp "mu==1"
			local expression "expression(xb() - _b[_cons])"
		}
		else if "`link'" == "log" {
			local expression "expression(logit(predict(ir)))"
		}
		else {
			local expression "expression(predict(xb))"
		}
		
		if "`scimethod'"== "t" {
			local statistic "t"
		}
		else {
			local statistic "z"
		}
		
		if "`idpairconcat'" != "" {
			local marginlist = `"`varx'"'
		}
		else {
			local marginlist
		}
		
		while "`catreg'" != ""  {
			tokenize `catreg'
			if ("`1'" != "`by'" & "`by'" != "") | "`by'" =="" {
				if ("`1'" != "`studyid'") {
				
					if "`idpairconcat'" != ""{
						local marginlist = `"`marginlist' `1'"'
					}
					local marginlist = `"`marginlist' `1'`idpairconcat'"'
				}
			}
			macro shift 
			local catreg `*'
		}
		
		estimates restore `estimates'
		if "`model'" == "random" {
			local df = e(N) -  e(k_f) - e(k_r)
		}
		else {
			local df = e(N) -  e(k)
		}

		mat `coefmat' = e(b)
		local predcmd = e(predict)
		
		if "`predcmd'" == "mepoisson_p" {
			local expression "expression(logit(exp(predict(xb))/`total'))"
		}
		
		//09.12.2026 margins ... noestimcheck (here and in freqestrcore/the contrasts): with a collinear term dropped from the
		//fit (o., e.g. 2.treat#c.xbetween for an arm-specific covariate split within/between) margins flagged the control-arm
		//rows "not estimable" (empty), and the RR/OR/RD were then formed against 0. The dropped term is 0 in the fit.
		local byncatreg 0
		if ("`by'" != "" & "`stratify'"  == "")  {
			margin $metapreg_mwt, `expression' `at' over(`by') level(`level') noestimcheck
	
			mat `bycatregmatrixout' = r(table)'
			mat `byVmatrix' = r(V)
			mat `bycatregmatrixout' = `bycatregmatrixout'[1..., 1..6]
			
			local byrnames :rownames `bycatregmatrixout'
			local byncatreg = rowsof(`bycatregmatrixout')
		}
		
		if "`abnetwork'`mcbnetwork'`pcbnetwork'" == ""  {
			local grand "grand"
			local Overall "Overall"			
		}
		
		//comparative: no Overall row (an average of the arms' log-odds/proportions has no clear estimand)
		if "`comparative'" != "" {
			local grand
			local Overall
		}
		local ncatreg 0
		
		//Overall
		if "`marginlist'" != "" | (  "`marginlist'" == "" & ("`mpair'`abnetwork'`mcbnetwork'`pcbnetwork'" == "" )) {
			margin `marginlist' $metapreg_mwt, `expression' `at' `grand' level(`level') noestimcheck
						
			mat `catregmatrixout' = r(table)'
			mat `Vmatrix' = r(V)
			mat `catregmatrixout' = `catregmatrixout'[1..., 1..6]
			
			local rnames :rownames `catregmatrixout'	
			local ncatreg = rowsof(`catregmatrixout')
		}
				
		local init 1
		local ncontreg 0
		local contrownames = ""
		if "`contreg'" != "" {
			//at(): rows at the given covariate values (named e.g. age_20) replace the mean rows of the covariates set
			local atcovered
			if "$metapreg_atn" != "" & "$metapreg_atn" != "0" {
				forvalues c = 1(1)$metapreg_atn {
					at_spec, c(`c')
					local atcovered "`atcovered' `r(covered)'"
					qui margin $metapreg_mwt, `expression' at(`r(spec)' `atexp') level(`level') noestimcheck
					mat `matrixout' = r(table)'
					mat `matrixout' = `matrixout'[1..., 1..6]
					if `init' {
						local init 0
						mat `contregmatrixout' = `matrixout' 
					}
					else {
						mat `contregmatrixout' =  `contregmatrixout' \ `matrixout'
					}
					local contrownames = "`contrownames' ${metapreg_atname`c'}"
					local ++ncontreg
				}
			}
			//one row: the model at the means of the continuous covariates (not set by at()), placed before Overall
			local meanspec
			local meanvars
			foreach v of local contreg {
				if `: list v in atcovered' continue
				summ `v' $metapreg_mwt, meanonly
				local meanspec "`meanspec' `v'=`r(mean)'"
				local meanvars "`meanvars' `v'"
			}
			local nmv : word count `meanvars'
			if `nmv' > 0 {
				qui margin $metapreg_mwt, `expression' at(`meanspec' `atexp') level(`level') noestimcheck
				mat `matrixout' = r(table)'
				mat `matrixout' = `matrixout'[1..., 1..6]
				if `init' {
					local init 0
					mat `contregmatrixout' = `matrixout' 
				}
				else {
					mat `contregmatrixout' =  `contregmatrixout' \ `matrixout'
				}
				if `nmv' == 1 local meanrow = substr("at_mean_of_`=strtrim("`meanvars'")'", 1, 32)
				else local meanrow "at_covariate_means"
				local contrownames = "`contrownames' `meanrow'"
				local ++ncontreg
			}
		}
						
		//Stack the matrices
		if (`ncatreg' > 0 & `byncatreg' > 0) {
			mat `matrixout' =  `bycatregmatrixout' \ `catregmatrixout'
		}
		if (`ncatreg' > 0 & `byncatreg' == 0) {
			mat `matrixout' =  `catregmatrixout' 
		}
		
		if (`ncatreg' == 0 & `byncatreg' > 0) {
			mat `matrixout' =  `bycatregmatrixout' 
		}
		
		if (`ncontreg' > 0) {
			mat `matrixout' =  `contregmatrixout' \ `matrixout'
		}
		
		mat `tstats' = J(`=`byncatreg' + `ncatreg' + `ncontreg'', 3,.)
		
		mat `matrixout' = (`matrixout', `tstats')
		
		forvalues r = 1(1)`=`byncatreg' + `ncatreg' + `ncontreg''  {
				local tstat = `matrixout'[`r', 3]
				mat `matrixout'[`r', 7] = ttail(`df', abs(`tstat'))*2
				mat `matrixout'[`r', 8] = `matrixout'[`r', 1] - invttail((`df'), 0.5-`level'/200) * `matrixout'[`r', 2]
				mat `matrixout'[`r', 9] = `matrixout'[`r', 1] + invttail((`df'), 0.5-`level'/200) * `matrixout'[`r', 2]
		}
		
		local catrownames = ""
		if "`mcbnetwork'`pcbnetwork'" != "" {
			local rownamesmaxlen : strlen local Index
			local rownamesmaxlen = max(`rownamesmaxlen', 10)
		}
		else {
			local rownamesmaxlen = 10 /*Default*/
		}
		
		//# equations
		local init 0

		local rnames = "`byrnames' `rnames'" //attach the bynames
		
		//Except the grand rows	
		forvalues r = 1(1)`=`byncatreg' + `ncatreg'  - `="`grand'"!=""'' {
			//Labels
			local rname`r':word `r' of `rnames'
			tokenize `rname`r'', parse("#")					
			local left = "`1'"
			local right = "`3'"
			
			tokenize `left', parse(.)
			local leftv = "`3'"
			local leftlabel = "`1'"
			
			//no Interaction
			if "`right'" == "" {
				if "`leftv'" != "" {
					if strpos("`leftlabel'", "o") != 0 {
						local indexo = strlen("`leftlabel'") - 1
						local leftlabel = substr("`leftlabel'", 1, `indexo')
					}
					if strpos("`rname`r''", "b") != 0 {
						local leftlabel = ustrregexra("`leftlabel'", "bn", "")	
					}
					local lab:label `leftv' `leftlabel'
					local eqlab "`leftv'"
				}
				else {
					local lab "`leftlabel'"
					local eqlab ""
				}
				local nlencovl : strlen local llab
				local nlencov = `nlencovl' + 1					
			}
			else {
				//Interaction
				tokenize `right', parse(.)
				local rightv = "`3'"
				local rightlabel = "`1'"
				
				if strpos("`leftlabel'", "c") == 0 {
					if strpos("`leftlabel'", "o") != 0 {
						local indexo = strlen("`leftlabel'") - 1
						local leftlabel = substr("`leftlabel'", 1, `indexo')
					}
					if strpos("`leftlabel'", "b") != 0 {
						local leftlabel = ustrregexra("`leftlabel'", "bn", "")
					}
					local llab:label `leftv' `leftlabel'
				} 
				else {
					local llab
				}
				
				if strpos("`rightlabel'", "c") == 0 {
					if strpos("`rightlabel'", "o") != 0 {
						local indexo = strlen("`rightlabel'") - 1
						local rightlabel = substr("`rightlabel'", 1, `indexo')
					}
					if strpos("`rightlabel'", "b") != 0 {
						local rightlabel = ustrregexra("`rightlabel'", "bn", "")
					}
					local rlab:label `rightv' `rightlabel'
				} 
				else {
					local rlab
				}
				
				if (("`rlab'" != "") + ("`llab'" != "")) ==  0 {
					local lab = "`leftv'#`rightv'"
					local eqlab = ""
				}
				if (("`rlab'" != "") + ("`llab'" != "")) ==  1 {
					local lab = "`llab'`rlab'" 
					local eqlab = "`leftv'*`rightv'"
				}
				if (("`rlab'" != "") + ("`llab'" != "")) ==  2 {
					local lab = "`llab'|`rlab'" 
					local eqlab = "`leftv'*`rightv'"
				}
				local nlencovl : strlen local leftv
				local nlencovr : strlen local rightv
				local nlencov = `nlencovl' + `nlencovr' + 1
			}
			//check no underscore in the group names, replace with -
			if strpos("`lab'", "_") != 0 {
				local lab = ustrregexra("`lab'", "_", "-")
			}
			local lab = ustrregexra("`lab'", " ", "_")
			
			local nlenlab : strlen local lab
			if "`eqlab'" != "" {
				local nlencov = `nlencov'
			}
			else {
				local nlencov = 0
			}
			local rownamesmaxlen = max(`rownamesmaxlen', min(`=`nlenlab' + `nlencov' + 1', 32)) /*Check if there is a longer name*/
			local catrownames = "`catrownames' `eqlab':`lab'"
		}
		
		local rownames = "`contrownames' `catrownames' `Overall'"
		mat rownames `matrixout' = `rownames'
		mat colnames `matrixout' = Mean SE `statistic' P>|z| z_Lower z_Upper P>|t| t_Lower t_Upper
		//the row at the covariate means goes just before Overall (at() rows stay on top)
		if "`meanrow'" != "" {
			local nr = rowsof(`matrixout')
			local mi : list posof "`meanrow'" in rownames
			if `mi' > 0 & `nr' > 1 {
				tempname mrow mrest
				mat `mrow' = `matrixout'[`mi', 1...]
				forvalues r = 1(1)`nr' {
					if `r' != `mi' mat `mrest' = nullmat(`mrest') \ `matrixout'[`r', 1...]
				}
				local lastn : word `nr' of `rownames'
				local nrr = rowsof(`mrest')
				//identical to the Overall row (same expression, averaged over the same individuals/patterns): not shown twice
				local mdup 0
				if "`lastn'" == "Overall" {
					tempname mr1 mr2
					mat `mr1' = `mrow'[1, 1..2]
					mat `mr2' = `mrest'[`nrr', 1..2]
					if mreldif(`mr1', `mr2') < 1e-6 local mdup 1
				}
				if `mdup' mat `matrixout' = `mrest'
				else if "`lastn'" == "Overall" & `nrr' > 1 mat `matrixout' = `mrest'[1..`=`nrr'-1', 1...] \ `mrow' \ `mrest'[`nrr', 1...]
				else if "`lastn'" == "Overall" mat `matrixout' = `mrow' \ `mrest'
				else mat `matrixout' = `mrest' \ `mrow'
			}
		}

		//Get exact stats
		qui {
			gen `insample' = e(sample)
			local nrows = rowsof(`matrixout') //length of the vector
			local rnames :rownames `matrixout'
			local eqnames :roweq `matrixout'
			local newnrows = 0
			local mindex = 0
				
			foreach vari of local eqnames {		
				local ++mindex
				local group : word `mindex' of `rnames'
				
				//Skip if continous variable
				if (strpos("`vari'", "_") == 1) & ("`group'" != "Overall"){
					continue
				}
				
				cap drop `subset' 
				
				if "`group'" != "Overall" {
					if strpos("`vari'", "*") == 0 {
						cap drop `hold'
						noi decode `vari', gen(`hold')
						cap drop `subset'
						local latentgroup = ustrregexra("`group'", "_", " ")
						gen `subset' = 1 if `hold' == "`latentgroup'" & `insample' == 1 
					}
					else {
						tokenize `vari', parse("*")
						local leftvar = "`1'"
						local rightvar = "`3'"
						
						tokenize `group', parse("|")
						local leftgroup = "`1'"
						local rightgroup = "`3'"
						
						cap drop `holdleft' `holdright'
						decode `leftvar', gen(`holdleft')
						decode `rightvar', gen(`holdright')
						cap drop `subset'
						local latentleftgroup = ustrregexra("`leftgroup'", "_", " ")
						local latentrightgroup = ustrregexra("`rightgroup'", "_", " ")
						gen `subset' = 1 if (`holdleft' == "`latentleftgroup'") & (`holdright' == "`latentrightgroup'") & (`insample' == 1)
					}					
				}
				else {
					//All
					gen `subset' = 1 if `insample' == 1 
				}
				
				count if `subset' == 1 
				local nsubset = r(N)
				
				//Get the strata total
				sum `total' if `subset' == 1
				local stratatotal = r(sum)
				
				//Get the strata events
				sum `event' if `subset' == 1
				local strataevents = r(sum)
				
				//Get the strata size
				count if `subset' == 1
				local stratasize = r(N)
				
				tempvar ones zeros
				gen `ones' = `event'==`total' 
				sum `ones' if `subset' == 1 
				local sumones = r(sum)
				
				gen `zeros' = `event'==0 
				sum `zeros' if `subset' == 1  
				local sumzeros = r(sum)
				
				//Obtain the exact stats
				absexactci `stratatotal' `strataevents',  level(`level') //exact ci
				mat `absexact' = r(absexact)
				local modelp = `absexact'[1, 1]
				local postse = `absexact'[1, 2]
				local lowerp = `absexact'[1, 5]
				local upperp = `absexact'[1, 6]
				
				mat `exactabsouti' = (r(absexact), `stratatotal', `strataevents', `stratasize', `sumones', `sumzeros')
				mat rownames `exactabsouti' = `vari':`group'
				
				//Stack the matrices
				local ++newnrows
				if `newnrows' == 1 {
					mat `exactabsout' = `exactabsouti'	
				}
				else {
					mat `exactabsout' = `exactabsout'	\  `exactabsouti'
				}
			}
			mat colnames `exactabsout' = Mean SE z P>|z| Lower Upper Total Events Studies Ones Zeros
		}
		
		return matrix exactabsout = `exactabsout'			
		return matrix outmatrix = `matrixout'
	end	
**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: Bayesian posterior distribution
	
cap program drop postsim_bayesian
program define postsim_bayesian, rclass
	#delimit ;
	syntax  [if] [in], todo(string) orderid(varname) studyid(varname) estimates(name) 
	[bayesreps(string asis) event(varname) total(varname) rawest(name) rrout(name) orout(name) link(string) 
	modeles(varlist) modellci(varlist) modeluci(varlist) outplot(string asis) baselevel(integer 1) cov(string)
	model(string) comparative aliasdesign(string) by(varname) level(real 95) interaction abnetwork mcbnetwork mpair varx(varname) 
	stat(string) nsims(string) p(integer 0) catreg(varlist) stratify]
	;
	#delimit cr 
	
	marksample touse, strok
		
	tempname popabsout popabsouti poprrout poprdout poplrrout ///
			 poporout poplorout  
			 
	tempvar insample rid 
	
	if "`comparative'`mcbnetwork'`abnetwork'`mpair'" != ""  {
		tempvar idpair gid
	}
			
	tokenize `modeles'
	local modelp "`1'"
	local modelrr "`2'"
	local  modelrd "`3'"
	local  modellrr  "`4'"
	local  modelor "`5'"
	local  modellor	"`6'"
	
	tokenize `modellci'
	local modelplci "`1'"
	local modelrrlci "`2'"
	local  modelrdlci "`3'"
	local  modellrrlci  "`4'"
	local  modelorlci "`5'"
	local  modellorlci	"`6'"
	
	tokenize `modeluci'
	local modelpuci "`1'"
	local modelrruci "`2'"
	local  modelrduci "`3'"
	local  modellrruci  "`4'"
	local  modeloruci "`5'"
	local  modelloruci	"`6'"
		
	local invfn "invlogit"
	
	
	qui {
		//Restore 
		estimates restore `estimates'
		gen `insample' = e(sample) 
		
		//identifiers
		gsort -`insample' `orderid' `varx'
		egen `rid' = seq() if `insample'==1  //rowid
		
		if "`comparative'`mcbnetwork'`abnetwork'`mpair'" != ""  {
			egen `gid' = group(`studyid' `by') if `insample'==1  
			sort `gid' `orderid' `varx'
			by `gid': egen `idpair' = seq()
		}
		
		//Mark the data
		tempvar present
		gen `present' = 1
		
		//merge data with posterior simulations
		sort `rid'
		merge 1:1 _n  using `bayesreps',  nogenerate 
					
		//# of obs
		count if `insample' == 1
		local nobs = r(N)
		
		//Generate the p's and r's (Mata): postsim__phat_<rid> = _mu1_<rid>/total; r's per study pair
		tempvar bsel
		gen byte `bsel' = (`insample' == 1)
		mata: metapreg_bayesphat("`rid'", "`total'", "`bsel'")
		if "`comparative'`mcbnetwork'`aliasdesign'`mpair'" != ""  {
			mata: metapreg_pairvars("`rid'", "`gid'", "`idpair'", "`bsel'")
			cap ds postsim__pnew_*
			if _rc == 0 mata: metapreg_pairvars("`rid'", "`gid'", "`idpair'", "`bsel'", "new")
		}
			
		//Summarize	
		if "`todo'" == "p" {
			cap noi qui postsim_summary_p , studyid(`studyid') modeles(`modeles') modellci(`modellci') modeluci(`modeluci') ///
					rawest(`rawest') model(`model') `interaction' catreg(`catreg') ///
					varx(`varx') by(`by') `stratify' rid(`rid') insample(`insample') ///
					event(`event') total(`total') p(`p') level(`level')  
				
			mat `popabsout' = r(popabsout)
		}
		
		if "`todo'" == "r" {
			cap noi qui postsim_summary_r, studyid(`studyid') modeles(`modeles') modellci(`modellci') modeluci(`modeluci') ///
				rid(`rid') idpair(`idpair') gid(`gid') insample(`insample') event(`event') total(`total') ///
				p(`p') level(`level') model(`model') ///
				aliasdesign(`aliasdesign') `comparative' `mcbnetwork' `mpair' ///
				varx(`varx') catreg(`catreg') by(`by') rrout(`rrout')
			
			mat `poprdout' = r(poprdout)
			mat `poprrout' = r(poprrout)
			mat `poplrrout' = r(poplrrout)
			mat `poporout' = r(poporout)
			mat `poplorout' = r(poplorout)
		}
		
		if "`todo'" == "smooth" {			
			postsim_smooth , modeles(`modeles') modellci(`modellci') modeluci(`modeluci') ///
				rid(`rid') insample(`insample') model(`model') stat(`stat') ///
				level(`level') outplot(`outplot') idpair(`idpair') gid(`gid') eta(`eta') modelse(`modelse') 

		}
		
		drop if `present' != 1
		
		//drop the extra variables
		drop _ysim1_* _mu* _frequency _chain _index	
		drop postsim__phat_* 
		cap drop postsim__rrhat_* postsim__rdhat_* postsim__lrrhat_* postsim__orhat_* postsim__lorhat_*
		cap drop postsim__pnew_* postsim__rrnew_* postsim__rdnew_* postsim__lrrnew_* postsim__ornew_* postsim__lornew_*
	}
		
	//Return matrices
	if "`todo'" =="p" {
		return matrix outmatrix = `popabsout'
	}
	if "`todo'" == "r" {	
		return matrix rdoutmatrix = `poprdout'
		return matrix rroutmatrix = `poprrout'
		return matrix lrroutmatrix = `poplrrout'
		return matrix oroutmatrix = `poporout'
		return matrix loroutmatrix = `poplorout'
	}
end	
**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: Frequentist posterior estimation

cap program drop postsim_frequentist
program define postsim_frequentist, rclass
	#delimit ;
	syntax  [if] [in], todo(string) orderid(varname) studyid(varname) estimates(name) 
	[event(varname) total(varname) rawest(name) rrout(name) link(string) 
	modeles(varlist) modellci(varlist) modeluci(varlist) outplot(string) baselevel(integer 1) cov(string)
	model(string) comparative aliasdesign(string) by(varname) level(real 95) interaction abnetwork mcbnetwork mpair varx(varname) 
	stat(string) nsims(string) p(integer 0) catreg(varlist)  stratify at(string)]
	;
	#delimit cr 
	
	marksample touse, strok
	
	//Number of simulations requested (nsims may be raised to the number of rows below)
	local nsimsreq "`nsims'"
	if "`nsimsreq'" == "" local nsimsreq 800
		
	tempname betacoef rawcoef varrawcoef ///
				fullrawcoef fullvarrawcoef X beta sims ///
				popabsout popabsouti poprrout poprdout poprrouti poprdouti  poplrrout poplrrouti ///
				poporout poporouti poplorout poplorouti simvar absexact
	
	tempvar feff sfeff reff sreff reff1 sreff1 reff2 sreff2 eta insample ///
			newobs  rid hold holdleft holdright ///
			simmu sumphat meanphat subset subsetid subsetid1 sumphat1 ///
			meanphat1 gid1 modelse sumrrhat ///
			meanrrhat meanrdhat meanlrrhat sumorhat meanorhat meanlorhat sumlorhat varint varslope fisherrho ///
			simvarint simvarslope simfisherrho simrho covar simcovar lnsigma simlnsigma
			
	if "`comparative'`mcbnetwork'`abnetwork'`mpair'" != ""  {
		tempvar idpair gid
	}		
	
	tokenize `modeles'
	local modelp "`1'"
	local modelrr "`2'"
	local  modelrd "`3'"
	local  modellrr  "`4'"
	local  modelor "`5'"
	local  modellor	"`6'"
	
	tokenize `modellci'
	local modelplci "`1'"
	local modelrrlci "`2'"
	local  modelrdlci "`3'"
	local  modellrrlci  "`4'"
	local  modelorlci "`5'"
	local  modellorlci	"`6'"
	
	tokenize `modeluci'
	local modelpuci "`1'"
	local modelrruci "`2'"
	local  modelrduci "`3'"
	local  modellrruci  "`4'"
	local  modeloruci "`5'"
	local  modelloruci	"`6'"
	
	//Transforming function to p
	if "`link'" == "cloglog" {
		local invfn "invcloglog"
	}
	else if "`link'" == "loglog" {
		if "`model'" == "crbetabin" {
			local invfn "exp(-exp(-"
			local closebracket "))"
		}
		else {
			local invfn "1-invcloglog"
		}
		local sign -
	}
	else if "`link'" == "log" {
		local invfn "exp"
	}
	else {
		local invfn "invlogit"
	}
	
	//if fixed, nullify covariances
	if "`model'" != "random" & "`cov'" != "" {
		local cov
	}
	
	//Restore 
	qui {
		estimates restore `estimates'
		gen `insample' = e(sample) /** mu*/
		
		local predcmd = e(predict)
		
		//Coefficients estimates and varcov
		mat `fullrawcoef' = e(b)
		mat `fullvarrawcoef' = e(V)		
		
		local ncoef = colsof(`fullrawcoef')
		local rho = 0
		if "`model'" == "random" {
			if "`abnetwork'`cov'" == "" | "`cov'" =="commonslope"  {
				local nfeff = `=`ncoef' - 1'
				local varnames "`varint'"
				local simvarnames "`simvarint'"
			}
			if "`cov'" =="commonint" | "`cov'" =="freeint"  {
				local nfeff = `=`ncoef' - 1'
				local varnames "`varslope'"
				local simvarnames "`simvarslope'"
			}
			else if ("`abnetwork'" != "") | ("`cov'" =="independent") {
				local nfeff = `=`ncoef' - 2'
				local varnames "`varslope' `varint'"
				local simvarnames "`simvarslope' `simvarint'"
			}
			else if "`cov'" =="unstructured" {
				local nfeff = `=`ncoef' - 3'
				
				if "`predcmd'" == "meqrlogit_p" {
					local rho = tanh(`fullrawcoef'[1, `ncoef'])
					local varnames "`varslope' `varint' `fisherrho'"
					local simvarnames "`simvarslope'  `simvarint' `simfisherrho'"
				}
				else {
					local rho = `fullrawcoef'[1, `ncoef']/(sqrt(`fullrawcoef'[1, `=`ncoef'-1']*`fullrawcoef'[1, `=`ncoef'-2']))
					local varnames "`varslope' `varint' `covar'"
					local simvarnames "`simvarslope'  `simvarint' `simcovar'"
				}
			}
		}
		else if strpos("`model'", "betabin") == 1 {
			local nfeff = `=`ncoef' - 1'
			local varnames "`lnsigma'"
			local simvarnames "`simlnsigma'"
		}
		else {
			local nfeff = `ncoef'
		}
		//Get the FE parameters and their covariances
		mat `betacoef' = `fullrawcoef'[1, 1..`nfeff']
		//Predict		
		//Fill data if less than 7
		count
		local nobs = r(N)
		if ((`nobs' < 7) & ("`model'" == "random")) {
			local multipler = int(ceil(7/`nobs'))
			qui expand `multipler', gen(`newobs')
		}
		if "`model'" == "cbbetabin" {
			predictnl `feff' = xb() - _b[_cons], se(`sfeff')
		}
		else {
			if "`link'" == "log" {
				local offset "nooffset"
			}
			if "`predcmd'" == "mepoisson_p" {
				predictnl `feff' = log(exp(predict(xb))/`total'), se(`sfeff')  //logscale
			}
			else {
				//depends on the link used
				predict `feff' if `insample'==1, xb `offset' //FE
				predict `sfeff' if `insample'==1, stdp `offset' //se of FE	
			}
		}
		
		if "`model'" == "random" {
			if "`abnetwork'`cov'" == "" {
				predict `reff' if `insample'==1, reffects reses(`sreff')
				gen `modelse' = sqrt(`sreff'^2 + `sfeff'^2) if `insample'==1
			}
			else if ("`cov'" == "commonslope") {
				predict `reff2' if `insample'==1, reffects reses(`sreff2')
				gen `reff' = `reff2'
				gen `sreff' = `sreff2'	
				gen `modelse' = sqrt(`sreff'^2 + `sfeff'^2) if `insample'==1
			}
			else if ("`cov'" == "commonint") | ("`cov'" == "freeint") {
				predict `reff1' if `insample'==1, reffects reses(`sreff1')
				//slope covariate: 0/1, or -0.5/+0.5 if centred (global metapreg_zshift = 0.5)
				gen `reff' = `reff1'*(2.`varx' - $metapreg_zshift)
				gen `sreff' = abs(2.`varx' - $metapreg_zshift)*`sreff1'	
				gen `modelse' = sqrt(`sreff'^2 + `sfeff'^2) if `insample'==1
			}
			else if "`abnetwork'" !="" | ("`cov'" == "unstructured") | ("`cov'" == "independent") {
				predict `reff1' `reff2' if `insample'==1, reffects reses(`sreff1' `sreff2')  //slope=1  int=2 
				
				if "`abnetwork'"  == "" {
					
					gen `reff' = `reff1'*(2.`varx' - $metapreg_zshift) + `reff2' 
					gen `sreff' = sqrt(`sreff1'^2 + `sreff2'^2)	
				}
				else {
					gen `reff' = `reff1' + `reff2' 
					gen `sreff' = sqrt(`sreff1'^2 + `sreff2'^2)	
				}
														
				gen `modelse' = sqrt(`sreff1'^2 + `sreff2'^2 + `sfeff'^2) if `insample'==1
			}
			
			gen `eta' = `feff' + `reff' //linear predictor
		}
		else {
			gen `eta' = `feff' if `insample'==1
			gen `modelse' = `sfeff' if `insample'==1
		}
				
		//Revert to original data if filler data was generated
		if (("`model'" == "random") & (`nobs' < 7))  {
			keep if !`newobs'
		}
		
		//Smooth p estimates
		replace `modelp' = `invfn'(`eta')`closebracket' if `insample'==1
		
		//identifiers
		sort `insample' `orderid'

		if "`comparative'`mcbnetwork'`abnetwork'`mpair'" != ""  {
			egen `gid' = group(`studyid' `by') if `insample'==1  
			sort `gid' `orderid' `varx'
			by `gid': egen `idpair' = seq()
			egen `rid' = seq() if `insample'==1  //rowid
			
			if "`comparative'`mcbnetwork'`aliasdesign'`mpair'" != ""  {
				replace `modelrr' = `modelp'[_n] / `modelp'[_n-1] if (`gid'[_n]==`gid'[_n-1]) & (`idpair' == 2)
				replace `modelrd' = `modelp'[_n] - `modelp'[_n-1] if (`gid'[_n]==`gid'[_n-1]) & (`idpair' == 2)
				replace `modellrr' = ln(`modelrr')
				replace `modelor' = (`modelp'[_n]/(1 - `modelp'[_n])) / (`modelp'[_n-1]/(1 - `modelp'[_n-1])) if (`gid'[_n]==`gid'[_n-1]) & (`idpair' == 2)
				replace `modellor' = ln(`modelor')
			}
		}
		else {
			egen `rid' = seq() if `insample'==1  //rowid
		}
				
		//Generate designmatrix (pass 2 with at(): the same design with the covariates set to the at() values;
		//used for the prediction only - the study effects are drawn given the observed data)
		//Comparative with several rows per study arm: passes t0/t1 = the design with the first covariate set to
		//each arm for all rows (and the at() values if any) -> standardized margins per study (margins treat, over(study))
		local vnamelistat
		local vnamelist_t0
		local vnamelist_t1
		local stdpass = ("$metapreg_ipdrows" != "") & ("`comparative'" != "") & inlist("`model'", "random", "fixed")
		//General design, IPD: standardized population-averaged rows for the categorical covariates - passes s<k> =
		//the design with covariate stdvar<k> set to level stdlev<k> for every row (all other covariates as observed)
		local stdgen = ("$metapreg_ipdrows" != "") & ("`comparative'`mcbnetwork'`abnetwork'`mpair'" == "") & ///
			inlist("`model'", "random", "fixed") & ("`catreg'" != "") & ("`interaction'" == "") & ("`at'" == "") & ///
			("`by'" == "") & ("$metapreg_standardize" != "") & inlist("`todo'", "p", "r")
		local passlist "obs"
		local nstd 0
		if `stdpass' {
			local passlist "obs t0 t1"
			qui levelsof `varx' if `insample' == 1, local(armlevs)
			local armlev0 : word 1 of `armlevs'
			local armlev1 : word 2 of `armlevs'
		}
		else if "`at'" != "" local passlist "obs at"
		else if `stdgen' {
			foreach c of local catreg {
				qui levelsof `c' if `insample' == 1, local(clevs)
				foreach l of local clevs {
					local ++nstd
					local stdvar`nstd' "`c'"
					local stdlev`nstd' "`l'"
					local passlist "`passlist' s`nstd'"
				}
			}
		}
		local npass : word count `passlist'
		forvalues atpass = 1(1)`npass' {
		local ptype : word `atpass' of `passlist'
		if "`ptype'" != "obs" {
			local vnamelist1 "`vnamelist'"
			local bnamelist1 "`bnamelist'"
			local vnamelist
			local bnamelist
			local natkeep 0
			if inlist("`ptype'", "t0", "t1") {
				local ++natkeep
				tempvar atkeep`natkeep'
				local atvar`natkeep' "`varx'"
				clonevar `atkeep`natkeep'' = `varx'
				replace `varx' = `armlev`=substr("`ptype'", 2, 1)''
			}
			if substr("`ptype'", 1, 1) == "s" {
				local k = substr("`ptype'", 2, .)
				local ++natkeep
				tempvar atkeep`natkeep'
				local atvar`natkeep' "`stdvar`k''"
				clonevar `atkeep`natkeep'' = `stdvar`k''
				replace `stdvar`k'' = `stdlev`k'' if `insample' == 1
			}
			foreach atpair of local at {
				gettoken atv atval : atpair, parse("=")
				local atval = subinstr("`atval'", "=", "", 1)
				local wv = substr("`atv'", 1, 26) + "within"
				local bv = substr("`atv'", 1, 25) + "between"
				local ++natkeep
				tempvar atkeep`natkeep'
				cap confirm variable `wv' `bv'
				local ipdl "$metapreg_ipdsplit"
				local ix : list posof "`atv'" in ipdl
				if _rc == 0 & "${metapreg_ipdg`ix'}" != "" & `ix' > 0 {
					//IPD, within/between split: a patient of this age in each study
					local atvar`natkeep' "`wv'"
					clonevar `atkeep`natkeep'' = `wv'
					replace `wv' = `atval' - `bv' - ${metapreg_ipdg`ix'}
				}
				else {
					confirm variable `atv'
					local atvar`natkeep' "`atv'"
					clonevar `atkeep`natkeep'' = `atv'
					replace `atv' = `atval'
				}
			}
		}
		local colnames :colnames `betacoef'
		local nvars: word count `colnames'
		forvalues i=1(1)`nvars' {
			tempvar v`i' beta`i'
			
			local var`i' : word `i' of `colnames'

			local left
			local right
			local outcome
			local rightleft
			local rightright
			local leftleft
			local leftright
			
			if "`model'" == "cbbetabin" {
				//Split the term
				if strpos("`var`i''", "#") != 0 {
					tokenize `var`i'', parse("#")
					if "`5'" != "" {
						local left = "`1'"
						local right = "`3'"
						local outcome = "`5'"
					}
					else {
						local right = "`1'"
						local outcome = "`3'"
					}
					
					tokenize `outcome', parse(.)
					local outcome  = "`3'"
					
					tokenize `right', parse(.)
					local rightleft = "`1'"
					local rightright = "`3'"
					
					if "`left'" != "" {
						tokenize `left', parse(.)
						local leftleft = "`1'"
						local leftright = "`3'"
					}
				}
				else {
					local outcome "`var`i''"
				}
				
				//Constants
				if "`right'" == "" {
					cap confirm var `outcome'
					if _rc!=0  {	
						gen `v`i'' = 0
					}
					else {				
						gen `v`i'' = `outcome'
					}
				}
				
				//Main effects
				if "`right'" != "" & "`left'" == ""  {
					//Continous  
					if strpos("`rightleft'", "c") != 0 {
						gen `v`i'' = `outcome'*`rightright'
					}
					else {
						//Categorical
						if strpos("`rightleft'", "bn") != 0 {
							local rightleft = ustrregexra("`rightleft'", "bn", "")
						}
						if strpos("`rightleft'", "b") != 0 {
							local rightleft = ustrregexra("`rightleft'", "b", "")
						}		
						gen `v`i'' = 0 +  1*`outcome'*(`rightright' == `rightleft')
					}
				}
				
				//Interactions
				if "`left'" != "" {	
					//continous left
					if strpos("`leftleft'", "c") == 1 {
						local factorleft 0
					}
					else {
						local factorleft 1
					}
					
					//continous right
					if strpos("`rightleft'", "c") == 1 {
						local factorright 0
					}
					else {
						local factorright 1
					}
							
					local part 1
					local prefices "`leftleft' `rightleft'"
					foreach prefix of local prefices {
						//Continous  
						if strpos("`prefix'", "c") != 0 {
							local level`part' = `part'
						}
						else {
							//Categorical
							if strpos("`prefix'", "bn") != 0 {
								local level`part' = ustrregexra("`prefix'", "bn", "")
							}
							else if strpos("`prefix'", "b") != 0 {
								local level`part' = ustrregexra("`prefix'", "b", "")
							}
							else if strpos("`prefix'", "o") != 0 {
								local level`part' = ustrregexra("`prefix'", "o", "")
							}
							else {
								local level`part' = `prefix'
							}
						}
						local ++part
						
					}
					gen `v`i'' = ((`factorleft'*(`leftright'==`level1') + !`factorleft'*`leftright') * (`factorright'*(`rightright'==`level2') + !`factorright'*`rightright'))*`outcome'
				}
			}
**# Bookmark #1
			else {
				//Interaction
				tokenize `var`i'', parse("#")
				local left = "`1'"
				local right = "`3'"
				
				tokenize `left', parse(.)
				local leftleft = "`1'"
				local leftright = "`3'"
				
				//Constant or continous
				if "`right'" == ""  & "`leftright'" == "" {
					cap confirm var `leftleft'
					if _rc!=0  {	
						gen `v`i'' = 0
					}
					else {				
						gen `v`i'' = `leftleft'
					}
				}
				
				//Main categorical effects
				if "`right'" == "" & "`leftright'" != "" {
					if strpos("`leftleft'", "bn") != 0 {
						local leftleft = ustrregexra("`leftleft'", "bn", "")
					}
					if strpos("`leftleft'", "b") != 0 {
						local leftleft = ustrregexra("`leftleft'", "b", "")
					}		
					
					gen `v`i'' = 0 
					replace `v`i'' = 1 if `leftright' == `leftleft'
				}
				
				//Interactions
				if "`right'" != "" {
					tokenize `right', parse(.)
					local rightleft = "`1'"
					local rightright = "`3'"
				
					//continous left
					if strpos("`leftleft'", "c") == 1 {
						local factorleft 0
					}
					else {
						local factorleft 1
					}
					
					//continous right
					if strpos("`rightleft'", "c") == 1 {
						local factorright 0
					}
					else {
						local factorright 1
					}
					
					if `factorleft' == 1  {		
						//Categorical
						if strpos("`leftleft'", "bn") != 0 {
							local leftleft = ustrregexra("`leftleft'", "bn", "")
						}
						if strpos("`leftleft'", "b") != 0 {
							local leftleft = ustrregexra("`leftleft'", "b", "")
						}
						if strpos("`leftleft'", "o") != 0 {
							local leftleft = ustrregexra("`leftleft'", "o", "")
						}
						
						if `factorright' == 1 {
							if strpos("`rightleft'", "bn") != 0 {
								local rightleft = ustrregexra("`rightleft'", "bn", "")
							}
							if strpos("`rightleft'", "b") != 0 {
								local rightleft = ustrregexra("`rightleft'", "b", "")
							}
							if strpos("`rightleft'", "o") != 0 {
								local rightleft = ustrregexra("`rightleft'", "o", "")
							}
							
							gen `v`i'' = 0
							replace `v`i'' = 1 if (`leftright' == `leftleft') & (`rightright' == `rightleft')
					
						}
						else {
							gen `v`i'' = 0
							replace `v`i'' = 1*`rightright' if (`leftright' == `leftleft') 
						}
					}
					else {
						//Continous
						if `factorright' == 1 {
							if strpos("`rightleft'", "bn") != 0 {
								local rightleft = ustrregexra("`rightleft'", "bn", "")
							}
							if strpos("`rightleft'", "b") != 0 {
								local rightleft = ustrregexra("`rightleft'", "b", "")
							}
							gen `v`i'' = 0
							replace `v`i'' = 1*`leftright' if (`rightright' == `rightleft')
							
						}
						else {
							gen `v`i'' = .
							replace `v`i'' = `leftright'*`rightright'
						}
					}	
				}
			}
			local vnamelist "`vnamelist' `v`i''"
			local bnamelist "`bnamelist' `beta`i''"
		}
		if "`ptype'" != "obs" {
			if "`ptype'" == "at" local vnamelistat "`vnamelist'"
			else local vnamelist_`ptype' "`vnamelist'"
			if substr("`ptype'", 1, 1) == "s" local stdspec "`stdspec' `stdvar`=substr("`ptype'", 2, .)''=`stdlev`=substr("`ptype'", 2, .)''"
			local vnamelist "`vnamelist1'"
			local bnamelist "`bnamelist1'"
			forvalues i = 1(1)`nvars' {
				local beta`i' : word `i' of `bnamelist1'
			}
			forvalues k = 1(1)`natkeep' {
				replace `atvar`k'' = `atkeep`k''
			}
		}
		}
		
		if "`model'" == "random" | strpos("`model'", "betabin") == 1 {
			//Add varnames
			local bnamelist "`bnamelist' `varnames'"
		}
		
		//Simulate the parameters
		if `nobs' < `nsims' {
			set obs `nsims'
		}
		
		if `nobs' > `nsims' {
			local nsims `nobs'
		}
		
		cap set matsize `nsims'

		//General design: simulate in Mata and average over cells (study x categorical covariates);
		//no variable per data row, so it scales to individual patient data (one row per patient)
		local cellpath = ("`comparative'`mcbnetwork'`abnetwork'`mpair'" == "") & (strpos("`model'", "betabin") == 0)
		//IPD, comparative (one row per patient): simulate on the patient rows in Mata, report per study arm
		local paircellpath = ("$metapreg_ipdrows" != "") & ("`comparative'" != "") & inlist("`model'", "random", "fixed")
		if `cellpath' {
			tempname P
			tempvar cell stid wp sel
			
			//melogit stores the between-study variance: draw it on the ln(sd) scale (as meqrlogit), delta method,
			//so the draws stay positive and keep the right skew; boundary fits (variance ~ 0) stay on the variance scale
			tempname drawmean drawcov
			mat `drawmean' = `fullrawcoef'
			mat `drawcov' = `fullvarrawcoef'
			local cellscale "var"
			if "`model'" == "random" & "`predcmd'" != "meqrlogit_p" {
				local kv = `nfeff' + 1
				local v0 = `drawmean'[1, `kv']
				if `v0' > 1e-8 & `v0' < . {
					tempname J
					mat `J' = I(colsof(`drawmean'))
					mat `J'[`kv', `kv'] = 1/(2*`v0')
					mat `drawmean'[1, `kv'] = 0.5*ln(`v0')
					mat `drawcov' = `J'*`drawcov'*`J''
					local cellscale "lnsd"
				}
			}
			drawnorm `bnamelist', n(`nsims') cov(`drawcov') means(`drawmean') seed(1)
			local fevars
			forvalues i = 1(1)`nfeff' {
				local fevars "`fevars' `beta`i''"
			}
			egen `stid' = group(`studyid') if `insample' == 1
			local reffvar
			local tauvar
			local tauscale "var"
			if "`model'" == "random" {
				local reffvar "`reff'"
				//simulated between-study variance (drawn with the fixed effects); meqrlogit stores ln(sd)
				local tauvar "`varint'"
				if "`predcmd'" == "meqrlogit_p" | "`cellscale'" == "lnsd" local tauscale "lnsd"
			}
			//selector for the data rows (insample is missing on the rows added for the simulations)
			gen byte `sel' = (`insample' == 1)
			
			if "`todo'" == "smooth" {
				//Point estimate: median of each row's simulated proportions (stat(median)); else invlogit(eta)
				if "`stat'" == "Median" {
					mata: metapreg_rowmedian("`vnamelist'", "`fevars'", `nsimsreq', "`reffvar'", "`tauvar'", "`tauscale'", ///
						"`event'", "`stid'", "`total'", "`sel'", "`link'", "`modelp'")
				}
				//CI: the quick way, as in postsim_smooth
				local critvalue -invnorm((100-`level')/200)
				replace `modelplci' = `invfn'(`eta' - `sign' `critvalue'*`modelse')`closebracket' if  `insample' == 1
				replace `modelpuci' = `invfn'(`eta' +  `sign' `critvalue'*`modelse')`closebracket' if  `insample' == 1
			}
			else {
				local cellvars "`studyid' `catreg' `varx' `by'"
				local cellvars : list uniq cellvars
				egen `cell' = group(`cellvars') if `insample' == 1, missing
				
				tempname Pnew
				cap mat drop `Pnew'
				mata: metapreg_cellsim("`vnamelist'", "`fevars'", `nsimsreq', "`reffvar'", "`tauvar'", "`tauscale'", ///
					"`event'", "`stid'", "`cell'", "`total'", "`sel'", "`link'", "`P'", "`Pnew'", "`vnamelistat'")
				
				//One row per cell; modelled estimates as patient-weighted means
				preserve
				keep if `insample' == 1
				gen double `wp' = `modelp'*`total'
				collapse (sum) `event' `total' `wp', by(`cell' `cellvars')
				sort `cell'
				foreach v in `modeles' `modellci' `modeluci' {
					cap gen double `v' = .
				}
				replace `modelp' = `wp'/`total'
				local ncells = _N
				gen `rid' = _n
				gen byte `insample' = 1
				if `nsimsreq' > _N {
					set obs `nsimsreq'
				}
				local cnames
				forvalues c = 1(1)`ncells' {
					local cnames "`cnames' postsim__phat_`c'"
				}
				matname `P' `cnames', col(.) explicit
				svmat double `P', names(col)
				//new-study draws (prediction), random-effects models
				cap confirm matrix `Pnew'
				if _rc == 0 {
					local cnames
					forvalues c = 1(1)`ncells' {
						local cnames "`cnames' postsim__pnew_`c'"
					}
					matname `Pnew' `cnames', col(.) explicit
					svmat double `Pnew', names(col)
				}
				
				if "`todo'" == "p" {
					cap noi qui postsim_summary_p, studyid(`studyid') modeles(`modeles') modellci(`modellci') modeluci(`modeluci') ///
						rawest(`rawest') model(`model') `interaction' catreg(`catreg') ///
						varx(`varx') by(`by') `stratify' rid(`rid') insample(`insample') ///
						event(`event') total(`total') p(`p') level(`level')  
					mat `popabsout' = r(popabsout)
				}
				if "`todo'" == "r" {
					cap noi qui postsim_summary_r, studyid(`studyid') modeles(`modeles') modellci(`modellci') modeluci(`modeluci') ///
						rid(`rid') insample(`insample') event(`event') total(`total') ///
						p(`p') level(`level') model(`model') ///
						varx(`varx') catreg(`catreg') by(`by') rrout(`rrout')
					mat `poprdout' = r(poprdout)
					mat `poprrout' = r(poprrout)
					mat `poplrrout' = r(poplrrout)
					mat `poporout' = r(poporout)
					mat `poplorout' = r(poplorout)
				}
				restore
			}
			//IPD, general design: the rows of the categorical covariates standardized. Per draw, every individual
			//is predicted at each level (all other covariates as observed, the study's effect drawn from its
			//conditional posterior given the study's data, as in smooth), averaged over the study's individuals,
			//then over the studies (equal weight): the summary of the included studies, standardized
			if `stdgen' & `nstd' > 0 & "`todo'" != "smooth" {
				tempname Ssim
				tempvar zint1
				local zv
				local sv
				if "`model'" == "random" {
					gen double `zint1' = 1 if `insample' == 1
					local zv "`zint1'"
					local sv "`varint'"
				}
				local xats
				local outs
				forvalues k = 1(1)`nstd' {
					local xats "`xats' `vnamelist_s`k'' |"
					tempname S`k'
					local outs "`outs' `S`k''"
				}
				cap noi mata: metapreg_pairsim("`vnamelist'", "`fevars'", `nsimsreq', "`zv'", "`sv'", "diag", "`tauscale'", ///
					"`event'", "`total'", "`stid'", "`rid'", "`sel'", "`link'", "`outs'", "`stid'", "`xats'", "")
				if _rc == 0 {
					global metapreg_stdrows 1
					ipd_stdrows, smats(`outs') todo(`todo') level(`level') ///
						popabsout(`popabsout') poprrout(`poprrout') poprdout(`poprdout') poplrrout(`poplrrout') ///
						poporout(`poporout') poplorout(`poplorout') ///
						levspec(`"`=strtrim("`stdspec'")'"')
				}
				else {
					noi di as txt "NOTE: standardized rows of the categorical covariates could not be computed; rows by observed level shown"
				}
			}
		}
		else if `paircellpath' {
			//IPD comparative: per draw, (beta_s, Sigma_s) from drawnorm; each study's effects drawn from their exact
			//conditional posterior given all its patients; patient proportions averaged within study arm (cell).
			//Then one row per study arm (2 per study), as aggregate comparative data.
			tempname P
			tempvar cell psel zslope zint wp
			drawnorm `bnamelist', n(`nsims') cov(`fullvarrawcoef') means(`fullrawcoef') seed(1)
			local fevars
			forvalues i = 1(1)`nfeff' {
				local fevars "`fevars' `beta`i''"
			}
			local zvars
			local sigvars
			local sigtype "diag"
			if "`model'" == "random" {
				if inlist("`cov'", "commonint", "freeint", "independent", "unstructured") {
					gen double `zslope' = 2.`varx' - $metapreg_zshift if `insample' == 1
					local zvars "`zslope'"
				}
				if !inlist("`cov'", "commonint", "freeint") {
					gen double `zint' = 1 if `insample' == 1
					local zvars "`zvars' `zint'"
				}
				if "`cov'" == "" | "`cov'" == "commonslope" {
					local sigvars "`varint'"
				}
				else if "`cov'" == "commonint" | "`cov'" == "freeint" {
					local sigvars "`varslope'"
				}
				else if "`cov'" == "independent" {
					local sigvars "`varslope' `varint'"
				}
				else if "`cov'" == "unstructured" {
					if "`predcmd'" == "meqrlogit_p" {
						local sigvars "`varslope' `varint' `fisherrho'"
						local sigtype "unstr_rho"
					}
					else {
						local sigvars "`varslope' `varint' `covar'"
						local sigtype "unstr_cov"
					}
				}
			}
			local sigscale "var"
			if "`predcmd'" == "meqrlogit_p" local sigscale "lnsd"
			gen byte `psel' = (`insample' == 1)
			//cells: study (x by) x levels of the other categorical covariates (e.g. smoke). Per draw, every row is
			//predicted with the first covariate set to each arm (passes t0/t1, same study effects), and the
			//predictions are averaged over the cell's patients (Total): the posterior margins treat, over(study [cell]).
			local catother : list catreg - varx
			local catother : list catother - by
			//with interaction: the equations of the other categorical covariates' interaction terms (e.g. smoke*treat)
			//go with those covariates: summarized on the study x level rows (ii), not on the study arms (i), where the
			//covariate is collapsed away ("variable smoke not found", then a conformability error when combining)
			local catint
			if "`interaction'" != "" & "`catother'" != "" {
				local eqsrc "`rawest'"
				if "`todo'" == "r" local eqsrc "`rrout'"
				cap local alleqs : roweq `eqsrc'
				local alleqs : list uniq alleqs
				foreach e of local alleqs {
					if strpos("`e'", "*") == 0 continue
					local eparts = subinstr("`e'", "*", " ", .)
					local eo : list eparts & catother
					if "`eo'" != "" local catint "`catint' `e'"
				}
			}
			egen `cell' = group(`gid' `catother') if `insample' == 1
			local zat0 "`zvars'"
			local zat1 "`zvars'"
			if "`zslope'" != "" {
				tempvar zs0 zs1
				gen double `zs0' = 0 - $metapreg_zshift if `insample' == 1
				gen double `zs1' = 1 - $metapreg_zshift if `insample' == 1
				local zat0 : subinstr local zvars "`zslope'" "`zs0'"
				local zat1 : subinstr local zvars "`zslope'" "`zs1'"
			}
			tempname P0c P0s P1c P1s N0c N0s N1c N1s
			cap mat drop `N0s'
			mata: metapreg_pairsim("`vnamelist'", "`fevars'", `nsimsreq', "`zvars'", "`sigvars'", "`sigtype'", "`sigscale'", ///
				"`event'", "`total'", "`gid'", "`rid'", "`psel'", "`link'", "`P0c' `P0s' `P1c' `P1s'", "`cell' `gid'", ///
				"`vnamelist_t0' | `vnamelist_t1'", "`zat0' | `zat1'", "`N0c' `N0s' `N1c' `N1s'")
			cap confirm matrix `N0s'
			local donewp = (_rc == 0)
			
			//study arms (2 per study, arm 0 then arm 1): columns interleaved; new-study draws (prediction) likewise
			tempname Ps Pc Psn Pcn
			forvalues k = 1(1)`=colsof(`P0s')' {
				mat `Ps' = nullmat(`Ps'), `P0s'[1..., `k'], `P1s'[1..., `k']
				if `donewp' mat `Psn' = nullmat(`Psn'), `N0s'[1..., `k'], `N1s'[1..., `k']
			}
			if "`catother'" != "" {
				forvalues k = 1(1)`=colsof(`P0c')' {
					mat `Pc' = nullmat(`Pc'), `P0c'[1..., `k'], `P1c'[1..., `k']
					if `donewp' mat `Pcn' = nullmat(`Pcn'), `N0c'[1..., `k'], `N1c'[1..., `k']
				}
			}
			
			if "`todo'" != "smooth" {
				//Summaries on reporting rows: (i) study arms -> first covariate, by() and Overall;
				//(ii) cell arms (study x level) -> the levels of the other categorical covariates. Each row = one arm
				//of one study (or study x level); every row weight 1, one pair per study (or study x level).
				tempname rawest1 rrout1 pop1 pop2 rr1 rd1 lrr1 or1 lor1 rr2 rd2 lrr2 or2 lor2
				local vxlab : value label `varx'
				foreach lev in 1 2 {
					if `lev' == 2 & "`catother'" == "" continue
					preserve
					keep if `insample' == 1
					if `lev' == 1 {
						//study arms: observed counts per arm
						local cellby "`gid' `studyid' `by' `varx'"
						local cellby : list uniq cellby
						collapse (sum) `event' `total', by(`cellby')
						bysort `gid' (`varx'): gen `idpair' = _n
					}
					else {
						//study x level: both arms (counterfactual), counts of the cell
						local cellby "`cell' `gid' `studyid' `by' `catother'"
						local cellby : list uniq cellby
						collapse (sum) `event' `total', by(`cellby')
						drop `gid'
						rename `cell' `gid'
						expand 2
						bysort `gid': gen `idpair' = _n
						gen `varx' = cond(`idpair' == 1, `armlev0', `armlev1')
						if "`vxlab'" != "" label values `varx' `vxlab'
					}
					sort `gid' `idpair'
					gen `rid' = _n
					gen byte `insample' = 1
					foreach v in `modeles' `modellci' `modeluci' {
						cap gen double `v' = .
					}
					local ncells = _N
					if `nsimsreq' > _N set obs `nsimsreq'
					local cnames
					forvalues c = 1(1)`ncells' {
						local cnames "`cnames' postsim__phat_`c'"
					}
					if `lev' == 1 local Pl "`Ps'"
					else local Pl "`Pc'"
					matname `Pl' `cnames', col(.) explicit
					svmat double `Pl', names(col)
					if `donewp' {
						local nnames : subinstr local cnames "postsim__phat_" "postsim__pnew_", all
						if `lev' == 1 local Pln "`Psn'"
						else local Pln "`Pcn'"
						matname `Pln' `nnames', col(.) explicit
						svmat double `Pln', names(col)
					}
					//modelled p per row: the mean over the draws
					forvalues c = 1(1)`ncells' {
						qui sum postsim__phat_`c', meanonly
						replace `modelp' = r(mean) in `c'
					}
					replace `modelrr' = `modelp'[_n] / `modelp'[_n-1] if (`gid'[_n]==`gid'[_n-1]) & (`idpair' == 2)
					replace `modelrd' = `modelp'[_n] - `modelp'[_n-1] if (`gid'[_n]==`gid'[_n-1]) & (`idpair' == 2)
					replace `modellrr' = ln(`modelrr')
					replace `modelor' = (`modelp'[_n]/(1 - `modelp'[_n])) / (`modelp'[_n-1]/(1 - `modelp'[_n-1])) if (`gid'[_n]==`gid'[_n-1]) & (`idpair' == 2)
					replace `modellor' = ln(`modelor')
					tempvar rsel
					gen byte `rsel' = (`insample' == 1)
					mata: metapreg_pairvars("`rid'", "`gid'", "`idpair'", "`rsel'")
					if `donewp' mata: metapreg_pairvars("`rid'", "`gid'", "`idpair'", "`rsel'", "new")
					
					//(i): without the rows of the other categorical covariates; (ii): only those rows
					if `lev' == 1 {
						local catl : list catreg - catother
						if "`todo'" == "p" at_eqrows `rawest', eqs(`catother' `catint') out(`rawest1') drop
						if "`todo'" == "r" at_eqrows `rrout', eqs(`catother' `catint') out(`rrout1') drop
					}
					else {
						local catl "`catreg'"
						if "`todo'" == "p" mat `rawest1' = `rawest'
						if "`todo'" == "r" mat `rrout1' = `rrout'
					}
					if "`todo'" == "p" {
						cap noi qui postsim_summary_p, studyid(`studyid') modeles(`modeles') modellci(`modellci') modeluci(`modeluci') ///
							rawest(`rawest1') model(`model') `interaction' catreg(`catl') ///
							varx(`varx') by(`by') `stratify' rid(`rid') insample(`insample') ///
							event(`event') total(`total') p(`p') level(`level')
						cap mat `pop`lev'' = r(popabsout)
					}
					if "`todo'" == "r" {
						cap noi qui postsim_summary_r, studyid(`studyid') modeles(`modeles') modellci(`modellci') modeluci(`modeluci') ///
							rid(`rid') idpair(`idpair') gid(`gid') insample(`insample') event(`event') total(`total') ///
							p(`p') level(`level') model(`model') ///
							aliasdesign(`aliasdesign') `comparative' ///
							varx(`varx') catreg(`catl') by(`by') rrout(`rrout1')
						foreach m in rr rd lrr or lor {
							cap mat ``m'`lev'' = r(pop`m'out)
						}
					}
					restore
				}
				//combine: (i) without Overall, the levels from (ii), then Overall from (i)
				if "`todo'" == "p" {
					if "`catother'" == "" mat `popabsout' = `pop1'
					else {
						tempname a b c
						at_eqrows `pop1', eqs(_) out(`a') drop
						at_eqrows `pop2', eqs(`catother' `catint') out(`b')
						at_eqrows `pop1', eqs(_) out(`c')
						mat `popabsout' = nullmat(`a') \ nullmat(`b') \ nullmat(`c')
					}
				}
				if "`todo'" == "r" {
					foreach m in rr rd lrr or lor {
						if "`catother'" == "" mat `pop`m'out' = ``m'1'
						else {
							tempname a b c
							at_eqrows ``m'1', eqs(_) out(`a') drop
							at_eqrows ``m'2', eqs(`catother' `catint') out(`b')
							at_eqrows ``m'1', eqs(_) out(`c')
							mat `pop`m'out' = nullmat(`a') \ nullmat(`b') \ nullmat(`c')
						}
					}
				}
			}
			else {
				//smooth (study level): per study arm, the standardized margins; the arm-level display is built later
				mat metapreg_ipdP = `Ps'
			}
		}
		else {
		
		//make matrices from the dataset
		//roweq(`idpair')
		if "`vnamelistat'" != "" mkmat `vnamelistat' if `insample'==1, matrix(`X')  rownames(`rid')
		else mkmat `vnamelist' if `insample'==1, matrix(`X')  rownames(`rid')
					
		tempvar present
		gen `present' = 1	
		
		drawnorm `bnamelist', n(`nsims') cov(`fullvarrawcoef') means(`fullrawcoef') seed(1)

		mkmat `bnamelist', matrix(`beta')
		
		//Subset the matrix
		if `ncoef' > `nfeff' {
			mat `simvar' = `beta'[1..`nsims', `=`nfeff'+1'..`ncoef']
			mat `beta' = `beta'[1..`nsims', 1..`nfeff']
		}
		
		mat `sims' = `beta'*`X''
		
		//Construct the names
		local ncols = colsof(`sims') //length of the vector
		local cnames :colnames `sims'
		
		local matcolnames
		
		forvalues c=1(1)`ncols' {
			local matrid : word `c' of `cnames'

			tempvar festudy`matrid'
			local matcolnames = "`matcolnames' `festudy`matrid''"
		}
		
		if "`model'" == "random" {
			//Append the var matrix
			mat `sims' = (`sims', `simvar')
			
			//Add varnames
			local matcolnames "`matcolnames' `simvarnames'"
		}
		
		//pass the names
		matname `sims' `matcolnames', col(.) explicit

		//Bring the matrix to the dataset
		svmat `sims', names(col)
		
		if "`model'" == "random" {
			if ("`abnetwork'" !="" | "`cov'" !="")  {
				if "`cov'" !="unstructured" {
					gen `simrho' = 0
				}
				else {
					if "`predcmd'" == "meqrlogit_p" {
						gen `simrho' = tanh(`simfisherrho')
						replace `sreff1' = exp(`simvarslope') //Marginal se
						replace `sreff2' = sqrt((1 - (`simrho')^2)*(exp(`simvarint')^2)) //Conditional se
					}
					else {
						//Truncate the values to zero
						replace `simvarslope' = 0 if `simvarslope' < 0
						replace `simvarint' = 0 if `simvarint' < 0
						replace `simcovar' = 0 if `simvarslope' == 0 & `simvarint' == 0
						
						gen `simrho' = `simcovar'/sqrt(`simvarint'*`simvarslope')
						replace `sreff1' = sqrt(`simvarslope') //Marginal se
						replace `sreff2' = sqrt((1 - (`simrho')^2)*(`simvarint')) //Conditional se
					}
				}
				
				if "`predcmd'" == "meqrlogit_p" {
					if "`cov'" == "commonslope" | "`cov'" == "independent" | "`abnetwork'" !=""  {	
						replace `sreff2' = exp(`simvarint') //Marginal se
						
						if "`cov'" == "commonslope"  {
							gen `sreff1' = 0
							gen `reff1' = 0
						}
					}
					
					if "`cov'" == "commonint"| "`cov'" == "freeint"  | "`cov'" == "independent" | "`abnetwork'" !="" {	
						replace `sreff1' = exp(`simvarslope') //Marginal se
						
						if "`cov'" == "commonint" | "`cov'" == "freeint"  {
							gen `sreff2' = 0
							gen `reff2' = 0
						}
					}						
				}
				else {					
					if "`cov'" == "commonslope" | "`cov'" == "independent" | "`abnetwork'" !=""  {	
						replace `simvarint' = 0 if `simvarint' < 0
						replace `sreff2' = sqrt(`simvarint') //Marginal se
						
						if "`cov'" == "commonslope" {
							gen `sreff1' = 0
							gen `reff1' = 0
						}
					}
					
					if "`cov'" == "commonint" | "`cov'" == "freeint"  | "`cov'" == "independent" | "`abnetwork'" !="" {
						replace `simvarslope' = 0 if `simvarslope' < 0						
						replace `sreff1' = sqrt(`simvarslope') //Marginal se
						
						if "`cov'" == "commonint" | "`cov'" == "freeint" {
							gen `sreff2' = 0
							gen `reff2' = 0
						}
					}
				}
			}
			else {
				//Truncate the values to zero
				if inlist("`predcmd'", "melogit_p", "meglm_p") {
					replace `simvarint' = 0 if `simvarint' < 0
				}
			}
		}
		
		//# of obs
		count if `insample' == 1
		local nobs = r(N)
		
		//Paired designs (comparative, mpair, mcbnetwork), random effects: simulate the row proportions in Mata.
		//Per draw: (beta_s, Sigma_s) from drawnorm; the study effects (intercept and/or slope) drawn from their
		//approximate posterior given the study's own data and (beta_s, Sigma_s). Same principle as the general design.
		local pairsim = 0
		if ("`comparative'`mcbnetwork'`mpair'" != "") & ("`abnetwork'" == "") & ("`model'" == "random") {
			local pairsim = 1
			tempname Ppair
			tempvar zslope zint psel
			
			//Random-effects design per row (order as the variance parameters: slope, intercept)
			local zvars
			local sigtype
			if inlist("`cov'", "commonint", "freeint", "independent", "unstructured") {
				gen double `zslope' = 2.`varx' - $metapreg_zshift if `insample' == 1
				local zvars "`zslope'"
			}
			if !inlist("`cov'", "commonint", "freeint") {
				gen double `zint' = 1 if `insample' == 1
				local zvars "`zvars' `zint'"
			}
			//Simulated variance parameters (drawn with the fixed effects)
			if "`cov'" == "" | "`cov'" == "commonslope" {
				local sigvars "`varint'"
				local sigtype "diag"
			}
			else if "`cov'" == "commonint" | "`cov'" == "freeint" {
				local sigvars "`varslope'"
				local sigtype "diag"
			}
			else if "`cov'" == "independent" {
				local sigvars "`varslope' `varint'"
				local sigtype "diag"
			}
			else if "`cov'" == "unstructured" {
				if "`predcmd'" == "meqrlogit_p" {
					local sigvars "`varslope' `varint' `fisherrho'"
					local sigtype "unstr_rho"
				}
				else {
					local sigvars "`varslope' `varint' `covar'"
					local sigtype "unstr_cov"
				}
			}
			local sigscale "var"
			if "`predcmd'" == "meqrlogit_p" local sigscale "lnsd"
			
			local fevars
			forvalues i = 1(1)`nfeff' {
				local fevars "`fevars' `beta`i''"
			}
			gen byte `psel' = (`insample' == 1)
			
			tempname Ppairnew
			cap mat drop `Ppairnew'
			mata: metapreg_pairsim("`vnamelist'", "`fevars'", `nsims', "`zvars'", "`sigvars'", "`sigtype'", "`sigscale'", ///
				"`event'", "`total'", "`gid'", "`rid'", "`psel'", "`link'", "`Ppair'", "", "`vnamelistat'", "", "`Ppairnew'")
			
			local pnames
			forvalues j = 1(1)`nobs' {
				gen double postsim__phat_`j' = .
				local pnames "`pnames' postsim__phat_`j'"
			}
			mata: st_store((1, `nsims'), tokens(st_local("pnames")), st_matrix("`Ppair'"))
			//new-study pair draws (prediction), random effects
			cap confirm matrix `Ppairnew'
			if _rc == 0 {
				local pnames
				forvalues j = 1(1)`nobs' {
					gen double postsim__pnew_`j' = .
					local pnames "`pnames' postsim__pnew_`j'"
				}
				mata: st_store((1, `nsims'), tokens(st_local("pnames")), st_matrix("`Ppairnew'"))
			}
		}
		
		//Generate the p's (rows not simulated in Mata: fixed effects, abnetwork, beta-binomial)
		forvalues j=1(1)`nobs' { 
			*tempvar phat`j' 
			if `pairsim' continue
				
			if "`comparative'`mcbnetwork'`abnetwork'`mpair'" == "" {
				*tempvar phat`j' 
			
				if "`model'" == "random" {
					tempvar restudy`j'
					//EB re 
					sum `reff' if `rid' == `j' 
					local reff_`j' = r(mean)
					
					/*OLD (25.11.2026): EB re + a new study effect from N(0, tau2)
					if "`predcmd'" == "meqrlogit_p" {
						gen `restudy`j'' = rnormal(0, exp(`simvarint'))
					}
					else {
						gen `restudy`j'' = rnormal(0, sqrt(`simvarint'))
					}
					*/
					//NEW (25.11.2026): study characteristics fixed - EB re + its uncertainty N(0, se(EB re)^2)
					sum `sreff' if `rid' == `j'
					local sreff_`j' = r(mean)
					gen `restudy`j'' = rnormal(0, `sreff_`j'')
					
					gen postsim__phat_`j' = `invfn'(`reff_`j'' + `restudy`j'' + `festudy`j'')`closebracket'
				}
				else {
					gen postsim__phat_`j' = `invfn'(`festudy`j'')`closebracket'
				}
			}
			if "`comparative'`mcbnetwork'`abnetwork'`mpair'" != "" {
				sum `gid' if `rid' == `j'
				local index = r(min)
				
				sum `idpair' if `rid' == `j'
				local pair = r(min)
				
				//Generate the variables
				tempvar phat_`pair'`index'
				
				if "`model'" == "random" {
					//EB re 
					sum `reff' if `rid' == `j' 
					local reff_`j' = r(mean)
						
					/*OLD (25.11.2026): EB re + a new study effect from N(0, tau2), shared by the rows of a study
					if `pair' == 1 {
						//re - same per study				
						tempvar restudy`index'
						
						if "`abnetwork'`cov'" == "" {
							if "`predcmd'" == "meqrlogit_p" {
								gen `restudy`index'' = rnormal(0, exp(`simvarint'))
							}
							else {
								gen `restudy`index'' = rnormal(0, sqrt(`simvarint'))
							}
						}
						else if "`abnetwork'" !="" | "`cov'" !="" {
							replace `reff1' = rnormal(0, `sreff1')
							
							if "`cov'" =="unstructured" { 
								replace `reff2' = rnormal(`simrho'*`sreff2'*(`reff1'/`sreff1'), `sreff2')
							}
							else {
								replace `reff2' = rnormal(0, `sreff2')
							}
							
							gen `restudy`index'' = `reff1' + `reff2'
						}
					}					
					gen postsim__phat_`j' = `invfn'(`reff_`j'' + `restudy`index'' +  `festudy`j'')`closebracket'
					*/
					/*25.11.2026: EB re of the row + its uncertainty (tau2 and beta fixed in the study effect)
					if `pair' == 1 {
						tempvar zstudy`index'
						gen `zstudy`index'' = rnormal(0, 1)
					}
					sum `sreff' if `rid' == `j'
					local sreff_`j' = r(mean)
					gen postsim__phat_`j' = `invfn'(`reff_`j'' + `sreff_`j''*`zstudy`index'' +  `festudy`j'')`closebracket'
					*/
					//26.11.2026: postsim__phat_`j' simulated in Mata above (metapreg_pairsim); abnetwork keeps the OLD draw
					if !`pairsim' {
						if `pair' == 1 {
							tempvar restudy`index'
							replace `reff1' = rnormal(0, `sreff1')
							if "`cov'" =="unstructured" { 
								replace `reff2' = rnormal(`simrho'*`sreff2'*(`reff1'/`sreff1'), `sreff2')
							}
							else {
								replace `reff2' = rnormal(0, `sreff2')
							}
							gen `restudy`index'' = `reff1' + `reff2'
						}
						gen postsim__phat_`j' = `invfn'(`reff_`j'' + `restudy`index'' +  `festudy`j'')`closebracket'
					}
				}
				else {
					gen postsim__phat_`j' = `invfn'(`festudy`j'')`closebracket'
				}
			}
		}
		//The r's per study pair (Mata): postsim__{rr,rd,lrr,or,lor}hat_<gid> from the pair's two rows (pair 2 vs pair 1)
		if "`comparative'`mcbnetwork'`aliasdesign'`mpair'" != ""  {
			tempvar rsel
			gen byte `rsel' = (`insample' == 1)
			mata: metapreg_pairvars("`rid'", "`gid'", "`idpair'", "`rsel'")
			cap ds postsim__pnew_*
			if _rc == 0 mata: metapreg_pairvars("`rid'", "`gid'", "`idpair'", "`rsel'", "new")
		}
			
		//Summarize	
		if "`todo'" == "p" {
			cap noi qui postsim_summary_p, studyid(`studyid') modeles(`modeles') modellci(`modellci') modeluci(`modeluci') ///
					rawest(`rawest') model(`model') `interaction' catreg(`catreg') ///
					varx(`varx') by(`by') `stratify' rid(`rid') insample(`insample') ///
					event(`event') total(`total') p(`p') level(`level') `mcbnetwork'
				
			mat `popabsout' = r(popabsout)
		}
		
		if "`todo'" == "r" {
			cap noi qui postsim_summary_r, studyid(`studyid') modeles(`modeles') modellci(`modellci') modeluci(`modeluci') ///
				rid(`rid') idpair(`idpair') gid(`gid') insample(`insample') event(`event') total(`total') ///
				p(`p') level(`level') model(`model') ///
				aliasdesign(`aliasdesign') `comparative' `mcbnetwork' `mpair' ///
				varx(`varx') catreg(`catreg') by(`by') rrout(`rrout')
			
			mat `poprdout' = r(poprdout)
			mat `poprrout' = r(poprrout)
			mat `poplrrout' = r(poplrrout)
			mat `poporout' = r(poporout)
			mat `poplorout' = r(poplorout)
		}
		
		if "`todo'" == "smooth" {			
			postsim_smooth , modeles(`modeles') modellci(`modellci') modeluci(`modeluci') ///
				rid(`rid') insample(`insample') model(`model') stat(`stat') ///
				level(`level') outplot(`outplot') idpair(`idpair') gid(`gid') eta(`eta') modelse(`modelse') link(`link')

		}
		drop if `present' != 1
		
		//drop the extra variables 
		drop postsim__phat_* 
		cap drop postsim__rrhat_* postsim__rdhat_* postsim__lrrhat_* postsim__orhat_* postsim__lorhat_*
		cap drop postsim__pnew_* postsim__rrnew_* postsim__rdnew_* postsim__lrrnew_* postsim__ornew_* postsim__lornew_*
		}
	}
		
	//Return matrices
	if "`todo'" =="p" {
		return matrix outmatrix = `popabsout'
	}
	if "`todo'" == "r" {		
		return matrix rdoutmatrix = `poprdout'
		return matrix rroutmatrix = `poprrout'
		return matrix lrroutmatrix = `poplrrout'
		return matrix oroutmatrix = `poporout'
		return matrix loroutmatrix = `poplorout'
	}
end
**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: postsim_summary_p

cap program drop postsim_summary_p
program define postsim_summary_p, rclass

	#delimit ;
syntax  [if] [in], rid(varname) insample(varname) 
	event(varname) total(varname) rawest(name) 
	modeles(varlist) modellci(varlist) modeluci(varlist) 
	 model(string) 
	[studyid(varname) outplot(string) baselevel(integer 1) cov(string)  comparative aliasdesign(string) level(real 95) 
	interaction abnetwork mcbnetwork mpair varx(varname) 
	stat(string) p(integer 0) catreg(varlist) by(varname) stratify ]
	;
	#delimit cr
	
	tempname popabsout popabsouti 
	
	tempvar hold holdleft holdright sumphat meanphat subset subsetid studytot wrow meanpnew sel
	
	tokenize `modeles'
	local modelp "`1'"
	local modelrr "`2'"
	local  modelrd "`3'"
	local  modellrr  "`4'"
	local  modelor "`5'"
	local  modellor	"`6'"
	
	tokenize `modellci'
	local modelplci "`1'"
	local modelrrlci "`2'"
	local  modelrdlci "`3'"
	local  modellrrlci  "`4'"
	local  modelorlci "`5'"
	local  modellorlci	"`6'"
	
	tokenize `modeluci'
	local modelpuci "`1'"
	local modelrruci "`2'"
	local  modelrduci "`3'"
	local  modellrruci  "`4'"
	local  modeloruci "`5'"
	local  modelloruci	"`6'"

	//Summarize p
	local nrows = rowsof(`rawest') //length of the vector
	local rnames :rownames `rawest'
	local eqnames :roweq `rawest'
	local newnrows = 0
	local mindex = 0
	
	
	//Frequentist: add overall if absent (e.g. mcbnetwork), as in the Bayesian summaries
	if strpos("`model'", "bayes") == 0 & `nrows' > 1 & strpos(" `rnames' ", " Overall ") == 0 & "`mcbnetwork'" != "" {
		local eqnames = "`eqnames' _"
		local rnames = "`rnames' Overall"
	}
	if strpos("`model'", "bayes") == 1 {
		//Add overall (unless rawest has one already: continuous covariates only)
		if `nrows' > 1 & strpos(" `rnames' ", " Overall ") == 0 {
			local eqnames = "`eqnames' _"
			local rnames = "`rnames' Overall"
		}
	
		//Add main effects if absent
		if "`interaction'" != ""  {
			local catvars "`catreg' `varx'"
			foreach c of local catvars {
				if strpos("`eqnames'", "`c'") ==0{
					qui levelsof `c', local(codelevels)
					local nlevels : word count `r(levels)'
					
					foreach l of local codelevels {
						local lab:label `c' `l'
						local lab = ustrregexra("`lab'", " ", "_")
						local eqnames = "`c' `eqnames'"
						local rnames = "`lab' `rnames'"						
					}
				}
			}
		}
		
		//Add by
		if ("`by'" != "" & "`stratify'"  == "")  {
			qui levelsof `by', local(codelevels)
			local nlevels : word count `r(levels)'
				
			foreach l of local codelevels {
				local lab:label `by' `l'
				local lab = ustrregexra("`lab'", " ", "_")
				local eqnames = "`by' `eqnames'"
				local rnames = "`lab' `rnames'"						
			}
		}
	}

	foreach vari of local eqnames {		
		local ++mindex
		local group : word `mindex' of `rnames'
		
		//Skip if continous variable
		if (strpos("`vari'", "_") == 1) & ("`group'" != "Overall") & "`mpair'" == "" {
			continue
		}
		
		cap drop `subset' `subsetid'
		
		if "`group'" != "Overall" {
			if strpos("`vari'", "*") == 0 {
				cap drop `hold'
				decode `vari', gen(`hold')
				cap drop `subset'
				local latentgroup = ustrregexra("`group'", "_", " ")
				gen `subset' = 1 if `hold' == "`latentgroup'" & `insample' == 1 
			}
			else {
				tokenize `vari', parse("*")
				local leftvar = "`1'"
				local rightvar = "`3'"
				
				tokenize `group', parse("|")
				local leftgroup = "`1'"
				local rightgroup = "`3'"
				
				cap drop `holdleft' `holdright'
				decode `leftvar', gen(`holdleft')
				decode `rightvar', gen(`holdright')
				cap drop `subset'
				local latentleftgroup = ustrregexra("`leftgroup'", "_", " ")
				local latentrightgroup = ustrregexra("`rightgroup'", "_", " ")
				gen `subset' = 1 if (`holdleft' == "`latentleftgroup'") & (`holdright' == "`latentrightgroup'") & (`insample' == 1)
			}					
			egen `subsetid' = seq() if `subset' == 1
		}
		else {
			//All
			gen `subset' = 1 if `insample' == 1 
			gen `subsetid' = `rid'
		}
		
		count if `subset' == 1 
		local nsubset = r(N)
		
		//Row weights: patients within study, studies equal (precision already enters through the fit and the shrinkage)
		cap drop `studytot' `wrow'
		if "`studyid'" != "" {
			egen `studytot' = total(`total') if `subset' == 1, by(`studyid')
		}
		else {
			gen `studytot' = `total' if `subset' == 1
		}
		if "$metapreg_ipdw" != "" gen `wrow' = `total'/`studytot' if `subset' == 1
		else gen `wrow' = 1 if `subset' == 1
		
		//Get the strata total
		sum `total' if `subset' == 1
		local stratatotal = r(sum)
		
		//Get the strata events
		sum `event' if `subset' == 1
		local strataevents = r(sum)
						
		tempvar ones zeros
		gen `ones' = `event'==`total' 
		sum `ones' if `subset' == 1 
		local sumones = r(sum)
		
		gen `zeros' = `event'==0 
		sum `zeros' if `subset' == 1  
		local sumzeros = r(sum)
		
		cap drop `meanphat'   //sumphat is no longer created (Mata); a missing name makes cap drop drop nothing
		
		//Weighted mean over the rows of the simulated values, per draw (Mata: no loop over the rows)
		cap drop `sel'
		gen byte `sel' = (`subset' == 1)
		//Replace ones/zeros if seperated				
		if ((`sumones' == `nsubset') | (`sumzeros' == `nsubset')) & `p'== 1 & strpos("`model'", "bayes") == 0 {
			mata: metapreg_fillsep("postsim__phat_", "`rid'", "`sel'", `=`strataevents'/`stratatotal'')
		}
		mata: metapreg_wmean("postsim__phat_", "`rid'", "`wrow'", "`sel'", "`meanphat'")
		//new-study draws (prediction), same weights; created only if postsim__pnew_* exist
		cap drop `meanpnew'
		mata: metapreg_wmean("postsim__pnew_", "`rid'", "`wrow'", "`sel'", "`meanpnew'")
		
		if strpos("`model'", "bayes") == 0 {
			//Obtain mean of modelled estimates (patient-weighted)
			sum `modelp' [aw=`wrow'] if `subset' == 1
			local meanmodelp = r(mean)
		}
		
		//at() contrasts (general design): keep this combination's Overall draws
		if "$metapreg_atcur" != "" & "`group'" == "Overall" {
			mata: metapreg_atdraws_keep("`meanphat'", $metapreg_atcur)
		}
		
		//Standard error
		sum `meanphat'	
		local postse = r(sd)
		local postmean =  r(mean)
		
		//Obtain the quantiles
		centile `meanphat', centile(50 `=(100-`level')/2' `=100 - (100-`level')/2')
		local median = r(c_1) //Median
		local lowerp = r(c_2) //Lower centile
		local upperp = r(c_3) //Upper centile
		local nreps = r(N)
		
		//Prediction interval: new study with the same covariate mix
		//Prediction: distribution of the true proportion in a new study (median, 50% and level% limits)
		foreach q in predmed predq25 predq75 predlo predhi {
			local `q' = .
		}
		cap confirm variable `meanpnew'
		if _rc == 0 {
			centile `meanpnew', centile(50 25 75 `=(100-`level')/2' `=100 - (100-`level')/2')
			local predmed = r(c_1)
			local predq25 = r(c_2)
			local predq75 = r(c_3)
			local predlo = r(c_4)
			local predhi = r(c_5)
			drop `meanpnew'
		}
		
		if strpos("`model'", "bayes") == 0 & "$metapreg_atrun" == "" {
			mat `popabsouti' = (`meanmodelp', `postse', `median', `lowerp', `upperp', `nreps', `predmed', `predq25', `predq75', `predlo', `predhi')
		}
		else {
			mat `popabsouti' = (`postmean', `postse', `median', `lowerp', `upperp', `nreps', `predmed', `predq25', `predq75', `predlo', `predhi')
		}
		mat rownames `popabsouti' = `vari':`group'
		
		//Stack the matrices
		local ++newnrows
		if `newnrows' == 1 {
			mat `popabsout' = `popabsouti'	
		}
		else {
			mat `popabsout' = `popabsout'	\  `popabsouti'
		}
	}
	
	mat colnames `popabsout' = Mean SE Median Lower Upper Simulation_size Pred_median Pred_25 Pred_75 Pred_lower Pred_upper
	return matrix popabsout = `popabsout'
end
**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: postsim_summary_r
cap program drop postsim_summary_r
program define postsim_summary_r, rclass
	#delimit ;
	syntax  [if] [in], rid(varname) insample(varname) 
	[studyid(varname) gid(varname) idpair(varname) event(varname) total(varname) rrout(name) link(string) 
	modeles(varlist) modellci(varlist) modeluci(varlist) baselevel(integer 1) cov(string) 
	model(string) comparative aliasdesign(string) by(varname) level(real 95) interaction abnetwork mcbnetwork mpair varx(varname) 
	stat(string) nsims(string) p(integer 0) catreg(varlist)  stratify]
	;
	#delimit cr 
	
	//prediction (random effects): new-study pair draws present (postsim__rrnew_*)
	cap ds postsim__rrnew_*
	local donewr = (_rc == 0)
	
	//Transforming function to p
	if "`link'" == "cloglog" {
		local invfn "invcloglog"
	}
	else if "`link'" == "loglog" {
		if "`model'" == "crbetabin" {
			local invfn "exp(-exp(-"
			local closebracket "))"
		}
		else {
			local invfn "1-invcloglog"
		}
		local sign -
	}
	else if "`link'" == "log" {
		local invfn "exp"
	}
	else {
		local invfn "invlogit"
	}
	
	tempname poprrout poprdout poprrouti poprdouti  poplrrout poplrrouti ///
				poporout poporouti poplorout poplorouti 
	
	tempvar  hold subset subsetid meanrrhat meanrdhat meanlrrhat meanorhat meanlorhat studytot wrow sel
	
	tokenize `modeles'
	local modelp "`1'"
	local modelrr "`2'"
	local  modelrd "`3'"
	local  modellrr  "`4'"
	local  modelor "`5'"
	local  modellor	"`6'"
	
	tokenize `modellci'
	local modelplci "`1'"
	local modelrrlci "`2'"
	local  modelrdlci "`3'"
	local  modellrrlci  "`4'"
	local  modelorlci "`5'"
	local  modellorlci	"`6'"
	
	tokenize `modeluci'
	local modelpuci "`1'"
	local modelrruci "`2'"
	local  modelrduci "`3'"
	local  modellrruci  "`4'"
	local  modeloruci "`5'"
	local  modelloruci	"`6'"
		
	local nrows = rowsof(`rrout') //length of the vector
	local rnames :rownames `rrout'
	local eqnames :roweq  `rrout'
	local newnrows 0
				
	if "`comparative'`mcbnetwork'`aliasdesign'`mpair'" == "" {
		local catvars : list uniq eqnames	
		local catvars : list catvars - underscore
		foreach vari of local catvars {
			if strpos("`vari'", "_") == 1 continue
			
			cap drop `hold'	
			decode `vari' if `insample' == 1, gen(`hold')
			
			levelsof `vari' if `insample' == 1, local(groupcodes)
			local ngroups : word count `r(levels)'
	
			local baselab:label `vari' `baselevel'
			
			//count in basegroup
			tempvar meanphat`baselevel' meanrrhat`baselevel' meanrdhat`baselevel' meanlrrhat`baselevel' meanorhat`baselevel' ///
					meanlorhat`baselevel' gid`baselevel' sumphat`baselevel' subsetid`baselevel'
					
			tempname poprrouti`baselevel' poprdouti`baselevel' poplrrouti`baselevel' poporouti`baselevel'  poplorouti`baselevel'
			
			count if `vari' == `baselevel' & `insample' == 1
			local ngroup`baselevel' = r(N)
			
			egen `subsetid`baselevel'' = group(`rid') if `vari' == `baselevel' & `insample' == 1
			
			cap drop `meanphat`baselevel''
			
			//Get the strata total
			sum `total' if `vari' == `baselevel' & `insample' == 1
			local stratatotal = r(sum)
			
			//Get the strata events
			sum `event' if `vari' == `baselevel' & `insample' == 1
			local strataevents = r(sum)
			
			//Get the strata size
			count if `vari' == `baselevel' & `insample' == 1
			local stratasize = r(N)
			
			tempvar ones zeros
			gen `ones' = `event'==`total' 
			sum `ones' if `vari' == `baselevel' & `insample' == 1
			local sumones = r(sum)
			
			gen `zeros' = `event'==0 
			sum `zeros' if `vari' == `baselevel' & `insample' == 1 
			local sumzeros = r(sum)
			
			//basegroup				
			//Row weights: patients within study, studies equal
			cap drop `studytot' `wrow'
			if "`studyid'" != "" {
				egen `studytot' = total(`total') if `vari' == `baselevel' & `insample' == 1, by(`studyid')
			}
			else {
				gen `studytot' = `total' if `vari' == `baselevel' & `insample' == 1
			}
			if "$metapreg_ipdw" != "" gen `wrow' = `total'/`studytot' if `vari' == `baselevel' & `insample' == 1
			else gen `wrow' = 1 if `vari' == `baselevel' & `insample' == 1
			
			//Weighted mean over the rows, per draw (Mata)
			cap drop `sel'
			gen byte `sel' = (`vari' == `baselevel' & `insample' == 1)
			if ((`sumones' == `stratasize') | (`sumzeros' == `stratasize')) & `p'== 1  {
				mata: metapreg_fillsep("postsim__phat_", "`rid'", "`sel'", `=`strataevents'/`stratatotal'')
			}
			mata: metapreg_wmean("postsim__phat_", "`rid'", "`wrow'", "`sel'", "`meanphat`baselevel''")
			
			if strpos("`model'", "bayes") == 0 {
				sum `modelp' [aw=`wrow'] if `vari' == `baselevel' & `insample' == 1
				local meanmodelp`baselevel' = r(mean)
			}
			else {
				sum `meanphat`baselevel''
				local meanmodelp`baselevel' =  r(mean)
			}
			
			mat `poprrouti`baselevel'' = (1, 0, 1, 1, 1, .)
			mat `poprdouti`baselevel'' = (0, 0, 0, 0, 0, .)
			mat `poplrrouti`baselevel'' = (0, 0, 0, 0, 0, .)
			mat `poporouti`baselevel'' = (1, 0, 1, 1, 1, .)
			mat `poplorouti`baselevel'' = (0, 0, 0, 0, 0, .)
			
			local baselab = ustrregexra("`baselab'", " ", "_")
			mat rownames `poprrouti`baselevel'' = `vari':`baselab'
			mat rownames `poprdouti`baselevel'' = `vari':`baselab'
			mat rownames `poplrrouti`baselevel'' = `vari':`baselab'
			mat rownames `poporouti`baselevel'' = `vari':`baselab'
			mat rownames `poplorouti`baselevel'' = `vari':`baselab'
			
			//Other groups
			local gstarted
			foreach g of local groupcodes {
				if `g' != `baselevel' {
					tempvar meanphat`g' meanrrhat`g' meanrdhat`g' meanlrrhat`g' meanorhat`g' meanlorhat`g' gid`g' sumphat`g' subsetid`g'
					tempname poprrouti`g' poprdouti`g' poplrrouti`g' poporouti`g' poplorouti`g'
					
					local glab:label `vari' `g'
					count if `vari' == `g' & `insample' == 1
					local ngroup`g' = r(N)	
					egen `subsetid`g'' = group(`rid') if `vari' == `g' & `insample' == 1
					
					//Get the strata total
					sum `total' if `vari' == `g' & `insample' == 1
					local stratatotal = r(sum)
					
					//Get the strata events
					sum `event' if `vari' == `g' & `insample' == 1
					local strataevents = r(sum)
					
					//Get the strata size
					count if `vari' == `g' & `insample' == 1
					local stratasize = r(N)
					
					tempvar ones zeros
					gen `ones' = `event'==`total' 
					sum `ones' if `vari' == `g' & `insample' == 1
					local sumones = r(sum)
					
					gen `zeros' = `event'==0 
					sum `zeros' if `vari' == `g' & `insample' == 1 
					local sumzeros = r(sum)
												
					//Group of interest
					//Row weights: patients within study, studies equal
					cap drop `studytot' `wrow'
					if "`studyid'" != "" {
						egen `studytot' = total(`total') if `vari' == `g' & `insample' == 1, by(`studyid')
					}
					else {
						gen `studytot' = `total' if `vari' == `g' & `insample' == 1
					}
					if "$metapreg_ipdw" != "" gen `wrow' = `total'/`studytot' if `vari' == `g' & `insample' == 1
					else gen `wrow' = 1 if `vari' == `g' & `insample' == 1
					
					//Weighted mean over the rows, per draw (Mata)
					cap drop `sel'
					gen byte `sel' = (`vari' == `g' & `insample' == 1)
					if ((`sumones' == `stratasize') | (`sumzeros' == `stratasize')) & `p'== 1 & strpos("`model'", "bayes") == 0  {
						mata: metapreg_fillsep("postsim__phat_", "`rid'", "`sel'", `=`strataevents'/`stratatotal'')
					}
					mata: metapreg_wmean("postsim__phat_", "`rid'", "`wrow'", "`sel'", "`meanphat`g''")
					
					//Generate R 
					gen `meanrrhat`g'' = `meanphat`g'' / `meanphat`baselevel''
					gen `meanrdhat`g'' =  `meanphat`g'' - `meanphat`baselevel''
					gen `meanlrrhat`g'' = ln(`meanrrhat`g'')
					gen `meanorhat`g'' = (`meanphat`g''/(1 - `meanphat`g'')) / (`meanphat`baselevel''/(1 - `meanphat`baselevel''))
					gen `meanlorhat`g'' = ln(`meanorhat`g'')

					//Obtain mean of modelled estimates
					if strpos("`model'", "bayes") == 0 {
						sum `modelp' [aw=`wrow'] if `vari' == `g' & `insample' == 1
						local meanmodelp`g' = r(mean)
						
						local meanmodelrr`g' = `meanmodelp`g'' / `meanmodelp`baselevel''
						local meanmodelrd`g' = `meanmodelp`g'' - `meanmodelp`baselevel''
						local meanmodellrr`g' = ln(`meanmodelp`g'' / `meanmodelp`baselevel'')
						local meanmodelor`g' = (`meanmodelp`g''/(1 - `meanmodelp`g'')) / (`meanmodelp`baselevel''/(1 - `meanmodelp`baselevel''))
						local meanmodellor`g' = ln((`meanmodelp`g''/(1 - `meanmodelp`g'')) / (`meanmodelp`baselevel''/(1 - `meanmodelp`baselevel'')))
					}
					
					//Standard error
					sum `meanrrhat`g''
					local postserr = r(sd)
					local postmeanrr = r(mean)
					
					sum `meanrdhat`g''
					local postserd = r(sd)
					local postmeanrd = r(mean)
					
					sum `meanlrrhat`g''
					local postselrr = r(sd)
					local postmeanlrr = r(mean)
					
					sum `meanorhat`g''
					local postseor = r(sd)
					local postmeanor = r(mean)
					
					sum `meanlorhat`g''
					local postselor = r(sd)
					local postmeanlor = r(mean)
					
					//Obtain the quantiles
					centile `meanrrhat`g'', centile(50 `=(100-`level')/2' `=100 - (100-`level')/2')
					local medianrr = r(c_1) //Median
					local lowerprr = r(c_2) //Lower centile
					local upperprr = r(c_3) //Upper centile
					local nrrreps = r(N)
					
					centile `meanrdhat`g'', centile(50 `=(100-`level')/2' `=100 - (100-`level')/2')
					local medianrd = r(c_1) //Median
					local lowerprd = r(c_2) //Lower centile
					local upperprd = r(c_3) //Upper centile
					local nrdreps = r(N)
					
					centile `meanlrrhat`g'', centile(50 `=(100-`level')/2' `=100 - (100-`level')/2')
					local medianlrr = r(c_1) //Median
					local lowerplrr = r(c_2) //Lower centile
					local upperplrr = r(c_3) //Upper centile
					local nlrrreps = r(N)
					
					centile `meanorhat`g'', centile(50 `=(100-`level')/2' `=100 - (100-`level')/2')
					local medianor = r(c_1) //Median
					local lowerpor = r(c_2) //Lower centile
					local upperpor = r(c_3) //Upper centile
					local norreps = r(N)
					
					centile `meanlorhat`g'', centile(50 `=(100-`level')/2' `=100 - (100-`level')/2')
					local medianlor = r(c_1) //Median
					local lowerplor = r(c_2) //Lower centile
					local upperplor = r(c_3) //Upper centile
					local nlorreps = r(N)
					
					if strpos("`model'", "bayes") == 0 & "$metapreg_atrun" == "" { 						
						mat `poprrouti`g'' = (`meanmodelrr`g'', `postserr', `medianrr', `lowerprr', `upperprr', `nrrreps')
						mat `poprdouti`g'' = (`meanmodelrd`g'', `postserd', `medianrd', `lowerprd', `upperprd', `nrdreps')
						mat `poplrrouti`g'' = (`meanmodellrr`g'', `postselrr', `medianlrr', `lowerplrr', `upperplrr', `nlrrreps')
						mat `poporouti`g'' = (`meanmodelor`g'', `postseor', `medianor', `lowerpor', `upperpor', `norreps')
						mat `poplorouti`g'' = (`meanmodellor`g'', `postselor', `medianlor', `lowerplor', `upperplor', `nlorreps')
					}
					else {
						mat `poprrouti`g'' = (`postmeanrr', `postserr', `medianrr', `lowerprr', `upperprr',  `nrrreps')
						mat `poprdouti`g'' = (`postmeanrd', `postserd', `medianrd', `lowerprd', `upperprd',  `nrdreps')
						mat `poplrrouti`g'' = (`postmeanlrr', `postselrr', `medianlrr', `lowerplrr', `upperplrr', `nlrrreps')
						mat `poporouti`g'' = (`postmeanor', `postseor', `medianor', `lowerpor', `upperpor', `norreps')
						mat `poplorouti`g'' = (`postmeanlor', `postselor', `medianlor', `lowerplor', `upperplor', `nlorreps')
					}
					
					local glab = ustrregexra("`glab'", " ", "_")
					mat rownames `poprrouti`g'' = `vari':`glab'
					mat rownames `poprdouti`g'' = `vari':`glab'
					mat rownames `poplrrouti`g'' = `vari':`glab'
					mat rownames `poporouti`g'' = `vari':`glab'
					mat rownames `poplorouti`g'' = `vari':`glab'
				}
				if "`gstarted'" == "" {  //first group (codes need not start at 1)
					local gstarted 1
					mat `poprrouti' = `poprrouti`g''
					mat `poprdouti' = `poprdouti`g''
					mat `poplrrouti' = `poplrrouti`g''
					mat `poporouti' = `poporouti`g''
					mat `poplorouti' = `poplorouti`g''
				}
				else {
					//Stack the matrices
					mat `poprrouti' = `poprrouti'	\  `poprrouti`g''
					mat `poprdouti' = `poprdouti'	\  `poprdouti`g''
					mat `poplrrouti' = `poplrrouti'	\  `poplrrouti`g''
					mat `poporouti' = `poporouti'	\  `poporouti`g''
					mat `poplorouti' = `poplorouti'	\  `poplorouti`g''
				}
			}
			//Stack the matrices
			local ++newnrows
			if `newnrows' == 1 {
				mat `poprrout' = `poprrouti'
				mat `poprdout' = `poprdouti'
				mat `poplrrout' = `poplrrouti'
				mat `poporout' = `poporouti'
				mat `poplorout' = `poplorouti'
			}
			else {
				mat `poprrout' = `poprrout'	\  `poprrouti'
				mat `poprdout' = `poprdout'	\  `poprdouti'
				mat `poplrrout' = `poplrrout'	\  `poplrrouti'
				mat `poporout' = `poporout'	\  `poporouti'
				mat `poplorout' = `poplorout'	\  `poplorouti'
			}
		}
	}
	
	if "`comparative'`mcbnetwork'`aliasdesign'`mpair'" != "" {
		//# of obs
		count if `insample' == 1
		local nobs = r(N)
	
		//Comparative R
		local mindex 0
		local newnrows 0
		
		if strpos("`model'", "bayes") == 1 {
			//Add overall
			if `nrows' > 1 {
				local eqnames = "`eqnames' _"
				local rnames = "`rnames' Overall"
			}
		}
						
		foreach vari of local eqnames {		
			local ++mindex
			local group : word `mindex' of `rnames'
			
			//Skip continuous-covariate rows (eq "_", e.g. the at() rows): not a subset of the data
			if (strpos("`vari'", "_") == 1) & ("`group'" != "Overall") continue
			
			cap drop `subset'
			if "`group'" != "Overall" {
				cap drop `hold'
				decode `vari', gen(`hold')
				
				local latentgroup = ustrregexra("`group'", "_", " ")
				gen `subset' = 1 if `hold' == "`latentgroup'"  & `insample' == 1
			}
			else {
				//All
				gen `subset' = 1  if `insample' == 1
			}
			
			cap drop `subsetid'
			egen `subsetid' = seq()	 if `subset' == 1
						
			count if `subset' == 1 & `idpair' == 2
			local nsubset = r(N)
			
			//Compute mean of simulated values			
			local rrlistvar
			local rdlistvar
			local lrrlistvar
			local orlistvar
			local lorlistvar

			cap drop `meanrrhat'  `meanrdhat' `meanlrrhat' `meanorhat' `meanlorhat'
			
			//One estimate per study pair (the pair == 2 row, postsim__*hat_<gid>): studies weigh equally.
			//Mean over the pairs, per draw (Mata: no loop over the rows)
			cap drop `sel'
			gen byte `sel' = (`subset' == 1 & `idpair' == 2)
			foreach m in rr rd lrr or lor {
				mata: metapreg_wmean("postsim__`m'hat_", "`gid'", "", "`sel'", "`mean`m'hat'")
				//Modelled estimates
				if strpos("`model'", "bayes") == 0 {
					sum `model`m'' if `sel' == 1 & `insample' == 1
					local meanmodel`m' = r(mean)
				}
			}

			//Standard error
			sum `meanrrhat'	
			local postserr = r(sd)
			local postmeanrr = r(mean)
			
			sum `meanrdhat'	
			local postserd = r(sd)
			local postmeanrd = r(mean)
			
			sum `meanlrrhat'	
			local postselrr = r(sd)
			local postmeanlrr = r(mean)
			
			sum `meanorhat'	
			local postseor = r(sd)
			local postmeanor = r(mean)
			
			sum `meanlorhat'	
			local postselor = r(sd)
			local postmeanlor = r(mean)
			
			//Obtain the quantiles
			centile `meanrrhat' , centile(50 `=(100-`level')/2' `=100 - (100-`level')/2')
			local medianrr = r(c_1) //Median
			local lowerprr = r(c_2) //Lower centile
			local upperprr = r(c_3) //Upper centile
			local nrrreps = r(N)
			
			centile `meanrdhat' , centile(50 `=(100-`level')/2' `=100 - (100-`level')/2')
			local medianrd = r(c_1) //Median
			local lowerprd = r(c_2) //Lower centile
			local upperprd = r(c_3) //Upper centile
			local nrdreps = r(N)
			
			centile `meanlrrhat' , centile(50 `=(100-`level')/2' `=100 - (100-`level')/2')
			local medianlrr = r(c_1) //Median
			local lowerplrr = r(c_2) //Lower centile
			local upperplrr = r(c_3) //Upper centile
			local nlrrreps = r(N)
			
			centile `meanorhat' , centile(50 `=(100-`level')/2' `=100 - (100-`level')/2')
			local medianor = r(c_1) //Median
			local lowerpor = r(c_2) //Lower centile
			local upperpor = r(c_3) //Upper centile
			local norreps = r(N)
			
			centile `meanlorhat' , centile(50 `=(100-`level')/2' `=100 - (100-`level')/2')
			local medianlor = r(c_1) //Median
			local lowerplor = r(c_2) //Lower centile
			local upperplor = r(c_3) //Upper centile
			local nlorreps = r(N)
			
			if strpos("`model'", "bayes") == 0 & "$metapreg_atrun" == "" {
				mat `poprrouti' = (`meanmodelrr', `postserr', `medianrr', `lowerprr', `upperprr', `nrrreps')
				mat `poprdouti' = (`meanmodelrd', `postserd', `medianrd', `lowerprd', `upperprd', `nrdreps')
				mat `poplrrouti' = (`meanmodellrr', `postselrr', `medianlrr', `lowerplrr', `upperplrr', `nlrrreps')
				mat `poporouti' = (`meanmodelor', `postseor', `medianor', `lowerpor', `upperpor', `norreps')
				mat `poplorouti' = (`meanmodellor', `postselor', `medianlor', `lowerplor', `upperplor', `nlorreps')
			}
			else {
				mat `poprrouti' = (`postmeanrr', `postserr', `medianrr', `lowerprr', `upperprr', `nrrreps')
				mat `poprdouti' = (`postmeanrd', `postserd', `medianrd', `lowerprd', `upperprd', `nrdreps')
				mat `poplrrouti' = (`postmeanlrr', `postselrr', `medianlrr', `lowerplrr', `upperplrr', `nlrrreps')
				mat `poporouti' = (`postmeanor', `postseor', `medianor', `lowerpor', `upperpor', `norreps')
				mat `poplorouti' = (`postmeanlor', `postselor', `medianlor', `lowerplor', `upperplor', `nlorreps')
			}
			//Prediction: the new study's RR/RD/OR per draw (postsim__<m>new_<gid>, from the new-study draws),
			//averaged over the pairs as above -> median, middle 50%, level% limits (columns 7-11)
			if `donewr' {
				tempvar meannew
				foreach m in rr rd lrr or lor {
					cap drop `meannew'
					mata: metapreg_wmean("postsim__`m'new_", "`gid'", "", "`sel'", "`meannew'")
					cap confirm variable `meannew'
					if _rc == 0 {
						centile `meannew', centile(50 25 75 `=(100-`level')/2' `=100 - (100-`level')/2')
						mat `pop`m'outi' = `pop`m'outi', (r(c_1), r(c_2), r(c_3), r(c_4), r(c_5))
						drop `meannew'
					}
					else mat `pop`m'outi' = `pop`m'outi', J(1, 5, .)
				}
			}
			
			mat rownames `poprrouti' = `vari':`group'
			mat rownames `poprdouti' = `vari':`group'
			mat rownames `poplrrouti' = `vari':`group'
			mat rownames `poporouti' = `vari':`group'
			mat rownames `poplorouti' = `vari':`group'
			
			//Stack the matrices
			local ++newnrows
			if `newnrows' == 1 {
				mat `poprrout' = `poprrouti'
				mat `poprdout' = `poprdouti'
				mat `poplrrout' = `poplrrouti'
				mat `poporout' = `poporouti'
				mat `poplorout' = `poplorouti'
			}
			else {
				mat `poprrout' = `poprrout'	\  `poprrouti'
				mat `poprdout' = `poprdout'	\  `poprdouti'
				mat `poplrrout' = `poplrrout'	\  `poplrrouti'
				mat `poporout' = `poporout'	\  `poporouti'
				mat `poplorout' = `poplorout'	\  `poplorouti'
			}
		}
	}
			
	local rcn "Mean SE Median Lower Upper Simulation_size"
	if colsof(`poprrout') == 11 local rcn "`rcn' Pred_median Pred_25 Pred_75 Pred_lower Pred_upper"
	mat colnames `poprdout' = `rcn'
	mat colnames `poprrout' = `rcn'
	mat colnames `poplrrout' = `rcn'
	mat colnames `poporout' = `rcn'
	mat colnames `poplorout' = `rcn'
	
	return matrix poprdout = `poprdout'
	return matrix poprrout = `poprrout'
	return matrix poplrrout = `poplrrout'
	return matrix poporout = `poporout'
	return matrix poplorout = `poplorout'
end		
**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*Helper: postsim_smooth

cap program drop postsim_smooth
program define postsim_smooth
	#delimit ;
	syntax  [if] [in], rid(varname) insample(varname)  
	[event(varname) total(varname) link(string) idpair(varname)
	modeles(varlist) modellci(varlist) modeluci(varlist) outplot(string)
	model(string) level(real 95) gid(varname) eta(varname) modelse(varname)
	stat(string) ]
	;
	#delimit cr 
	
	//Transforming function to p
	if "`link'" == "cloglog" {
		local invfn "invcloglog"
	}
	else if "`link'" == "loglog" {
		if "`model'" == "crbetabin" {
			local invfn "exp(-exp(-"
			local closebracket "))"
		}
		else {
			local invfn "1-invcloglog"
		}
		local sign -
	}
	else if "`link'" == "log" {
		local invfn "exp"
	}
	else {
		local invfn "invlogit"
	}
	
	tempvar subsetid 
	
	tokenize `modeles'
	local modelp "`1'"
	local modelrr "`2'"
	local  modelrd "`3'"
	local  modellrr  "`4'"
	local  modelor "`5'"
	local  modellor	"`6'"
	
	tokenize `modellci'
	local modelplci "`1'"
	local modelrrlci "`2'"
	local  modelrdlci "`3'"
	local  modellrrlci  "`4'"
	local  modelorlci "`5'"
	local  modellorlci	"`6'"
	
	tokenize `modeluci'
	local modelpuci "`1'"
	local modelrruci "`2'"
	local  modelrduci "`3'"
	local  modellrruci  "`4'"
	local  modeloruci "`5'"
	local  modelloruci	"`6'"
	
	foreach metric of local outplot {
		if strpos("`model'", "bayes") == 1 {
			if "`metric'" == "abs" {
				//# of obs
				count if `insample' == 1
				local nobs = r(N)
				
				gen `subsetid' = 1
			}
			else {
				count if `insample' == 1 & `idpair' == 2
				local nobs = r(N)
				
				egen `subsetid' = seq()	if `insample' == 1 & `idpair' == 2
			}
			
			forvalues j=1(1)`nobs' {			
				if "`metric'" == "abs" {
					sum postsim__phat_`j'
					local muphat = r(mean)
					centile postsim__phat_`j', centile(50 `=(100-`level')/2' `=100 - (100-`level')/2')
				}
				else {
					sum `gid' if `subsetid' == `j'
					local index = r(min)
					sum postsim__`metric'hat_`index'
					local murhat = r(mean)
					centile postsim__`metric'hat_`index', centile(50 `=(100-`level')/2' `=100 - (100-`level')/2')
				}

				local median = r(c_1) //Median
				local lowerp = r(c_2) //Lower centile
				local upperp = r(c_3) //Upper centile	
				
				if "`metric'" == "abs" {							
					if "`stat'" == "Median" {
						replace `modelp' = `median' if `insample' == 1 & `rid' == `j'
					}
					else {
						replace `modelp' = `muphat' if `insample' == 1 & `rid' == `j'
					}
					replace `modelplci' = `lowerp' if `insample' == 1 & `rid' == `j'
					replace `modelpuci' = `upperp' if `insample' == 1 & `rid' == `j'
				}
				else {
					
					if "`stat'" == "Median" {
						replace `model`metric'' = `median' if (`gid' == `index') & (`idpair' == 2) &  `insample' == 1
					}
					else {
						replace `model`metric'' = `murhat' if (`gid' == `index') & (`idpair' == 2) &  `insample' == 1
					}
					
					replace `model`metric'lci' = `lowerp' if (`gid' == `index') & (`idpair' == 2) &  `insample' == 1
					replace `model`metric'uci' = `upperp' if (`gid' == `index') & (`idpair' == 2) &  `insample' == 1
				}
			
			}
			
			drop `subsetid'
		}
		else {
			if "`metric'" == "abs" {
				
					//# of obs
					count if `insample' == 1
					local nobs = r(N)
												
					forvalues j=1(1)`nobs' {	
						centile postsim__phat_`j', centile(50 `=(100-`level')/2' `=100 - (100-`level')/2')
						
						local median = r(c_1) //Median
						local lowerp = r(c_2) //Lower centile
						local upperp = r(c_3) //Upper centile
						
						if "`stat'" == "Median" {
							replace `modelp' = `median' if `insample' == 1 & `rid' == `j'
						}
						//This approach introduces sampling error
						*replace `modelplci' = `lowerp' if `insample' == 1 & `rid' == `j'  
						*replace `modelpuci' = `upperp' if `insample' == 1 & `rid' == `j'
					}
				
				//obtain the CI's -- quick way
				local critvalue -invnorm((100-`level')/200)
				replace `modelplci' = `invfn'(`eta' - `sign' `critvalue'*`modelse')`closebracket' if  `insample' == 1 //lower
				replace `modelpuci' = `invfn'(`eta' +  `sign' `critvalue'*`modelse')`closebracket' if  `insample' == 1 //upper
			}
			else {
				*sum `gid' if `insample' == 1 
				count if `insample' == 1 & `idpair' == 2
				local nstudies = r(N)
				
				egen `subsetid' = seq()	if `insample' == 1 & `idpair' == 2
			
				forvalues j=1(1)`nstudies' {							
					sum `gid' if `subsetid' == `j'
					local index = r(min)
					
					//Obtain the quantiles
					centile postsim__`metric'hat_`index', centile(50 `=(100-`level')/2' `=100 - (100-`level')/2')
					
					local median = r(c_1) //Median
					local lowerp = r(c_2) //Lower centile
					local upperp = r(c_3) //Upper centile
					if "`stat'" == "Median" {
						replace `model`metric'' = `median' if (`gid' == `index') & (`idpair' == 2) &  `insample' == 1							
					}
					replace `model`metric'lci' = `lowerp' if (`gid' == `index') & (`idpair' == 2) &  `insample' == 1
					replace `model`metric'uci' = `upperp' if (`gid' == `index') & (`idpair' == 2) &  `insample' == 1
				}
				
				drop `subsetid'
			}
		}
	}	
end		
					

/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS: PRINTMAT +++++++++++++++++++++++++
							Print the outplot matrix micely
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
cap program drop printmat
program define printmat
	#delimit ;
	syntax, matrixout(name) type(string) [sumstat(string) dp(integer 2) power(integer 0) stratify 
		mpair mcbnetwork pcbnetwork abnetwork general comparative continuous p(integer 0) model(string) 
		nsims(string) link(string) inference(string) level(integer 95) interaction ]
	;
	#delimit cr
	//10.12.2026 notes of this table collected and printed together at the end (mpnote/mpnotes_flush)
	global metapreg_nnote 0
		//at() rows (eq "_", named e.g. age_20): displayed under a header like the levels of a covariate (age: 20, 25, ...)
		if "$metapreg_atn" != "" & "$metapreg_atn" != "0" & "$metapreg_ateq" != "" {
			tempname atshow
			mat `atshow' = `matrixout'
			local rn : rownames `atshow'
			local re : roweq `atshow'
			local fulln
			local nat 0
			forvalues r = 1(1)`=rowsof(`atshow')' {
				local rr : word `r' of `rn'
				local ee : word `r' of `re'
				local isat 0
				if "`ee'" == "_" {
					forvalues c = 1(1)$metapreg_atn {
						if "`rr'" == "${metapreg_atname`c'}" {
							local isat `c'
							continue, break
						}
					}
				}
				if `isat' {
					local fulln `"`fulln' ${metapreg_ateq}:${metapreg_atrow`isat'}"'
					local ++nat
				}
				else local fulln `"`fulln' `ee':`rr'"'
			}
			if `nat' {
				mat rownames `atshow' = `fulln'
				local matrixout `atshow'
			}
		}
		local nrows = rowsof(`matrixout')
		local ncols = colsof(`matrixout')
		local rnames : rownames `matrixout'
		local eqnames : roweq `matrixout'
		local rspec "--`="&"*`=`nrows' - 1''-"
		
		local rownames = ""
		local rownamesmaxlen = 10 /*Default*/
		forvalues r = 1(1)`nrows' {
			local rname : word `r' of `rnames'
			local nlen : strlen local rname
			local rownamesmaxlen = max(`rownamesmaxlen', min(`nlen', 32)) //Check if there is a longer name
		}
		
		if "`eqnames'" != "" {
			local neqnames = wordcount("`eqnames'")
			forvalues r = 1(1)`neqnames ' {
				local eqname : word `r' of `eqnames'
				local nlen : strlen local eqname
				local rownamesmaxlen = max(`rownamesmaxlen', min(`nlen', 32)) //Check if there is a longer name
			}
		}
		
		local nlensstat : strlen local sumstat
		local nlensstat = max(10, `nlensstat')
		if "`type'" == "rde" | "`type'" == "rre" | "`type'" == "ore" {
			di as res _n "****************************************************************************************"
			if "`inference'" == "frequentist" {
				di as txt _n "Wald-type test for nonlinear hypothesis"
				if "`type'" == "rre" { 
					di as txt _n "{phang}H0: All (log)RR equal vs. H1: Some (log)RR different {p_end}"
				}
				else if "`type'" == "rde" {
					di as txt _n "{phang}H0: All RD equal vs. H1: Some RD different {p_end}"
				}
				else if "`type'" == "ore" {
					di as txt _n "{phang}H0: All (log)OR equal vs. H1: Some (log)OR different {p_end}"
				}
			}
			#delimit ;
			noi matlist `matrixout', rowtitle(Parameter) 
						cspec(& %`rownamesmaxlen's |  %8.`=`dp''f &  %8.0f &  %8.`=`dp''f o2&) 
						rspec(`rspec') underscore nodotz
			;
			#delimit cr			
		}
		if inlist("`type'", "popabs", "poprr", "popor", "poprd", "poplrr", "poplor") {
			local patho 0
			if "`type'" == "popabs" {
				local parm "Proportion"
			}
			else if "`type'" == "poprr" {
				local parm "Proportion Ratio"
			}
			else if "`type'" == "poprd" {
				local parm "Proportion Difference"
			}
			else if "`type'" == "popor" {
				local parm "Odds Ratio"
			}
			else if "`type'" == "poplrr" {
				local parm "Log Proportion Ratio"
			}
			else if "`type'" == "poplor" {
				local parm "Log Odds Ratio"
			}
		
			di as res _n "****************************************************************************************"
			local cmph
			if "$metapreg_cmpnote" != "" & "`type'" != "popabs" local cmph " ($metapreg_cmpnote)"
			di as res _n "Summary of included studies: `parm'`cmph' "
			
			tempname mat2print
			mat `mat2print' = `matrixout'
			local nrows = rowsof(`mat2print')
			
			forvalues r = 1(1)`nrows' {
				mat `mat2print'[`r', 1] = `mat2print'[`r', 1]*10^`power'
				mat `mat2print'[`r', 3] = `mat2print'[`r', 3]*10^`power'
				mat `mat2print'[`r', 4] = `mat2print'[`r', 4]*10^`power'
				mat `mat2print'[`r', 5] = `mat2print'[`r', 5]*10^`power'
				forvalues c = 7(1)`=colsof(`mat2print')' {
					mat `mat2print'[`r', `c'] = `mat2print'[`r', `c']*10^`power'
				}
						
				forvalues c = 1(1)`=colsof(`mat2print')' {
					local cell = `mat2print'[`r', `c'] 
					if "`cell'" == "." {
						mat `mat2print'[`r', `c'] == .z
					}
				}
				
				//Diagnose the simulation
				local cellreps = `mat2print'[`r', 6] 
				if `cellreps' < `nsims' {
					local patho 1
				}
			}

			//With prediction: Simulation size, then the prediction interval for a new study
			local predspec ""
			if colsof(`mat2print') >= 11 local predspec "& %12.`=`dp''f & %12.`=`dp''f & %12.`=`dp''f & %12.`=`dp''f & %12.`=`dp''f"
			#delimit ;
			noi matlist `mat2print', rowtitle(Parameter) 
						cspec(& %`rownamesmaxlen's |  %8.`=`dp''f &  %8.`=`dp''f & %8.`=`dp''f & %8.`=`dp''f & %8.`=`dp''f & %15.0f `predspec' o2&) 
						rspec(`rspec') underscore nodotz
			;
			#delimit cr				
			if colsof(`mat2print') >= 11 {
				mpnote "Pred_*: distribution of the true `=lower("`parm'")' in a new study - median, middle 50% (Pred_25 - Pred_75) and limits at the same level as the summary (Pred_lower - Pred_upper)"
			}
		}
		if inlist("`type'", "exactor", "exactlor") {
			local typeinf "Exact"
			
			di as res _n "****************************************************************************************"
			if ("`type'" == "exactor") {
				di as res "{pmore2} `typeinf' summary: Odds Ratio, $metapreg_exactnote {p_end}"
			}
			else {
				di as res "{pmore2} `typeinf' summary: Log Odds Ratio, $metapreg_exactnote {p_end}"
			}
			di as res    "****************************************************************************************" 
			tempname mat2print

			mat `mat2print' = `matrixout'
			local nrows = rowsof(`mat2print')
			forvalues r = 1(1)`nrows' {
				mat `mat2print'[`r', 1] = `mat2print'[`r', 1]*10^`power'
				mat `mat2print'[`r', 3] = `mat2print'[`r', 3]*10^`power'
				mat `mat2print'[`r', 4] = `mat2print'[`r', 4]*10^`power'
						
				forvalues c = 1(1)4 {
					local cell = `mat2print'[`r', `c'] 
					if "`cell'" == "." {
						mat `mat2print'[`r', `c'] == .z
					}
				}
			}

			#delimit ;
			noi matlist `mat2print', rowtitle(Parameter) 
						cspec(& %`rownamesmaxlen's |  %`nlensstat'.`=`dp''f &  %9.`=`dp''f &  %9.`=`dp''f &  %9.`=`dp''f o2&) 
						rspec(`rspec') underscore  nodotz
			;
			#delimit cr
		}
		if ("`type'" == "raw") | ("`type'" == "abs") | ("`type'" == "exactabs") | ("`type'" == "rr")| ("`type'" == "or") |("`type'" == "rd") | inlist("`type'", "lrr", "lor") {
			if strpos("`model'", "random") != 0 {
				local typeinf "Conditional"
			}
			else if strpos("`model'",  "fixed") != 0 | strpos("`model'", "betabin") != 0  {
				local typeinf "Marginal"
			}
			else if ("`model'" == "hexact")  {
				local typeinf "Exact"
			}
			di as res _n "****************************************************************************************"
			if ("`type'" == "raw") { 
				if "`link'" == "cloglog" {
					local expression "complementary log-log estimates"
				}
				else if "`link'" == "loglog" {
					local expression "log-log estimates"
				}
				else {
					local expression "log-odds estimates"
				}
				di as res "{pmore2} `typeinf' Summary: `expression' {p_end}"
			}
			if `power' > 0 {
				local multiplier "*10^`power'"
			}
			if strpos("`type'", "abs") != 0 { 
				di as res "{pmore2} `typeinf' summary: Proportion`multiplier' {p_end}"
			}
			if ("`type'" == "rr") {
				local cmph
				if "$metapreg_cmpnote" != "" local cmph " ($metapreg_cmpnote)"
				di as res "{pmore2} `typeinf' summary: Proportion Ratio`multiplier'`cmph'  {p_end}"
			}
			if ("`type'" == "rd") {
				local cmph
				if "$metapreg_cmpnote" != "" local cmph " ($metapreg_cmpnote)"
				di as res "{pmore2} `typeinf' summary: Proportion Difference`multiplier'`cmph'  {p_end}"
			}
			if ("`type'" == "or") {
				local cmph
				if "$metapreg_cmpnote" != "" local cmph " ($metapreg_cmpnote)"
				di as res "{pmore2} `typeinf' summary: Odds Ratio`multiplier'`cmph'  {p_end}"
			}
			if inlist("`type'", "lrr", "lor") {
				local cmph
				if "$metapreg_cmpnote" != "" local cmph " ($metapreg_cmpnote)"
				local parm = cond("`type'" == "lrr", "Log Proportion Ratio", "Log Odds Ratio")
				di as res "{pmore2} `typeinf' summary: `parm'`cmph'  {p_end}"
			}
			di as res    "****************************************************************************************" 
			tempname mat2print
			if "`model'" == "hexact" {
				mat `matrixout' = `matrixout'[1..., 1..6]
			}
			
			mat `mat2print' = `matrixout'
			//log ratios, Bayesian: median and equal-tailed limits (3 columns)
			if colsof(`mat2print') == 3 {
				#delimit ;
				noi matlist `mat2print', rowtitle(Parameter) 
							cspec(& %`rownamesmaxlen's |  %`nlensstat'.`=`dp''f &  %9.`=`dp''f &  %9.`=`dp''f o2&) 
							rspec(`rspec') underscore  nodotz
				;
				#delimit cr
				mpnote "Median and equal-tailed limits of the posterior distribution of the log ratio"
			}
			else {
			local nrows = rowsof(`mat2print')
			forvalues r = 1(1)`nrows' {
				mat `mat2print'[`r', 1] = `mat2print'[`r', 1]*10^`power'
				mat `mat2print'[`r', 5] = `mat2print'[`r', 5]*10^`power'
				mat `mat2print'[`r', 6] = `mat2print'[`r', 6]*10^`power'
						
				forvalues c = 1(1)6 {
					local cell = `mat2print'[`r', `c'] 
					if "`cell'" == "." {
						mat `mat2print'[`r', `c'] == .z
					}
				}
			}
			
			#delimit ;
			noi matlist `mat2print', rowtitle(Parameter) 
						cspec(& %`rownamesmaxlen's |  %`nlensstat'.`=`dp''f &  %9.`=`dp''f &  %8.`=`dp''f &  %9.`=`dp''f &  %9.`=`dp''f &  %9.`=`dp''f o2&) 
						rspec(`rspec') underscore  nodotz
			;
			#delimit cr
			}
			
			/*if "`inference'" == "bayesian" {
				#delimit ;
				noi matlist `mat2print', rowtitle(Parameter) 
							cspec(& %`rownamesmaxlen's |  %`nlensstat'.`=`dp''f &  %9.`=`dp''f &  %8.`=`dp''f & %9.`=`dp''f & %9.`=`dp''f & %9.`=`dp''f &  %9.`=`dp''f &  %9.`=`dp''f o2&) 
							rspec(`rspec') underscore  nodotz
				;
				#delimit cr
			}
			else {
				#delimit ;
				noi matlist `mat2print', rowtitle(Parameter) 
							cspec(& %`rownamesmaxlen's |  %`nlensstat'.`=`dp''f &  %9.`=`dp''f &  %8.`=`dp''f & %9.`=`dp''f & %9.`=`dp''f & %9.`=`dp''f & %9.`=`dp''f &  %9.`=`dp''f &  %9.`=`dp''f o2&) 
							rspec(`rspec') underscore  nodotz
				;
				#delimit cr
			}*/
		}
		if ("`type'" == "het") {
			di as res _n "****************************************************************************************"
			if strpos("`model'", "betabin")== 1 {
				di as txt _n "Test of heterogeneity - LR Test: beta-binomial vs binomial model"
			}
			else {
				di as txt _n "Test of heterogeneity - LR Test: RE model vs FE model"
			}
			
			tempname mat2print
			mat `mat2print' = `matrixout'
			forvalues r = 1(1)`nrows' {
				forvalues c = 1(1)`ncols' {
					local cell = `mat2print'[`r', `c'] 
					if "`cell'" == "." {
						mat `mat2print'[`r', `c'] == .z
					}
				}
			}
				
			#delimit ;
			noi matlist `mat2print', 
						cspec(& %`rownamesmaxlen's |  %8.0f `="&  %12.`=`dp''f "*`=`ncols'-1'' o2&) 
						rspec(`rspec') underscore nodotz
			;
			#delimit cr	
			
			if strpos("`model'", "betabin")!= 0 {
				mpnote "H0: phi = 0 vs. H1: phi > 0"
			}
			else {
				mpnote "H0: Between-study variance(s) = 0  vs. H1: Between-study variance(s) > 0"
				local hetcn : colnames `matrixout'
				if strpos(" `hetcn' ", " sigma2share ") {
					mpnote "tau2share = 100*tau2/(tau2 + sigma2), sigma2share = 100*sigma2/(tau2 + sigma2): shares of the between-study variance (not I2; within-study variance not included)"
				}
			}
			
		}
		if ("`type'" == "mc") {
			di as res _n "****************************************************************************************"
			di as txt _n "Model comparison(s): Leave-one-out LR Test(s)"
			local rownamesmaxlen = max(`rownamesmaxlen', 17) //Check if there is a longer name
			
			tempname mat2print
			mat `mat2print' = `matrixout'
			local nrows = rowsof(`mat2print')
			local flag 0
			forvalues r = 1(1)`nrows' {					
				local pcell = `mat2print'[`r', 3] 
				if "`pcell'" == "." {
					local flag 1
				}
				if `flag' {
					continue, break
				}
			}
			
			//column formats for the number of columns (frequentist 4; Bayesian has a different number)
			local mcfmts "%8.`dp'f %8.0f %8.`dp'f %15.`dp'f %12.`dp'f %12.`dp'f %12.`dp'f %12.`dp'f"
			local mccols = colsof(`matrixout')
			local mcspec
			forvalues j = 1(1)`mccols' {
				local fj : word `j' of `mcfmts'
				if "`fj'" == "" local fj "%12.`dp'f"
				local mcspec "`mcspec' & `fj'"
			}
			local mcspec = substr("`mcspec'", 4, .)
			#delimit ;
			noi matlist `matrixout', rowtitle(Omitted Parameter) 
				cspec(& %`=`rownamesmaxlen' + 2's |  `mcspec' o2&) 
				rspec(`rspec') underscore nodotz
			;
			#delimit cr
			if "`interaction'" !="" {
				di as txt "*NOTE: Model with and without interaction parameter(s)"
			}
			else {
				di as txt "*NOTE: Model with and without main parameter(s)"
			}
			
			if 	"`inference'" == "frequentist" {
				di as txt "*NOTE: Delta BIC = BIC (specified model) - BIC (reduced model) "
				if `flag' {
					di as txt "*NOTE: Some p-value are missing because one or more assumptions of the LR test were violated"
				}
			}
			else {
				di as txt "*NOTE: Delta DIC = DIC (specified model) - DIC (reduced model) "
			}
		}
		
		//08.12.2026: say what the conditional and the population-averaged rows estimate (help: sumtable())
		if "`typeinf'" == "Conditional" & inlist("`type'", "raw", "abs", "exactabs", "rr", "rd", "or", "lrr", "lor") {
			mpnote "Conditional = a typical study: random effect(s) set to 0, covariates not in the row at their means"
		}
		else if ("`continuous'" != "") {
			mpnote "For continuous variable margins are computed at their respective mean"
		}
		if inlist("`type'", "popabs", "poprr", "poprd", "popor", "poplrr", "poplor") {
			mpnote "Summary of the included studies = average over the studies, each with its own random effect; covariates not in the row as observed"
		}
		if 	"`inference'" == "frequentist" {	
			if ("`type'" == "abs") | ("`type'" == "exactabs") {
				mpnote "H0: Est = 0.5 vs. H1: Est != 0.5"
			}
			if ("`type'" == "rr") {
				mpnote "H0: Est = 1 vs. H1: Est != 1"
			}
			if inlist("`type'", "raw", "lrr", "lor") {
				mpnote "H0: Est = 0 vs. H1: Est != 0"
			}
		}
		
		if ("`type'" == "popabs") | ("`type'" == "poprr") | ("`type'" == "poprd") | ("`type'" == "popor") | inlist("`type'", "poplrr", "poplor") {
			mpnote "`level'% centiles obtained from `nsims' simulations of the posterior distribution"
		}
		//only when there are rows other than Overall (covariate levels/values)
		local cmpov "Overall"
		local cmprows : rownames `matrixout'
		local cmprows : list cmprows - cmpov
		if "$metapreg_cmpnote" != "" & "`cmprows'" != "" & (inlist("`type'", "rr", "rd", "or", "lrr", "lor") | inlist("`type'", "poprr", "poprd", "popor", "poplrr", "poplor")) {
			mpnote "every row is $metapreg_cmpnote at that covariate level or value, not the level against its base"
		}
		mpnotes_flush
end	
/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS: BAYESESTRCORE +++++++++++++++++++++++++
							Obtain the RR after modelling
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
cap program drop bayesestrcore
program define bayesestrcore, rclass

syntax, event(varname) [confounders(varlist) varx(varname) scimethod(string) ///
			level(integer 95)  baselevel(integer 1) link(string) model(string) MUOFF interaction ] 
		
	tempname RRoutmatrix ORoutmatrix RDoutmatrix RRoutmatrixi ORoutmatrixi RDoutmatrixi etimat hpdmat
	
	//Inverse link function
	if "`link'" == "logit" {
		local invfn "invlogit"
	}
	else if "`link'" == "log" {
		local invfn "exp"
	}
	
	//Get the codes of varx
	if "`varx'" != "" {
		qui levelsof `varx', local(varxcodes)
		
		local first : word 1 of `varxcodes'
		local second : word 2 of `varxcodes'
		
		if "`first'" == "`baselevel'" {
			local varxgrp1 "`first'"
			local varxgrp2 "`second'"
		}
		else {
			local varxgrp1 "`second'"
			local varxgrp2 "`first'"
		}
	}
	local rownames = ""
	local rownamesmaxlen = 10 /*Default*/
	local runs 0
	foreach c of local confounders {
		local EstRDexpression //RD
		local EstRRexpression //RR
		local EstORexpression //OR
		
		qui levelsof `c', local(codelevels)
		local nlevels : word count `r(levels)'
		
		local test_`c'
		
		if "`muoff'" != "" {
			if "`varx'" != "" {
				foreach l of local codelevels {
					if "`interaction'" != "" & `l' > 1 {
						local xterm = "+ {`event':`l'.`c'#`varxgrp2'.`varx'}"
					}
					
					if "`link'" == "logit" {
						local EstORexpression = "`EstORexpression' (`c'_`l':exp({`event':`varxgrp2'.`varx'} `xterm'))"  //OR
					}
					else if "`link'" == "log" {
						local EstRRexpression = "`EstRRexpression' (`c'_`l':exp({`event':`varxgrp2'.`varx'} `xterm'))"  //RR
					}
					//Rowname
					local left = "`c'"
					local right = "`l'"
					
					local lab:label `left' `right'
					local lab = ustrregexra("`lab'", " ", "_")
					local nlen : strlen local lab
					local rownamesmaxlen = max(`rownamesmaxlen', min(`nlen', 32)) //Check if there is a longer name
					local rownames = "`rownames' `left':`lab'" 
				}
			}
			else {
				foreach l of local codelevels {
					if (`l' != `baselevel') {
						if "`link'" == "logit" {
							local EstORexpression = "`EstORexpression' (`c'_`l':exp({`event':`l'.`c'} `xterm'))"  //OR
						}
						else if "`link'" == "log" {
							local EstRRexpression = "`EstRRexpression' (`c'_`l':exp({`event':`l'.`c'} `xterm'))"  //RR
						}
						
						//Rowname
						local left = "`c'"
						local right = "`l'"
						
						local lab:label `left' `right'
						local lab = ustrregexra("`lab'", " ", "_")
						local nlen : strlen local lab
						local rownamesmaxlen = max(`rownamesmaxlen', min(`nlen', 32)) //Check if there is a longer name
						local rownames = "`rownames' `left':`lab'" 
					}
				}
			}
			
			if "`link'" == "logit" {
				local rr "norr"
			}
			else if "`link'" == "log" {
				local or "noor"
			}
		}
		else {
			if "`varx'" != "" {
				forvalues l = 1/`nlevels' {
				
					if `l' == 1 {
						local EstRDexpression = "`EstRDexpression' (`c'_`l':`invfn'({`event':mu} + {`event':`varxgrp2'.`varx'}) - `invfn'({`event':mu}))"
						
						if "`link'" == "logit" {
							local EstORexpression = "`EstORexpression' (`c'_`l':exp({`event':`varxgrp2'.`varx'}))"
							local EstRRexpression = "`EstRRexpression' (`c'_`l':`invfn'({`event':mu} + {`event':`varxgrp2'.`varx'}) / `invfn'({`event':mu}))"
						}
						else if "`link'" == "log" {
							local EstRRexpression = "`EstRRexpression' (`c'_`l':exp({`event':`varxgrp2'.`varx'}))"
							local EstORexpression = "`EstORexpression' (`c'_`l':exp(logit(`invfn'({`event':mu} + {`event':`varxgrp2'.`varx'})) - logit(`invfn'({`event':mu}))))"
						}
					}
					else {						
						if "`interaction'" != "" {
							local xterm = "+ {`event':`l'.`c'#`varxgrp2'.`varx'}"
						}
						
						local EstRDexpression = "`EstRDexpression' (`c'_`l':`invfn'({`event':mu} + {`event':`varxgrp2'.`varx'} + {`event':`l'.`c'} `xterm' ) - `invfn'({`event':mu} + {`event':`l'.`c'}))" 
						
						if "`link'" == "logit" {
							local EstORexpression = "`EstORexpression' (`c'_`l':exp({`event':`varxgrp2'.`varx'} `xterm'))"
							local EstRRexpression = "`EstRRexpression' (`c'_`l':`invfn'({`event':mu} + {`event':`varxgrp2'.`varx'} + {`event':`l'.`c'} `xterm' ) / `invfn'({`event':mu} + {`event':`l'.`c'}))" 
						}
						else if "`link'" == "log" {
							local EstRRexpression = "`EstRRexpression' (`c'_`l':exp({`event':`varxgrp2'.`varx'} `xterm'))"
							local EstORexpression = "`EstORexpression' (`c'_`l':exp(logit(`invfn'({`event':mu} + {`event':`varxgrp2'.`varx'} + {`event':`l'.`c'} `xterm' )) -logit(`invfn'({`event':mu} + {`event':`l'.`c'}))))" 
						}
					}
					//Rowname
					local left = "`c'"
					local right = "`l'"
					
					local lab:label `left' `right'
					local lab = ustrregexra("`lab'", " ", "_")
					local nlen : strlen local lab
					local rownamesmaxlen = max(`rownamesmaxlen', min(`nlen', 32)) //Check if there is a longer name
					local rownames = "`rownames' `left':`lab'" 
				}
			}
			else {	
				if `baselevel' == 1 {
					local basep = "`invfn'({`event':mu})"
					
					if "`link'" == "logit" {
						local baseodds = "exp({`event':mu})"
					}
					else if "`link'" == "log" {
						local baseodds = "exp(logit(exp({`event':mu})))"
					}
				}
				else {
					local basep = "`invfn'({`event':`baselevel'.`c'} + {`event':mu})"
					
					if "`link'" == "logit" {
						local baseodds = "exp({`event':`baselevel'.`c'} + {`event':mu})"
					}
					else if "`link'" == "log" {
						local baseodds = "exp(logit(exp({`event':`baselevel'.`c'} + {`event':mu})))"
					}
				}
				foreach l of local codelevels {
					if `l' != `baselevel' {
						
						local EstRDexpression = "`EstRDexpression' (`c'_`l':`invfn'({`event':`l'.`c'} + {`event':mu}) - `basep')"
						local EstRRexpression = "`EstRRexpression' (`c'_`l':`invfn'({`event':`l'.`c'} + {`event':mu})/`basep')"
						if "`link'" == "logit" {	
							local EstORexpression = "`EstORexpression' (`c'_`l':exp({`event':`l'.`c'} + {`event':mu})/`baseodds')"
						}
						else if "`link'" == "log" {
							local EstORexpression = "`EstORexpression' (`c'_`l':exp(invlogit(exp({`event':`l'.`c'} + {`event':mu})))/`baseodds')"
						}					
					}
					else {
						local EstRRexpression = "`EstRRexpression' (`c'_`l':`basep'/`basep')"
						local EstRDexpression = "`EstRDexpression' (`c'_`l':`basep' -`basep')"
						local EstORexpression = "`EstORexpression' (`c'_`l':`baseodds'/`baseodds')"
					}
					
					//Rowname
					local left = "`c'"
					local right = "`l'"
					
					local lab:label `left' `right'
					local lab = ustrregexra("`lab'", " ", "_")
					local nlen : strlen local lab
					local rownamesmaxlen = max(`rownamesmaxlen', min(`nlen', 32)) //Check if there is a longer name
					local rownames = "`rownames' `left':`lab'" 
				}
			}
		}
		
		//OR
		//eti
		if "$metapreg_bxfrom" != "" local EstORexpression : subinstr local EstORexpression "$metapreg_bxfrom" "$metapreg_bxto", all
		bayesstats summary `EstORexpression', clevel(`level') 
		mat `etimat' = r(summary)	
		
		//hpd
		bayesstats summary `EstORexpression', clevel(`level') hpd
		mat `hpdmat' = r(summary)	
		mat `hpdmat' = `hpdmat'[1..., 5..6]
		
		mat `ORoutmatrixi' = (`etimat', `hpdmat')

		local nrows = rowsof(`ORoutmatrixi')
		
		if "`muoff'" != "" & "`varx'" == "" { 
			local lab:label `c' 1
			local lab = ustrregexra("`lab'", " ", "_")
			local nlen : strlen local lab
			local rownamesmaxlen = max(`rownamesmaxlen', min(`nlen', 32)) //Check if there is a longer name
			local rownames = "`c':`lab' `rownames'" 
			
			mat `ORoutmatrixi' = ( 1, 0, 0, 1, 1, 1, 1, 1  \ `ORoutmatrixi') 
			mat colnames `ORoutmatrixi' = Mean SD MCSE Median eti_Lower eti_Upper hpd_Lower hpd_Upper
		} 
			
		if "`rr'`or'" == "" {
			*-------------------------RR
			//eti
			if "$metapreg_bxfrom" != "" local EstRRexpression : subinstr local EstRRexpression "$metapreg_bxfrom" "$metapreg_bxto", all
			bayesstats summary `EstRRexpression', clevel(`level')  
			mat `etimat' = r(summary)	
			
			//hpd
			bayesstats summary `EstRRexpression', clevel(`level') hpd 
			mat `hpdmat' = r(summary)	
			mat `hpdmat' = `hpdmat'[1..., 5..6]
			
			mat `RRoutmatrixi' = (`etimat', `hpdmat')
			
			*---------------------RD
			//eti
			if "$metapreg_bxfrom" != "" local EstRDexpression : subinstr local EstRDexpression "$metapreg_bxfrom" "$metapreg_bxto", all
			bayesstats summary `EstRDexpression', clevel(`level')  
			mat `etimat' = r(summary)	
			
			//hpd
			bayesstats summary `EstRDexpression', clevel(`level') hpd
			mat `hpdmat' = r(summary)
			mat `hpdmat' = `hpdmat'[1..., 5..6]
			
			mat `RDoutmatrixi' = (`etimat', `hpdmat')
		}
		else {
			mat `RDoutmatrixi' = J(`nlevels', 8, .)
			mat colnames `RDoutmatrixi' = Mean SD MCSE Median eti_Lower eti_Upper hpd_Lower hpd_Upper
			
			if "`rr'" != "" {
				mat `RRoutmatrixi' = J(`nlevels', 8, .)
				mat colnames `RRoutmatrixi' = Mean SD MCSE Median eti_Lower eti_Upper hpd_Lower hpd_Upper
			}
			
			if "`or'" != "" {
				mat `ORoutmatrixi' = J(`nlevels', 8, .)
				mat colnames `ORoutmatrixi' = Mean SD MCSE Median eti_Lower eti_Upper hpd_Lower hpd_Upper
			}
		}
		
		mat rownames `ORoutmatrixi' = `rownames'
		mat rownames `RRoutmatrixi' = `rownames'
		mat rownames `RDoutmatrixi' = `rownames'
		
		mat colnames `RRoutmatrixi' = Mean SD MCSE Median eti_Lower eti_Upper hpd_Lower hpd_Upper
		mat colnames `RDoutmatrixi' = Mean SD MCSE Median eti_Lower eti_Upper hpd_Lower hpd_Upper
		mat colnames `ORoutmatrixi' = Mean SD MCSE Median eti_Lower eti_Upper hpd_Lower hpd_Upper
		
		//Stack the matrices
		local ++runs
		if `runs' == 1 {
			mat `ORoutmatrix' = `ORoutmatrixi'
			mat `RRoutmatrix' = `RRoutmatrixi'
			mat `RDoutmatrix' = `RDoutmatrixi'
		}
		else {
			mat `ORoutmatrix' = `ORoutmatrix' \ `ORoutmatrixi'
			mat `RRoutmatrix' = `RRoutmatrix' \ `RRoutmatrixi'
			mat `RDoutmatrix' = `RDoutmatrix' \`RDoutmatrixi'
		}
	}
	
	return matrix rroutmatrix = `RRoutmatrix'
	return matrix rdoutmatrix = `RDoutmatrix'
	return matrix oroutmatrix = `ORoutmatrix'

end	

/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS: BAYESESTR +++++++++++++++++++++++++
							Estimate RR after modelling
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
	cap program drop bayesestr
	program define bayesestr, rclass
		syntax, event(varname)[ regexpression(string) catreg(varlist) typevarx(string) varx(varname) comparator(varname) scimethod(string) ///
			level(integer 95) mpair mcbnetwork pcbnetwork abnetwork general comparative stratify power(integer 0) by(varname) sid(varname)   ///
			baselevel(integer 1)  interaction link(string) model(string) cov(string) contreg(varlist)]
				
		if "`comparative'`mcbnetwork'`pcbnetwork'`mpair'" != "" {
			local idpairconcat "#`varx'"
		}
		
		if strpos("`regexpression'", "`sid'") != 0 | "`cov'" == "freeint" {
			local mu "muoff"
		}
		
		if "`mcbnetwork'`pcbnetwork'" != "" {
			tokenize `regexpression'
			if "`interaction'" != "" {
				tokenize `2', parse(".")
			 }
			 else {
				tokenize `3', parse(".")
			 }
			local index "`3'"
			if "`by'" ! = "`index'" {
				local catreg = "`3' `catreg'"
			}
			local stratify //nullify
		}
		
		local confounders "`catreg'"
		
		tempname RRoutmatrix RDoutmatrix ORoutmatrix row ///
				outmatrixr overallRR overallRD overallOR  bymatRR bymatRD bymatOR ///
				compmatRR compmatRD compmatOR  ///
				catregmatRD catregmatRR catregmatOR  ///
				exactlorout exactorout exactlorouti exactorouti exactrrouti ///
				coefor coeflor lorci bymatRD
				 		
		local nrowsout 0
		local nrowsnl 0
		local nby 0
		local ncomp 0
		local ncatreg 0
		
		if ("`by'" != "") & ("`typevarx'" == "i") & ("`stratify'" == "") & ("`mcbnetwork'" == "")  {		
			bayesestrcore, event(`event') varx(`varx')  confounders(`by')  scimethod(`scimethod') link(`link') `mu' baselevel(`baselevel')
			
			matrix `bymatRD' = r(rdoutmatrix)
			matrix `bymatRR' = r(rroutmatrix)
			matrix `bymatOR' = r(oroutmatrix)
			local nby = rowsof(`bymatRR')
			
			mat `RRoutmatrix' = `bymatRR'
			mat `RDoutmatrix' = `bymatRD'
			mat `ORoutmatrix' = `bymatOR'
			
			local nrowsout = rowsof(`RRoutmatrix')
		}
		
		if ("`by'" != "`comparator'") & ("`comparator'" != ""){
			*qui label list `comparator'
			*local nc = r(max)
			
			qui levelsof `comparator'
			local nc : word count `r(levels)'
			
			if (`nc' > 1) {	
		
				bayesestrcore, event(`event')  varx(`varx') confounders(`comparator')  scimethod(`scimethod') link(`link') `mu' baselevel(`baselevel')
				
				matrix `compmatRR' = r(rroutmatrix)
				matrix `compmatRD' = r(rdoutmatrix)
				matrix `compmatOR' = r(oroutmatrix)
				
				local ncomp = rowsof(`compmatRR')
				
				if `nrowsout' > 0 {
					matrix `RRoutmatrix' = `RRoutmatrix' \ `compmatRR'
					matrix `RDoutmatrix' = `RDoutmatrix' \ `compmatRD'
					matrix `ORoutmatrix' = `ORoutmatrix' \ `compmatOR'
				}
				else {
					matrix `RRoutmatrix' = `compmatRR'	
					matrix `RDoutmatrix' = `compmatRD'
					matrix `ORoutmatrix' = `compmatOR'
				}
				local nrowsout = rowsof(`RRoutmatrix')
			}
		}		
			
		if "`catreg'" != "" {			
			if "`mcbnetwork'`pcbnetwork'`comparative'" != "" { 
				bayesestrcore, event(`event') varx(`varx') confounders(`catreg') baselevel(`baselevel') scimethod(`scimethod') link(`link') `interaction' `mu' 
			}
			else {
				bayesestrcore, event(`event') confounders(`catreg') baselevel(`baselevel')  scimethod(`scimethod') link(`link') `mu'
			}
			
			matrix `catregmatRR' = r(rroutmatrix)
			matrix `catregmatRD' = r(rdoutmatrix)
			matrix `catregmatOR' = r(oroutmatrix)
			
			local ncatreg = rowsof(`catregmatRR')

			if `nrowsout' > 0 {
				matrix `RRoutmatrix' = `RRoutmatrix' \ `catregmatRR'
				matrix `RDoutmatrix' = `RDoutmatrix' \ `catregmatRD'
				matrix `ORoutmatrix' = `ORoutmatrix' \ `catregmatOR'
			}
			else {
				matrix `RRoutmatrix' = `catregmatRR'
				matrix `RDoutmatrix' = `catregmatRD'
				matrix `ORoutmatrix' = `catregmatOR'
			}
			
			local nrowsout = rowsof(`RRoutmatrix')
		}
		
		//at(), general design: RD, RR, OR of each at() value against the first (reference row RR/OR 1, RD 0), on top.
		//Proportions averaged over the categorical patterns (as the at() rows of the summaries); the OR from the
		//pattern-averaged log-odds (logit link: exp(slope x difference), as the frequentist conditional OR)
		if "$metapreg_atcontrast" != "" & "`comparative'`mcbnetwork'`pcbnetwork'`mpair'`abnetwork'" == "" & "`mu'" == "" {
			tempname atRR atRD atOR atet athp
			bayes_atexpr, event(`event') catreg(`catreg') contreg(`contreg') baselevel(`baselevel') link(`link') `interaction'
			forvalues c = 1(1)$metapreg_atn {
				local atp`c' "`r(p`c')'"
				local atl`c' "`r(lo`c')'"
			}
			local exprr
			local exprd
			local expor
			forvalues c = 2(1)$metapreg_atn {
				local pc "`atp`c''"
				local lc "`atl`c''"
				local exprr "`exprr' (rr`c':`pc'/`atp1')"
				local exprd "`exprd' (rd`c':`pc' - `atp1')"
				if "`link'" == "log" local expor "`expor' (or`c':(`pc'/(1 - `pc'))/(`atp1'/(1 - `atp1')))"
				else local expor "`expor' (or`c':exp(`lc' - `atl1'))"
			}
			local atrn
			forvalues c = 1(1)$metapreg_atn {
				local atrn "`atrn' _:${metapreg_atname`c'}"
			}
			foreach m in RR RD OR {
				local e = lower("`m'")
				if "$metapreg_bxfrom" != "" local exp`e' : subinstr local exp`e' "$metapreg_bxfrom" "$metapreg_bxto", all
				qui bayesstats summary `exp`e'', clevel(`level')
				mat `atet' = r(summary)
				qui bayesstats summary `exp`e'', clevel(`level') hpd
				mat `athp' = r(summary)
				mat `athp' = `athp'[1..., 5..6]
				if "`m'" == "RD" mat `at`m'' = (0, 0, 0, 0, 0, 0, 0, 0) \ (`atet', `athp')
				else mat `at`m'' = (1, 0, 0, 1, 1, 1, 1, 1) \ (`atet', `athp')
				mat rownames `at`m'' = `atrn'
				mat colnames `at`m'' = Mean SD MCSE Median eti_Lower eti_Upper hpd_Lower hpd_Upper
				if `nrowsout' > 0 mat ``m'outmatrix' = `at`m'' \ ``m'outmatrix'
				else mat ``m'outmatrix' = `at`m''
			}
			local nrowsout = rowsof(`RRoutmatrix')
		}
		
		//Overall when no confounders
		if ("`comparative'`mcbnetwork'`pcbnetwork'`mpair'" != "")  & "`catreg'" == "" {
						
			bayesestrcore, event(`event') confounders(`varx') baselevel(`baselevel') scimethod(`scimethod') link(`link') `mu'
			
			mat `overallRR' = r(rroutmatrix)
			mat `overallRD' = r(rdoutmatrix)
			mat `overallOR' = r(oroutmatrix)
			
			mat `overallRR' = `overallRR'[2, 1...]  //The first row is rendundant
			mat `overallRD' = `overallRD'[2, 1...]
			mat `overallOR' = `overallOR'[2, 1...]
						
			mat rownames `overallRR' = :Overall
			mat rownames `overallRD' = :Overall
			mat rownames `overallOR' = :Overall
			
			if `nrowsout' > 0 {
				matrix `RRoutmatrix' = `RRoutmatrix' \ `overallRR'
				matrix `RDoutmatrix' = `RDoutmatrix' \ `overallRD'
				matrix `ORoutmatrix' = `ORoutmatrix' \ `overallOR'
			}
			else {
				matrix `RRoutmatrix' = `overallRR'
				matrix `RDoutmatrix' = `overallRD'
				matrix `ORoutmatrix' = `overallOR'
			}
			local nrowsout = rowsof(`RRoutmatrix')
		}
		
		local inltest = "no"
		
		return local inltest = "`inltest'"
		return matrix rroutmatrix = `RRoutmatrix'
		return matrix rdoutmatrix = `RDoutmatrix'
		return matrix oroutmatrix = `ORoutmatrix'
	end	

/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS: FREQESTRCORE +++++++++++++++++++++++++
							Obtain the RR after modelling
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
cap program drop freqestrcore
program define freqestrcore, rclass

syntax, estimates(string) [marginlist(string) scimethod(string) varx(varname) by(varname) confounders(varlist) level(integer 95) ///
	baselevel(integer 1) link(string) model(string) total(varname)]
		
	tempname lRRcoef lRRV RRoutmatrix RDcoef RDV  RDoutmatrix nltestRR nltestRD lORcoef lORV ORoutmatrix nltestOR 
	

	//Expression for logodds prediction
	if "`link'" == "cloglog" {
		local expression "expression(logit(invcloglog(predict(xb))))"  //logit
		local expressionp "expression(invcloglog(predict(xb)))"  //p
	}
	else if "`link'" == "loglog" {
		if "`model'" == "crbetabin" {
			local expression "expression(-logit(exp(-exp(-(predict(xb))))))"  //logit
			local expressionp "expression(exp(-exp(-(predict(xb)))))"  //p
		}
		else {
			local expression "expression(logit(1-invcloglog(predict(xb))))"  //logit
			local expressionp "expression(1-invcloglog(predict(xb)))"  //p
		}
	}
	else if "`link'" == "log" {
		local expression "expression(logit(predict(ir)))"
	}
	else {
		local expression "expression(predict(xb))"     //logit
		local expressionp "expression(invlogit(predict(xb)))"  //p
	}
	if "`model'" == "cbbetabin" {
		local expression "expression(xb() - _b[_cons]) at(mu==1)"
	}
	
	//Get the codes of varx
	if "`varx'" != "" {
		qui levelsof `varx', local(varxcodes)
		
		local first : word 1 of `varxcodes'
		local second : word 2 of `varxcodes'
		
		if "`first'" == "`baselevel'" {
			local varxgrp1 "`first'"
			local varxgrp2 "`second'"
		}
		else {
			local varxgrp1 "`second'"
			local varxgrp2 "`first'"
		}
	}
		
	qui {
		//Approximate sampling distribution critical value
		estimates restore `estimates'
		if "`model'" == "random" {
			local df = e(N) -  e(k_f) - e(k_r)
		}
		else {
			local df = e(N) -  e(k)
		}	
		local predcmd = e(predict)
		
		if "`predcmd'" == "mepoisson_p" {
				local expression "expression(logit(exp(predict(xb))/`total'))"
		}
					
		local crittvalue invttail(`df', `=(100-`level')/200')
		local critzvalue -invnorm((100-`level')/200)
		
		local EstRRlnexpression //log RR
		local EstORlnexpression //log OR
		local EstRDexpression // RD
		
		foreach c of local confounders {	
			*qui label list `c'
			*local nlevels = r(max)
			
			qui levelsof `c', local(codelevels)
			local nlevels : word count `r(levels)'
					
			local test_`c'
			
			if "`varx'" != "" {
				foreach l of local codelevels {
					if `l' == 1 {
						local test_`c' = "_b[`c'_`l']"
					}
					else {
						local test_`c' = "_b[`c'_`l'] = `test_`c''"
					}
					local EstRDexpression = "`EstRDexpression' (`c'_`l': (_b[`l'.`c'#`varxgrp2'.`varx']) - (_b[`l'.`c'#`varxgrp1'.`varx']))"
					local EstRRlnexpression = "`EstRRlnexpression' (`c'_`l': ln(invlogit(_b[`l'.`c'#`varxgrp2'.`varx'])) - ln(invlogit(_b[`l'.`c'#`varxgrp1'.`varx'])))"
					local EstORlnexpression = "`EstORlnexpression' (`c'_`l': _b[`l'.`c'#`varxgrp2'.`varx'] - _b[`l'.`c'#`varxgrp1'.`varx'])"
				}
			}
			else {					
				local test_`c' = "_b[`c'_`baselevel']"
				local init 1
				
				foreach l of local codelevels {
					if `l' != `baselevel' {
						local test_`c' = "_b[`c'_`l'] = `test_`c''"
					}
					local EstRDexpression = "`EstRDexpression' (`c'_`l': (_b[`l'.`c']) - (_b[`baselevel'.`c']))"
					local EstRRlnexpression = "`EstRRlnexpression' (`c'_`l': ln(invlogit(_b[`l'.`c'])) - ln(invlogit(_b[`baselevel'.`c'])))"
					local EstORlnexpression = "`EstORlnexpression' (`c'_`l': _b[`l'.`c'] - _b[`baselevel'.`c'])"	
				}
			}
		}
		
		//RD
		estimates restore `estimates'
		margins `marginlist' $metapreg_mwt, `expressionp' over(`by') post level(`level') noestimcheck //work at p level
		nlcom `EstRDexpression', post level(`level')
		mat `RDcoef' = e(b)
		mat `RDV' = e(V)
		mat `RDV' = vecdiag(`RDV')	
		local ncols = colsof(`RDcoef') //length of the vector
		local rnames :colnames `RDcoef'
		
			
		local i = 1

		foreach c of local confounders {
			
			qui levelsof `c'
			local nlevels : word count `r(levels)'
			
			if (`nlevels' > 2 & "`varx'" == "") | (`nlevels' > 1 & "`varx'" != "" ){
				qui testnl (`test_`c'')
				local testnl_`c'_chi2 = r(chi2)				
				local testnl_`c'_df = r(df)
				local testnl_`c'_p = r(p)

				if `i'==1 {
					mat `nltestRD' =  [`testnl_`c'_chi2', `testnl_`c'_df', `testnl_`c'_p']
				}
				else {
					mat `nltestRD' = `nltestRD' \ [`testnl_`c'_chi2', `testnl_`c'_df', `testnl_`c'_p']
				}
				 
				local ++i
			}
		}
		
		
		//RR
		estimates restore `estimates'
		margins `marginlist' $metapreg_mwt, `expression' over(`by') post level(`level') noestimcheck //work at logit level
		nlcom `EstRRlnexpression', post level(`level')
		mat `lRRcoef' = e(b)
		mat `lRRV' = e(V)
		mat `lRRV' = vecdiag(`lRRV')	
		local ncols = colsof(`lRRcoef') //length of the vector
		local rnames :colnames `lRRcoef'

		local rowtestnl			
		local i = 1

		foreach c of local confounders {			
			qui levelsof `c'
			local nlevels : word count `r(levels)'
			
			if (`nlevels' > 2 & "`varx'" == "") | (`nlevels' > 1 & "`varx'" != "" ){
				qui testnl (`test_`c'')
				local testnl_`c'_chi2 = r(chi2)				
				local testnl_`c'_df = r(df)
				local testnl_`c'_p = r(p)

				if `i'==1 {
					mat `nltestRR' =  [`testnl_`c'_chi2', `testnl_`c'_df', `testnl_`c'_p']
				}
				else {
					mat `nltestRR' = `nltestRR' \ [`testnl_`c'_chi2', `testnl_`c'_df', `testnl_`c'_p']
				}
				 
				local ++i
				local rowtestnl = "`rowtestnl' `c' "
			}
		}
		
		//OR
		estimates restore `estimates'
		margins `marginlist' $metapreg_mwt, `expression' over(`by') post level(`level') noestimcheck  //work at logit level
		nlcom `EstORlnexpression', post level(`level')
		mat `lORcoef' = e(b)
		mat `lORV' = e(V)
		mat `lORV' = vecdiag(`lORV')	
		local ncols = colsof(`lORcoef') //length of the vector
		local rnames :colnames `lORcoef'
					
		local i = 1
		foreach c of local confounders {
			*qui label list `c'
			*local nlevels = r(max)
			
			qui levelsof `c'
			local nlevels : word count `r(levels)'
			
			if (`nlevels' > 2 & "`varx'" == "") | (`nlevels' > 1 & "`varx'" != "" ){
				testnl (`test_`c'')
				local testnl_`c'_chi2 = r(chi2)				
				local testnl_`c'_df = r(df)
				local testnl_`c'_p = r(p)

				if `i'==1 {
					mat `nltestOR' =  [`testnl_`c'_chi2', `testnl_`c'_df', `testnl_`c'_p']
				}
				else {
					mat `nltestOR' = `nltestOR' \ [`testnl_`c'_chi2', `testnl_`c'_df', `testnl_`c'_p']
				}
				local ++i
			}
		}
	}
	
	mat `RDoutmatrix' = J(`ncols', 9, .)
	mat `RRoutmatrix' = J(`ncols', 9, .)
	mat `ORoutmatrix' = J(`ncols', 9, .)
	
	*mat `tstats' = J(`ncols', 3, .)
	
	forvalues r = 1(1)`ncols' {
		mat `RDoutmatrix'[`r', 1] = (`RDcoef'[1,`r']) /*Estimate*/
		mat `RDoutmatrix'[`r', 2] = sqrt(`RDV'[1, `r']) /*se */
		mat `RDoutmatrix'[`r', 3] = `RDcoef'[1,`r']/sqrt(`RDV'[1, `r']) /*Z */
		
		mat `RRoutmatrix'[`r', 1] = exp(`lRRcoef'[1,`r']) /*Estimate*/
		mat `RRoutmatrix'[`r', 2] = sqrt(`lRRV'[1, `r']) /*se in log scale, power 1*/
		mat `RRoutmatrix'[`r', 3] = `lRRcoef'[1,`r']/sqrt(`lRRV'[1, `r']) /*Z in log scale*/
		
		mat `ORoutmatrix'[`r', 1] = exp(`lORcoef'[1,`r']) /*Estimate*/
		mat `ORoutmatrix'[`r', 2] = sqrt(`lORV'[1, `r']) /*se in log scale, power 1*/
		mat `ORoutmatrix'[`r', 3] = `lORcoef'[1,`r']/sqrt(`lORV'[1, `r']) /*Z in log scale*/
		
		mat `RDoutmatrix'[`r', 4] =  normprob(-abs(`RDoutmatrix'[`r', 3]))*2  /*z p-value*/
		mat `RRoutmatrix'[`r', 4] =  normprob(-abs(`RRoutmatrix'[`r', 3]))*2  /*z p-value*/
		mat `ORoutmatrix'[`r', 4] =  normprob(-abs(`ORoutmatrix'[`r', 3]))*2  /*z p-value*/
		
		//z
		mat `RDoutmatrix'[`r', 5] = (`RDcoef'[1, `r'] - `critzvalue' * sqrt(`RDV'[1, `r'])) /*lower*/
		mat `RDoutmatrix'[`r', 6] = (`RDcoef'[1, `r'] + `critzvalue' * sqrt(`RDV'[1, `r'])) /*upper*/
		
		mat `RRoutmatrix'[`r', 5] = exp(`lRRcoef'[1, `r'] - `critzvalue' * sqrt(`lRRV'[1, `r'])) /*lower*/
		mat `RRoutmatrix'[`r', 6] = exp(`lRRcoef'[1, `r'] + `critzvalue' * sqrt(`lRRV'[1, `r'])) /*upper*/
		
		mat `ORoutmatrix'[`r', 5] = exp(`lORcoef'[1, `r'] - `critzvalue' * sqrt(`lORV'[1, `r'])) /*lower*/
		mat `ORoutmatrix'[`r', 6] = exp(`lORcoef'[1, `r'] + `critzvalue' * sqrt(`lORV'[1, `r'])) /*upper*/
		
		//t
		mat `RDoutmatrix'[`r', 7] = ttail(`df', abs(`RDoutmatrix'[`r', 3]))*2   /*t p-value*/
		mat `RRoutmatrix'[`r', 7] = ttail(`df', abs(`RRoutmatrix'[`r', 3]))*2   /*t p-value*/
		mat `ORoutmatrix'[`r', 7] = ttail(`df', abs(`ORoutmatrix'[`r', 3]))*2   /*t p-value*/
			
		mat `RDoutmatrix'[`r', 8] = (`RDcoef'[1, `r'] - `crittvalue' * sqrt(`RDV'[1, `r'])) /*lower*/
		mat `RDoutmatrix'[`r', 9] = (`RDcoef'[1, `r'] + `crittvalue' * sqrt(`RDV'[1, `r'])) /*upper*/
		
		mat `RRoutmatrix'[`r', 8] = exp(`lRRcoef'[1, `r'] - `crittvalue' * sqrt(`lRRV'[1, `r'])) /*lower*/
		mat `RRoutmatrix'[`r', 9] = exp(`lRRcoef'[1, `r'] + `crittvalue' * sqrt(`lRRV'[1, `r'])) /*upper*/
		
		mat `ORoutmatrix'[`r', 8] = exp(`lORcoef'[1, `r'] - `crittvalue' * sqrt(`lORV'[1, `r'])) /*lower*/
		mat `ORoutmatrix'[`r', 9] = exp(`lORcoef'[1, `r'] + `crittvalue' * sqrt(`lORV'[1, `r'])) /*upper*/
	}
	
	local rownames = ""
	local rownamesmaxlen = 10 /*Default*/
	
	local nrows = rowsof(`RRoutmatrix')
	forvalues r = 1(1)`nrows' {
		local rname`r':word `r' of `rnames'
		tokenize `rname`r'', parse("_")					
		local left = "`1'"
		local right = "`3'"
		if "`3'" != "" {
			local lab:label `left' `right'
			local lab = ustrregexra("`lab'", " ", "_")
			local nlen : strlen local lab
			local rownamesmaxlen = max(`rownamesmaxlen', min(`nlen', 32)) //Check if there is a longer name
			local rownames = "`rownames' `left':`lab'" 
		}
	}
	mat rownames `RDoutmatrix' = `rownames'
	mat rownames `RRoutmatrix' = `rownames'
	mat rownames `ORoutmatrix' = `rownames'
	
	if `i' > 1 {
		mat rownames `nltestRD' = `rowtestnl'
		mat rownames `nltestRR' = `rowtestnl'
		mat rownames `nltestOR' = `rowtestnl'
		
		return matrix nltestRD = `nltestRD'
		return matrix nltestRR = `nltestRR'	
		return matrix nltestOR = `nltestOR'
	}
	return local i = "`i'"
	
	return matrix rdoutmatrix = `RDoutmatrix'
	return matrix rroutmatrix = `RRoutmatrix'
	return matrix oroutmatrix = `ORoutmatrix'

end	
/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS: FREQESTR +++++++++++++++++++++++++
							Estimate RR after modelling
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
	cap program drop freqestr
	program define freqestr, rclass

		syntax, estimates(string) studyid(varname) [event(varname) total(varname) catreg(varlist) typevarx(string) varx(varname) comparator(varname) scimethod(string) ///
			level(integer 95) DP(integer 2) mpair mcbnetwork pcbnetwork abnetwork general comparative aliasdesign(string) stratify power(integer 0) by(varname) ///
			regexpression(string) baselevel(integer 1)  interaction link(string) model(string) inference(string) cov(string)]
		
		//Expression for logodds prediction		
		if "`link'" == "cloglog" {
			local expression "expression(logit(invcloglog(predict(xb))))"  //logit
			local expressionrd "expression(invcloglog(predict(xb)))"  //p
		}
		else if "`link'" == "loglog" {
			if "`model'" == "crbetabin" {
				local expression "expression(logit(exp(-exp(-(predict(xb))))))"  //logit
				local expressionrd "expression(exp(-exp(-(predict(xb)))))"  //p
			}
			else {
				local expression "expression(logit(1-invcloglog(predict(xb))))"  //logit
				local expressionrd "expression(1-invcloglog(predict(xb)))"  //p
			}
		}
		else if "`link'" == "log" {
			local expression "expression(logit(predict(ir)))"  //logit
			local expressionrd "expression(predict(ir))"  //p
		}
		else {
			local expression "expression(predict(xb))"  //logit
			local expressionrd "expression(invlogit(predict(xb)))"  //p
		}
		
		if "`model'" == "cbbetabin" {
			local expression "expression(xb() - _b[_cons]) at(mu==1)"  //logit
		}
		
		local invfn "invlogit"
		//Approximate sampling distribution critical value
		
		estimates restore `estimates'
		local df = cond("`model'" == "random", e(N) - e(k_f) - e(k_r), e(N) - e(k))  //08.12.2026: e(k) also counts base levels and variances (df <= 0 with 3 studies)
		local crittvalue invttail(`df', `=(100-`level')/200')
		local critzvalue -invnorm((100-`level')/200)
		
		if "`comparative'`mcbnetwork'`pcbnetwork'`mpair'" != "" {
			local idpairconcat "#`varx'"
		}
		
		if "`mcbnetwork'`pcbnetwork'" != "" {
			tokenize `regexpression'
			if "`interaction'" != "" {
				tokenize `2', parse(".")
			 }
			 else {
				tokenize `3', parse(".")
			 }
			local index "`3'"
			if "`by'" ! = "`index'" {
				local catreg = "`3' `catreg'"
			}
			local stratify //nullify
		}
		//CI option
		if "`scimethod'"== "t" {
			local statistic "t"
		}
		else {
			local statistic "z"
		}
		
		if "`aliasdesign'" == "comparative" {
			gettoken varx catreg:catreg
		}
		
		local confounders "`catreg'"
		local marginlist
		while "`catreg'" != "" {
			tokenize `catreg'
			local first "`1'"
			macro shift 
			local catreg `*'
			if "`first'" != "`studyid'" {
				local marginlist = `"`marginlist' `first'`idpairconcat'"'
			}
		}
		
		tempname lRRcoef lRRV RRoutmatrix lORcoef lORV ORoutmatrix row ///
				outmatrixr overallRR overallRD overallOR  nltestRR nltestRD nltestOR rowtestnl testmat2print bymatRR bymatOR ///
				bynltestRR bynltestRD bynltestOR compmatRR compmatRD compmatOR compnltestRR ///
				compnltestOR catregmatRR catregmatRD catregmatOR catregnltestRR catregnltestRD catregnltestOR varxcoef ///
				exactlorout exactorout exactlorouti exactorouti exactrrouti ///
				coefor coeflor lorci RDcoef RDV RDoutmatrix bymatRD bynltestRD ///
				compmatRD compnltestRD catregmatRD catregnltestRD
				 		
		local nrowsout 0
		local nrowsnl 0
		local nby 0
		local ncomp 0
		local ncatreg 0
		
		//not mcbnetwork
		if "`by'" != "" & "`typevarx'" == "i" & "`stratify'" == "" & ("`comparator'" == ""){		
			freqestrcore, marginlist(`varx') varx(`varx') by(`by') confounders(`by')  estimates(`estimates') scimethod(`scimethod') link(`link') model(`model') total(`total')
			
			matrix `bymatRD' = r(rdoutmatrix)
			matrix `bymatRR' = r(rroutmatrix)
			matrix `bymatOR' = r(oroutmatrix)
			
			local nby = rowsof(`bymatRR')
			local iby = r(i)
			if `iby' > 1 {
				matrix `bynltestRD' = r(nltestRD)
				matrix `bynltestRR' = r(nltestRR)
				matrix `bynltestOR' = r(nltestOR)
				matrix `nltestRR' = `bynltestRR'
				matrix `nltestRD' = `bynltestRD'
				matrix `nltestOR' = `bynltestOR'
				local nrowsnl = rowsof(`nltestRR')
			}
			
			mat `RDoutmatrix' = `bymatRD'
			mat `RRoutmatrix' = `bymatRR'
			mat `ORoutmatrix' = `bymatOR'
			local nrowsout = rowsof(`RRoutmatrix')
		}
		
		//for mcbnetwork
		if ("`by'" != "`comparator'") & ("`comparator'" != ""){			
			qui levelsof `comparator'
			local nc : word count `r(levels)'
			
			if (`nc' > 1) {	
		 
				freqestrcore, marginlist(`varx') varx(`varx') by(`comparator') confounders(`comparator') estimates(`estimates') scimethod(`scimethod') link(`link') model(`model') total(`total')
				
				matrix `compmatRD' = r(rdoutmatrix)
				matrix `compmatRR' = r(rroutmatrix)
				matrix `compmatOR' = r(oroutmatrix)
				
				local ncomp = rowsof(`compmatRR')
				local icomp = r(i)
				if `icomp' > 1 {
					matrix `compnltestRR' = r(nltestRR)
					matrix `compnltestRD' = r(nltestRD)
					matrix `compnltestOR' = r(nltestOR)
					
					if `nrowsnl' > 0 {
						matrix `nltestRR' = `nltestRR' \ `compnltestRR'
						matrix `nltestRD' = `nltestRD' \ `compnltestRD'
						matrix `nltestOR' = `nltestOR' \ `compnltestOR'
					}
					else {
						matrix `nltestRR' = `compnltestRR'
						matrix `nltestRD' = `compnltestRD'
						matrix `nltestOR' = `compnltestOR'
					}
					local nrowsnl = rowsof(`nltestRR')
				}
				
				if `nrowsout' > 0 {
					matrix `RDoutmatrix' = `RDoutmatrix' \ `compmatRD'
					matrix `RRoutmatrix' = `RRoutmatrix' \ `compmatRR'
					matrix `ORoutmatrix' = `ORoutmatrix' \ `compmatOR'
				}
				else {
					matrix `RDoutmatrix' = `compmatRD'	
					matrix `RRoutmatrix' = `compmatRR'
					matrix `ORoutmatrix' = `compmatOR'
				}
				local nrowsout = rowsof(`RRoutmatrix')
			}
		}	
			
			
		if "`marginlist'" != "" & "`aliasdesign'" == "" {
			
			if "`comparative'`mcbnetwork'`pcbnetwork'`mpair'" != "" { 
				freqestrcore, marginlist(`marginlist') varx(`varx') confounders(`confounders') baselevel(`baselevel') estimates(`estimates') scimethod(`scimethod') link(`link') model(`model') total(`total')
			}
			else {
				freqestrcore, marginlist(`marginlist') confounders(`confounders') baselevel(`baselevel') estimates(`estimates') scimethod(`scimethod') link(`link') model(`model') total(`total')
			}
			
			matrix `catregmatRD' = r(rdoutmatrix)
			matrix `catregmatRR' = r(rroutmatrix)
			matrix `catregmatOR' = r(oroutmatrix)
			
			local ncatreg = rowsof(`catregmatRR')
			local icatreg = r(i)
			if `icatreg' > 1 {
				matrix `catregnltestRD' = r(nltestRD)
				matrix `catregnltestRR' = r(nltestRR)
				matrix `catregnltestOR' = r(nltestOR)
				
				if `nrowsnl' > 0 {
					matrix `nltestRD' = `nltestRD' \ `catregnltestRD'
					matrix `nltestRR' = `nltestRR' \ `catregnltestRR'
					matrix `nltestOR' = `nltestOR' \ `catregnltestOR'
				}
				else {
					matrix `nltestRD' = `catregnltestRD'
					matrix `nltestRR' = `catregnltestRR'
					matrix `nltestOR' = `catregnltestOR'					
				}
				local nrowsnl = rowsof(`nltestRR')
			}
			if `nrowsout' > 0 {
				matrix `RDoutmatrix' = `RDoutmatrix' \ `catregmatRD'
				matrix `RRoutmatrix' = `RRoutmatrix' \ `catregmatRR'
				matrix `ORoutmatrix' = `ORoutmatrix' \ `catregmatOR'
			}
			else {
				matrix `RRoutmatrix' = `catregmatRR'
				matrix `RDoutmatrix' = `catregmatRD'
				matrix `ORoutmatrix' = `catregmatOR'
			}
			
			local nrowsout = rowsof(`RRoutmatrix')
		}

		//at(), general design: RD, RR and OR of each at() value against the first (the reference, as a base level);
		//rows on top (continuous covariates first), named as the at() rows of the conditional summaries
		if "$metapreg_atcontrast" != "" & "`comparative'`mcbnetwork'`pcbnetwork'`aliasdesign'`mpair'`abnetwork'" == "" {
			tempname atRR atRD atOR atb atV
			local atall
			forvalues c = 1(1)$metapreg_atn {
				at_spec, c(`c')
				local atall `"`atall' at(`r(spec)')"'
			}
			local atrn
			estimates restore `estimates'
			qui margins $metapreg_mwt, `expression' `atall' post level(`level') noestimcheck
			//coefficient names of the at() predictions (1bn._at, 2._at, ...)
			local cn : colnames e(b)
			local c1 : word 1 of `cn'
			local nlrr
			local nlrd
			forvalues c = 2(1)$metapreg_atn {
				local cc : word `c' of `cn'
				local nlrr "`nlrr' (lrr`c': ln(`invfn'(_b[`cc'])) - ln(`invfn'(_b[`c1']))) (lor`c': _b[`cc'] - _b[`c1'])"
				local nlrd "`nlrd' (rd`c': _b[`cc'] - _b[`c1'])"
			}
			qui nlcom `nlrr', post
			mat `atb' = e(b)
			mat `atV' = e(V)
			estimates restore `estimates'
			qui margins $metapreg_mwt, `expressionrd' `atall' post level(`level') noestimcheck
			qui nlcom `nlrd', post
			tempname atbd atVd
			mat `atbd' = e(b)
			mat `atVd' = e(V)
			//reference row
			mat `atRR' = (1, 0, ., ., 1, 1, ., 1, 1)
			mat `atOR' = (1, 0, ., ., 1, 1, ., 1, 1)
			mat `atRD' = (0, 0, ., ., 0, 0, ., 0, 0)
			local atrn "_:${metapreg_atname1}"
			forvalues c = 2(1)$metapreg_atn {
				local j = 2*(`c' - 2)
				foreach m in RR OR {
					local k = `j' + cond("`m'" == "RR", 1, 2)
					local est = `atb'[1, `k']
					local se = sqrt(`atV'[`k', `k'])
					local zs = `est'/`se'
					mat `at`m'' = `at`m'' \ (exp(`est'), `se', `zs', normprob(-abs(`zs'))*2, exp(`est' - `critzvalue'*`se'), exp(`est' + `critzvalue'*`se'), ttail(`df', abs(`zs'))*2, exp(`est' - `crittvalue'*`se'), exp(`est' + `crittvalue'*`se'))
				}
				local k = `c' - 1
				local est = `atbd'[1, `k']
				local se = sqrt(`atVd'[`k', `k'])
				local zs = `est'/`se'
				mat `atRD' = `atRD' \ (`est', `se', `zs', normprob(-abs(`zs'))*2, `est' - `critzvalue'*`se', `est' + `critzvalue'*`se', ttail(`df', abs(`zs'))*2, `est' - `crittvalue'*`se', `est' + `crittvalue'*`se')
				local atrn "`atrn' _:${metapreg_atname`c'}"
			}
			foreach m in RR RD OR {
				mat rownames `at`m'' = `atrn'
				if `nrowsout' > 0 mat ``m'outmatrix' = `at`m'' \ ``m'outmatrix'
				else mat ``m'outmatrix' = `at`m''
			}
			local nrowsout = rowsof(`RRoutmatrix')
		}
		
		if ("`comparative'`mcbnetwork'`pcbnetwork'`aliasdesign'`mpair'" != "") {			
			mat `overallRR' = J(1, 9, .)
			mat `overallRD' = J(1, 9, .)
			mat `overallOR' = J(1, 9, .)			
		
			//RR and OR
			estimates restore `estimates'
			local df = cond("`model'" == "random", e(N) - e(k_f) - e(k_r), e(N) - e(k))  //08.12.2026: e(k) also counts base levels and variances (df <= 0 with 3 studies)
			local predcmd = e(predict)
			
			if "`predcmd'" == "mepoisson_p" {
				local expression "expression(logit(exp(predict(xb))/`total'))"  //logit
				local expressionrd "expression(exp(predict(xb))/`total')"  //p
			}
			
			margins `varx' $metapreg_mwt, `expression' post level(`level') noestimcheck
			
			mat `varxcoef' = e(b)'
			local varxcats:rownames `varxcoef'
			
			forvalues r = 1(1)2 {
				local rname`r':word `r' of `varxcats'
				tokenize `rname`r'', parse(.)
				local coef`r' = "`1'"
				if strpos("`coef`r''", "bn") != 0 {
					local coef`r' = ustrregexra("`coef`r''", "bn", "")
				}
			}
					
			//log rr metric
			nlcom (Overall: ln(`invfn'(_b[`coef2'.`varx'])) - ln(`invfn'(_b[`coef1'.`varx']))) 		  
			mat `lRRcoef' = r(b)
			mat `lRRV' = r(V)
			mat `lRRV' = vecdiag(`lRRV')
			
			//log or metric
			nlcom (Overall: _b[`coef2'.`varx'] - _b[`coef1'.`varx']) 	  
			mat `lORcoef' = r(b)
			mat `lORV' = r(V)
			mat `lORV' = vecdiag(`lORV')
			
			//RD
			estimates restore `estimates'
			margins `varx' $metapreg_mwt, `expressionrd' post level(`level') noestimcheck
			nlcom (Overall: (_b[`coef2'.`varx']) - (_b[`coef1'.`varx'])) 		  
			mat `RDcoef' = r(b)
			mat `RDV' = r(V)
			mat `RDV' = vecdiag(`RDV')
			
			mat `overallRD'[1, 1] = (`RDcoef'[1,1])  //rr
			mat `overallRD'[1, 2] = sqrt(`RDV'[1, 1]) //se
			mat `overallRD'[1, 3] = `RDcoef'[1, 1]/sqrt(`RDV'[1, 1]) //zvalue
			
			mat `overallRR'[1, 1] = exp(`lRRcoef'[1,1])  //rr
			mat `overallRR'[1, 2] = sqrt(`lRRV'[1, 1]) //se
			mat `overallRR'[1, 3] = `lRRcoef'[1, 1]/sqrt(`lRRV'[1, 1]) //zvalue
			
			mat `overallOR'[1, 1] = exp(`lORcoef'[1,1])  //or
			mat `overallOR'[1, 2] = sqrt(`lORV'[1, 1]) //se
			mat `overallOR'[1, 3] = `lORcoef'[1, 1]/sqrt(`lORV'[1, 1]) //zvalue
						
			//z			
			mat `overallRD'[1, 4] = normprob(-abs(`overallRD'[1, 3]))*2 //z pvalue
			mat `overallRR'[1, 4] = normprob(-abs(`overallRR'[1, 3]))*2 //z pvalue
			mat `overallOR'[1, 4] = normprob(-abs(`overallOR'[1, 3]))*2 //z pvalue

			mat `overallRD'[1, 5] = (`RDcoef'[1, 1] - `critzvalue'*sqrt(`RDV'[1, 1])) //ll
			mat `overallRD'[1, 6] = (`RDcoef'[1, 1] + `critzvalue'*sqrt(`RDV'[1, 1])) //ul
			
			mat `overallRR'[1, 5] = exp(`lRRcoef'[1, 1] - `critzvalue'*sqrt(`lRRV'[1, 1])) //ll
			mat `overallRR'[1, 6] = exp(`lRRcoef'[1, 1] + `critzvalue'*sqrt(`lRRV'[1, 1])) //ul
			
			mat `overallOR'[1, 5] = exp(`lORcoef'[1, 1] - `critzvalue'*sqrt(`lORV'[1, 1])) //ll
			mat `overallOR'[1, 6] = exp(`lORcoef'[1, 1] + `critzvalue'*sqrt(`lORV'[1, 1])) //ul
			
			//t
			mat `overallRR'[1, 7] = ttail(`df', abs(`overallRR'[1, 3]))*2 //t pvalue
			mat `overallRD'[1, 7] = ttail(`df', abs(`overallRD'[1, 3]))*2 //t pvalue
			mat `overallOR'[1, 7] = ttail(`df', abs(`overallOR'[1, 3]))*2 //t pvalue
				
			mat `overallRD'[1, 8] = (`RDcoef'[1, 1] - `crittvalue'*sqrt(`RDV'[1, 1])) //ll
			mat `overallRD'[1, 9] = (`RDcoef'[1, 1] + `crittvalue'*sqrt(`RDV'[1, 1])) //ul
			
			mat `overallRR'[1, 8] = exp(`lRRcoef'[1, 1] - `crittvalue'*sqrt(`lRRV'[1, 1])) //ll
			mat `overallRR'[1, 9] = exp(`lRRcoef'[1, 1] + `crittvalue'*sqrt(`lRRV'[1, 1])) //ul
			
			mat `overallOR'[1, 8] = exp(`lORcoef'[1, 1] - `crittvalue'*sqrt(`lORV'[1, 1])) //ll
			mat `overallOR'[1, 9] = exp(`lORcoef'[1, 1] + `crittvalue'*sqrt(`lORV'[1, 1])) //ul
			
			mat rownames `overallRR' = :Overall
			mat rownames `overallRD' = :Overall
			mat rownames `overallOR' = :Overall
			
			if `nrowsout' > 0 {
				matrix `RDoutmatrix' = `RDoutmatrix' \ `overallRD'
				matrix `RRoutmatrix' = `RRoutmatrix' \ `overallRR'
				matrix `ORoutmatrix' = `ORoutmatrix' \ `overallOR'
			}
			else {
				matrix `RRoutmatrix' = `overallRR'
				matrix `RDoutmatrix' = `overallRD'
				matrix `ORoutmatrix' = `overallOR'
			}
			local nrowsout = rowsof(`RRoutmatrix')
			
			//at(): RR, RD, OR at the covariate values (rows e.g. age_20), added on top
			if "$metapreg_atn" != "" & "$metapreg_atn" != "0" {
				tempname atRR atRD atOR atb atV
				forvalues c = 1(1)$metapreg_atn {
					at_spec, c(`c')
					local atspec "`r(spec)'"
					estimates restore `estimates'
					qui margins `varx' $metapreg_mwt, `expression' at(`atspec') post level(`level') noestimcheck
					local cn : colnames e(b)
					local c1 : word 1 of `cn'
					local c2 : word 2 of `cn'
					qui nlcom (lrr: ln(`invfn'(_b[`c2'])) - ln(`invfn'(_b[`c1']))) (lor: _b[`c2'] - _b[`c1']), post
					mat `atb' = e(b)
					mat `atV' = e(V)
					foreach m in RR OR {
						local k = cond("`m'" == "RR", 1, 2)
						local est = `atb'[1, `k']
						local se = sqrt(`atV'[`k', `k'])
						local zs = `est'/`se'
						mat `at`m'' = nullmat(`at`m'') \ (exp(`est'), `se', `zs', normprob(-abs(`zs'))*2, exp(`est' - `critzvalue'*`se'), exp(`est' + `critzvalue'*`se'), ttail(`df', abs(`zs'))*2, exp(`est' - `crittvalue'*`se'), exp(`est' + `crittvalue'*`se'))
					}
					estimates restore `estimates'
					qui margins `varx' $metapreg_mwt, `expressionrd' at(`atspec') post level(`level') noestimcheck
					local cn : colnames e(b)
					local c1 : word 1 of `cn'
					local c2 : word 2 of `cn'
					qui nlcom (rd: _b[`c2'] - _b[`c1']), post
					local est = _b[rd]
					local se = _se[rd]
					local zs = `est'/`se'
					mat `atRD' = nullmat(`atRD') \ (`est', `se', `zs', normprob(-abs(`zs'))*2, `est' - `critzvalue'*`se', `est' + `critzvalue'*`se', ttail(`df', abs(`zs'))*2, `est' - `crittvalue'*`se', `est' + `crittvalue'*`se')
					local atrn "`atrn' _:${metapreg_atname`c'}"
				}
				foreach m in RR RD OR {
					mat rownames `at`m'' = `atrn'
					mat ``m'outmatrix' = `at`m'' \ ``m'outmatrix' 
				}
				local nrowsout = rowsof(`RRoutmatrix')
			}
		}
		
		mat colnames `RDoutmatrix' = Mean SE `statistic' P>|z| z_Lower z_Upper P>|t| t_Lower t_Upper	
		
		mat colnames `RRoutmatrix' = Mean SE(lrr) `statistic'(lrr) P>|z| z_Lower z_Upper P>|t| t_Lower t_Upper
		mat colnames `ORoutmatrix' = Mean SE(lor) `statistic'(lor) P>|z| z_Lower z_Upper P>|t| t_Lower t_Upper
		
		if "`model'" == "hexact" {
			tempvar subset insample hold holdleft holdright
			
			gen `insample' = e(sample)
			
			//Comparative: condition on the study (exact conditional logistic regression: one common OR, each study its own
			//baseline risk), unless model(hexact, pooled). Mata function metapreg_exactor (lmetapreg.do): the results of
			//exlogistic, whose counter overflows with many patients and events (42 trials of Nissen and Wolski 2007, r(459))
			tempvar exuse
			local exstudy
			if "`comparative'" != "" & "$metapreg_hexpool" == "" {
				tempvar exstudy
				egen long `exstudy' = group(`studyid')
			}
			
			//Summarize OR
			local nrows = rowsof(`ORoutmatrix') //length of the vector
			local rnames :rownames `ORoutmatrix'
			local eqnames :roweq  `ORoutmatrix'
			local newnrows 0
			
			if "`comparative'`mcbnetwork'`mpair'" == "" {
				//0/1 indicator of the level against the base level (there is no varx in this design)
				tempvar exind
				local catvars : list uniq eqnames	
				foreach vari of local catvars {
					
					cap drop `hold'	
					decode `vari', gen(`hold')
					label list `vari'
					local ngroups = r(max)
					local baselab:label `vari' `baselevel'
					
					//count in basegroup
					tempvar meanphat`baselevel' meanrrhat`baselevel' meanorhat`baselevel' meanlorhat`baselevel' gid`baselevel' sumphat`baselevel' subsetid`baselevel'
					tempname exactrrouti`baselevel' exactorouti`baselevel' exactlorouti`baselevel'
										
										
	
					mat `exactorouti`baselevel'' = (1, 0, 1, 1)
					mat `exactlorouti`baselevel'' = (0, 0, 0, 0)
					
					local baselab = ustrregexra("`baselab'", " ", "_")

					mat rownames `exactorouti`baselevel'' = `vari':`baselab'
					mat rownames `exactlorouti`baselevel'' = `vari':`baselab'
					
					//Other groups
					forvalues g=1(1)`ngroups' {
					
						if `g' != `baselevel' {
							tempvar meanphat`g' meanrrhat`g' meanorhat`g' meanlorhat`g' gid`g' sumphat`g' subsetid`g'
							tempname exactrrouti`g' exactorouti`g' exactlorouti`g'
							
							local glab:label `vari' `g'
							*count if `vari' == `g' & `insample' == 1
							*local ngroup`g' = r(N)	
							
							cap drop `exind'
							gen byte `exind' = (`vari' == `g') if (`vari' == `g' | `vari' == `baselevel') & `insample' == 1
							
							cap drop `exuse'
							gen byte `exuse' = (`exind' < .)
							if "$metapreg_hexlog" != "" {
								cap mp_exlogistic, event(`event') total(`total') x(`exind') touse(`exuse') level(`level') ///
									or(`exactorouti`g'') lor(`exactlorouti`g'')
							}
							else {
								cap mata: metapreg_exactor("`event'", "`total'", "`exind'", "", "`exuse'", `level', "`exactorouti`g''", "`exactlorouti`g''")
							}
							if _rc {
								mat `exactorouti`g'' = J(1, 4, .)
								mat `exactlorouti`g'' = J(1, 4, .)
							}
							
							local glab = ustrregexra("`glab'", " ", "_")

							mat rownames `exactorouti`g'' = `vari':`glab'
							mat rownames `exactlorouti`g'' = `vari':`glab'
						}
						if `g' == 1 {
							mat `exactorouti' = `exactorouti`g''
							mat `exactlorouti' = `exactlorouti`g''
						}
						else {
							//Stack the matrices

							mat `exactorouti' = `exactorouti'	\  `exactorouti`g''
							mat `exactlorouti' = `exactlorouti'	\  `exactlorouti`g''
						}
					}
					//Stack the matrices
					local ++newnrows
					if `newnrows' == 1 {

						mat `exactorout' = `exactorouti'
						mat `exactlorout' = `exactlorouti'
					}
					else {

						mat `exactorout' = `exactorout'	\  `exactorouti'
						mat `exactlorout' = `exactlorout'	\  `exactlorouti'
					}
				}
			}
			
			if "`comparative'" != "" | "`mcbnetwork'" != "" | "`mpair'" != "" {
				//Comparative R
				local mindex 0
				local newnrows 0
				foreach vari of local eqnames {		
					local ++mindex
					local group : word `mindex' of `rnames'
					
					cap drop `subset'
					if "`group'" != "Overall" {
						cap drop `hold'
						decode `vari', gen(`hold')
						
						local latentgroup = ustrregexra("`group'", "_", " ")
						gen `subset' = 1 if `hold' == "`latentgroup'"  & `insample' == 1
					}
					else {
						//All
						gen `subset' = 1  if `insample' == 1
					}

					cap drop `exuse'
					gen byte `exuse' = (`subset' == 1)
					if "$metapreg_hexlog" != "" {
						cap mp_exlogistic, event(`event') total(`total') x(`varx') group(`exstudy') touse(`exuse') level(`level') ///
							or(`exactorouti') lor(`exactlorouti')
					}
					else {
						cap mata: metapreg_exactor("`event'", "`total'", "`varx'", "`exstudy'", "`exuse'", `level', "`exactorouti'", "`exactlorouti'")
					}
					if _rc {
						mat `exactorouti' = J(1, 4, .)
						mat `exactlorouti' = J(1, 4, .)						
					}

					mat rownames `exactorouti' = `vari':`group'
					mat rownames `exactlorouti' = `vari':`group'
					
					//Stack the matrices
					local ++newnrows
					if `newnrows' == 1 {
						mat `exactorout' = `exactorouti'
						mat `exactlorout' = `exactlorouti'
					}
					else {
						mat `exactorout' = `exactorout'	\  `exactorouti'
						mat `exactlorout' = `exactlorout'	\  `exactlorouti'
					}
				}
			}
			
			mat colnames `exactlorout' = Mean SE Lower Upper
			mat colnames `exactorout' = Mean SE Lower Upper
			
			return matrix exactorout = `exactorout'
			return matrix exactlorout = `exactlorout'
		}
			
		if `nrowsnl' > 0 {
			local inltest = "yes"
			mat colnames `nltestRR' = chi2 df p
			mat colnames `nltestRD' = chi2 df p
			mat colnames `nltestOR' = chi2 df p
			
			return matrix nltestRD = `nltestRD'
			return matrix nltestRR = `nltestRR'
			return matrix nltestOR = `nltestOR'
		}
		else {
			local inltest = "no"
		}
		return local inltest = "`inltest'"
		return matrix rroutmatrix = `RRoutmatrix'
		return matrix rdoutmatrix = `RDoutmatrix'
		return matrix oroutmatrix = `ORoutmatrix'
	end	
	
	/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS: 	RDCI +++++++++++++++++++++++++
								CI for RD 
	++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
	cap program drop rdci
	program define rdci
	
		syntax varlist, R(name) lowerci(name) upperci(name) icimethod(string) [alpha(real 0.05)]
		
		qui {	
			tokenize `varlist'
			gen `r' = . 
			gen `lowerci' = .
			gen `upperci' = .
			
			local zstar =  -invnorm(`alpha'/2)
			local chisq = invchi2(1, `=1-`alpha'')
			
			if "`transform'" != "" {
				local transform "ln"
			}
			
			count
			forvalues i = 1/`r(N)' {
				local n1 = `1'[`i']  //1 t
				local N1 = `2'[`i'] //1 t
				local n2 = `3'[`i'] //0 c
				local N2 = `4'[`i'] //0 c
				
				forvalues t = 1/2 {
					cii proportions `N`t'' `n`t'', wilson level(`=100*(1-`alpha')')
					local p`t' = r(proportion)
					local lo`t' = r(lb)
					local up`t' = r(ub)
				}
				
				replace `r' = `p1' - `p2' in `i'
				
				//Newcombe hybrid CI
				replace `lowerci' = (`p1' - `p2') - sqrt((`p1' - `lo1')^2 + (`up2' - `p2')^2) in `i'
				replace `upperci' = (`p1' - `p2') + sqrt((`p2' - `lo2')^2 + (`up1' - `p1')^2) in `i'
			}
		}
	end
	
	/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS: 	RRCI +++++++++++++++++++++++++
								CI for RR
	++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
	cap program drop rrci
	program define rrci
	
		syntax varlist, R(name) lowerci(name) upperci(name) icimethod(string) [alpha(real 0.05) transform]
		
		qui {	
			tokenize `varlist'
			gen `r' = . 
			gen `lowerci' = .
			gen `upperci' = .
			
			local zstar =  -invnorm(`alpha'/2)
			local chisq = invchi2(1, `=1-`alpha'')
			
			if "`transform'" != "" {
				local transform "ln"
			}
			
			count
			forvalues i = 1/`r(N)' {
				local n1 = `1'[`i']
				local N1 = `2'[`i']
				local n2 = `3'[`i']
				local N2 = `4'[`i']
				
				//Get the intervals
				if "`icimethod'" == "koopman" {
					koopmancii `n1' `N1' `n2' `N2', alpha(`alpha')
					
					mat ci = r(ci)
					local lorr  = ci[1, 1]
					local uprr = ci[1, 2]
					
					if (`n1' == 0) &(`n2'==0) {
						local rr  = 0 in `i'
					}
					else {
						local rr = (`n1'/`N1')/(`n2'/`N2')	
					}
				}
				if ("`icimethod'" == "adlog") {
					if ((`n1' == `N1') & (`n2' == `N2')) {
						local rr = (`n1'/`N1')/(`n2'/`N2')
						local n1 = `N1' - 0.5
						local n2 = `N2' - 0.5
						local nrr = ((`n1' + 0.5)/(`N1' + 0.5))/((`n2' + 0.5)/(`N2' +  0.5))
						local varhat =(1/(`n1' + 0.5)) - (1/(`N1' + 0.5)) + (1/(`n2' + 0.5)) - (1/(`N2' + 0.5))
						local lorr = `nrr' * exp(-1 * `zstar' * sqrt(`varhat'))
						local uprr = `nrr' * exp((`zstar' * sqrt(`varhat'))
					}
					else if (`n1' == 0 & `n2' == 0) {
						local lorr  = 0
						local uprr = .
						local rr = 0
						local varhat = (1/(`n1' + 0.5)) - (1/(`N1' + 0.5)) + (1/(`n2' + 0.5)) - (1/(`N2' + 0.5))
					}
					else {
						rat = (`n1'/`N1')/(`n2'/`N2')
						local nrr  = ((`n1' + 0.5)/(`N1' + 0.5))/((`n2' + 0.5)/(`N2' + 0.5))
						local varhat = (1/(`n1' + 0.5)) - (1/(`N1' + 0.5)) + (1/(`n2' + 0.5)) - (1/(`N2' + 0.5))
						local lorr = `nrr' * exp(-1 * `zstar' * sqrt(`varhat'))
						local uprr = `nrr' * exp((`zstar' * sqrt(`varhat'))
					}
				}
				if ("`icimethod'" == "bailey") {
				
					local rr = (`n1'/`N1')/(`n2'/`N2')
					
					if (`n1' == `N1') & (`n2' == `N2'){
						local varhat = (1/(`N1' - 0.5)) - (1/(`N1')) + (1/(`N2' - 0.5)) - (1/(`N2'))
					} 
					else {
						local varhat = (1/(`n1')) - (1/(`N1')) + (1/(`n2')) - (1/(`N2'))
					}

					local phat1 = `n1'/`N1'
					local phat2 = `n2'/`N2'
					local qhat1 = 1 - `phat1'
					local qhat2 = 1 - `phat2'
					
					if (`n1' == 0 | `n2' == 0) {
						
						if `n1' == 0 {
							local xn = 0.5
						}
						else {
							local xn =`n1'
						}
										
						if `n2' == 0 { 
							local yn =  0.5
						}					
						else {
							local yn =  `n2'
						}
						
						local nrr = (`xn'/`N1')/(`yn'/`N2')
						local phat1 = `xn'/`N1'
						local phat2 = `yn'/`N2'
						local qhat1 = 1 - `phat1'
						local qhat2 = 1 - `phat2'
						if (`xn' == `N1' | `yn' == `N2') {
							if  `xn' == `N1' { 
								local xn = `N1' - 0.5
							} 
							else {
								local xn = `xn'
							 }
						
							if `yn' == `N2'{ 
								local yn = `N2' - 0.5
							}
							else {
								local yn = `yn'
							}
							local nrr = (`xn'/`N1')/(`yn'/`N2')
							local phat1 = `xn'/`N1'
							local phat2 = `yn'/`N2'
							local qhat1 = 1 - `phat1'
							local qhat2 = 1 - `phat2'
						}
					}
					if (`n1' == 0 | `n2' == 0) {
						if (`n1' == 0 & `n2' == 0) {
						  local nrr = .
						  local lorr = 0
						  local uprr = .
						}
						if (`n1' == 0 & `n2' != 0) {
						  local lorr = 0
						  local uprr = `nrr' * ((1 + `zstar' * sqrt((`qhat1'/`xn') + (`qhat2'/`yn') - (`zstar'^2 * `qhat1' * `qhat2')/(9 * `xn' * `yn'))/3)/((1 - (`zstar'^2 * `qhat2')/(9 * `yn'))))^3
						}
						if (`n2' == 0 & `n1' != 0) {
						  local uprr = .
						  local lorr =`nrr' * ((1 - `zstar' * sqrt((`qhat1'/`xn') + (`qhat2'/`yn') - (`zstar'^2 * `qhat1' * `qhat2')/(9 * `xn' * `yn'))/3)/((1 - (`zstar'^2 * `qhat2')/(9 * `yn'))))^3
						}
					}
					else if (`n1' == `N1' | `n2' == `N2') {
						
						if `n1' == `N1'{
							local xn = `N1' - 0.5
						}
						else {					
							local xn = `n1'
						}
											
						if `n2' == `N2' {
							local yn = `N2' - 0.5
						}
						else {					
							local yn = `n2'
						}
						
						local nrr = (`xn'/`N1')/(`yn'/`N2')
						local phat1 = `xn'/`N1'
						local phat2 = `yn'/`N2'
						local qhat1 = 1 - `phat1'
						local qhat2 = 1 - `phat2'
						local lorr = `nrr' * ((1 - `zstar' * sqrt((`qhat1'/`xn') + (`qhat2'/`yn') - (`zstar'^2 * `qhat1' * `qhat2')/(9 * `xn' * `yn'))/3)/((1 - (`zstar'^2 * `qhat2')/(9 * `yn'))))^3
						local uprr = `nrr' * ((1 + `zstar' * sqrt((`qhat1'/`xn') + (`qhat2'/`yn') - (`zstar'^2 * `qhat1' * `qhat2')/(9 * `xn' * `yn'))/3)/((1 - (`zstar'^2 * `qhat2')/(9 * `yn'))))^3
					}
					else {
						local lorr = `nrr' * ((1 - `zstar' * sqrt((`qhat1'/`n1') + (`qhat2'/`n2') - (`zstar'^2 * `qhat1' * `qhat2')/(9 * `n1' * `n2'))/3)/((1 - (`zstar'^2 * `qhat2')/(9 * `n2'))))^3
						local uprr = `nrr' * ((1 + `zstar' * sqrt((`qhat1'/`n1') + (`qhat2'/`n2') - (`zstar'^2 * `qhat1' * `qhat2')/(9 * `n1' * `n2'))/3)/((1 - (`zstar'^2 * `qhat2')/(9 * `n2'))))^3
					}
				}
				if ("`icimethod'" == "katz") {
					if ((`n1' == 0 & `n2' == 0) | (`n1' == 0 & `n2' != 0) | (`n1' != 0 & `n2' == 0) | (`n1' == `N1' & `n2' == `N2')) {
						if (`n1' == 0 & `n2' == 0) {
						  local lorr = 0
						  local uprr = .
						  local rr = 0
						  local varhat = .
						}
						if (`n1' == 0 & `n2' != 0) {
						  local lorr = 0
						  local rr = (`n1'/`N1')/(`n2'/`N2')
						  local n1 = 0.5
						  local nrr = (`n1'/`N1')/(`n2'/`N2')
						  local varhat = (1/`n1') - (1/`N1') + (1/`n2') - (1/`N2')
						  local uprr = `nrr' * exp(`zstar' * sqrt(`varhat'))
						}
						if (`n1' != 0 & `n2' == 0) {
						  local uprr = .
						  local rr = (`n1'/`N1')/(`n2'/`N2')
						  
						  local n2 = 0.5
						  local nrr = (`n1'/`N1')/(`n2'/`N2')
						  local varhat = (1/`n1') - (1/`N1') + (1/`n2') - (1/`N2')
						  local lorr = `nrr' * exp(-1 * `zstar' * sqrt(`varhat'))
						}
						if (`n1' == `N1' & `n2' == `N2') {
						  local rr = (`n1'/`N1')/(`n2'/`N2')
						  
						  local n1 = `N1' - 0.5
						  local n2 = `N2' - 0.5
						  local nrr = (`n1'/`N1')/(`n2'/`N2')
						  local varhat = (1/`n1') - (1/`N1') + (1/`n2') - (1/`N2')
						  local lorr = `nrr' * exp(-1 * `zstar' * sqrt(`varhat'))
						  
						  local n1 = `N1' - 0.5
						  local n2 = `N2' - 0.5
						  local nrr = (`n1'/`N1')/(`n2'/`N2')
						  local varhat = (1/`n1') - (1/`N1') + (1/`n2') - (1/`N2')
						  local uprr = `nrr' * exp(`zstar' * sqrt(`varhat'))
						}
					}
					else {
						local rr = (`n1'/`N1')/(`n2'/`N2')
						local varhat = (1/`n1') - (1/`N1') + (1/`n2') - (1/`N2')
						local lorr = `rr' * exp(-1 * `zstar' * sqrt(`varhat'))
						local uprr = `rr' * exp(`zstar' * sqrt(`varhat'))
					}
				}
				if ("`icimethod'" == "asinh") {
					if ((`n1' == 0 & `n2' == 0) | (`n1' == 0 & `n2' != 0) | (`n1' != 0 & `n2' == 0) | (`n1' == `N1' & `n2' == `N2')) {
						if (`n1' == 0 & `n2' == 0) {
						  local lorr = 0
						  local uprr = .
						  local rr = 0
						  local varhat = .
						}
						if (`n1' = 0 & `n2' != 0) {
						  local rr = (`n1'/`N1')/(`n2'/`N2')
						  local lorr = 0
						  local n1 = `zstar'
						  local nrr = (`n1'/`N1')/(`n2'/`N2')
						  local varhat = 2 * asinh((`zstar'/2) * sqrt(1/`n1' + 1/`n2' - 1/`N1' - 1/`N2'))
						  local uprr = exp(log(`nrr') + `varhat')
						}
						if (`n1' != 0 & `n2' == 0) {
						  local rr = .
						  local uprr = .
						  local n2 = `zstar'
						  local nrr = (`n1'/`N1')/(`n2'/`N2')
						  local varhat = 2 * asinh((`zstar'/2) * sqrt(1/`n1' + 1/`n2' - 1/`N1' - 1/`N2'))
						  local lorr = exp(log(`nrr') - `varhat')
						}
						if (`n1' = `N1' & `n2' == `N2') {
						  local rr = (`n1'/`N1')/(`n2'/`N2')
						  `n1' = `N1' - 0.5
						  `n2' = `N2' - 0.5
						  local nrr = (`n1'/`N1')/(`n2'/`N2')
						  local varhat = 2 * asinh((`zstar'/2) * sqrt(1/`n1' + 1/`n2' - 1/`N1' - 1/`N2'))
						  local lorr = exp(log(`nrr') - `varhat')
						  local uprr = exp(log(`nrr') + `varhat')
						}
					}
					else {
						local rr = (`n1'/`N1')/(`n2'/`N2')
						local varhat = 2 * asinh((`zstar'/2) * sqrt(1/`n1' + 1/`n2' - 1/`N1' - 1/`N2'))
						local lorr = exp(log(`rr') - `varhat')
						local uprr = exp(log(`rr') + `varhat')
					}
				}
				if ("`icimethod'" == "noether") {
					if ((`n1' == 0 & `n2' == 0) | (`n1' == 0 & `n2' != 0) | (`n1' != 0 & `n2' == 0) | (`n1' == `N1' & `n2' == `N2')) {
						if (`n1' == 0 & `n2' == 0) {
						  local lorr = 0
						  local uprr = .
						  local rr = 0
						  local sehat = .
						  local varhat = .
						}
						if (`n1' == 0 & `n2' != 0) {
						  local rr = (`n1'/`N1')/(`n2'/`N2')
						  local lorr = 0
						  local n1 = 0.5
						  local nrr = (`n1'/`N1')/(`n2'/`N2')
						  local sehat = `nrr' * sqrt((1/`n1') - (1/`N1') + (1/`n2') - (1/`N2'))
						  local uprr = `nrr' + `zstar' * `sehat'
						}
						if (`n1' != 0 & `n2' == 0) {
						  local rr = Inf
						  local uprr = Inf
						  local n2 = 0.5
						  local nrr = (`n1'/`N1')/(`n2'/`N2')
						  local  sehat = `nrr' * sqrt((1/`n1') - (1/`N1') + (1/`n2') - (1/`N2'))
						  local lorr = `nrr' - `zstar' * `sehat'
						}
						if (`n1' == `N1' & `n2' == `N2') {
						  local rr = (`n1'/`N1')/(`n2'/`N2')
						  local n1 = `N1' - 0.5
						  local n2 = `N2' - 0.5
						  local nrr = (`n1'/`N1')/(`n2'/`N2')
						  local sehat = `nrr' * sqrt((1/`n1') - (1/`N1') + (1/`n2') - (1/`N2'))
						  local uprr = `nrr' + `zstar' * `sehat'
						  local lorr = `nrr' - `zstar' * `sehat'
						}
					}
					else {
						local rr = (`n1'/`N1')/(`n2'/`N2')
						local sehat = `rr'* sqrt((1/`n1') - (1/`N1') + (1/`n2') - (1/`N2'))
						local lorr = `rr' - `zstar' * `sehat'
						local uprr = `rr' + `zstar' * `sehat'
					}
					local lorr = max(0, `lorr')
				}
				
				replace `r' = `transform'(`rr') in `i'
				replace `lowerci' = `transform'(`lorr') in `i'
				replace `upperci' = `transform'(`uprr') in `i'
			}
		}
	end

	/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS: KOOPMANCII +++++++++++++++++++++++++
								CI for RR
	++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
	cap program drop koopmancii
	program define koopmancii, rclass

		syntax anything(name=data id="data"), [alpha(real 0.05)]
		
		local len: word count `data'
		if `len' != 4 {
			di as error "Specify full data: n1 N1 n2 N2"
			exit
		}
		
		foreach num of local data {
			cap confirm integer number `num'
			if _rc != 0 {
				di as error "`num' found where integer expected"
				exit
			}
		}
		
		tokenize `data'
		cap assert ((`1' <= `2') & (`3' <= `4'))
		if _rc != 0{
			di as err "Order should be n1 N1 n2 N2"
			exit _rc
		}
		
		mata: koopman_ci((`1', `2', `3', `4'), `alpha')
		
		return matrix ci = ci
		return scalar alpha = `alpha'	

	end
/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS: 	cmlCI +++++++++++++++++++++++++
								CI for RR
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
	cap program drop cmlci
	program define cmlci

		syntax varlist, r(name) lowerci(name) upperci(name) [alpha(real 0.05) transform]
		
		if "`transform'" != "" {
			local transform "ln"
		}
		
		qui {	
			tokenize `varlist'
			gen `r' = . 
			gen `lowerci' = .
			gen `upperci' = .
			
			tempname matci
			count
			forvalues i = 1/`r(N)' {
				local a = `1'[`i']
				local b = `2'[`i']
				local c = `3'[`i']
				local d = `4'[`i']

				cmlcii `a' `b' `c' `d', alpha(`alpha')
				mat `matci' = r(ci)
				
				local n = `a' + `b' + `c' + `d'
	
				local p1 = (`a' + `b')/`n'
				local p0 = (`a' + `c')/`n'
				
				local RR = `p1'/`p0'
				
				replace `r' = `transform'(`RR') in `i'
				replace `lowerci' = `transform'(`matci'[1, 1]) in `i'
				replace `upperci' = `transform'(`matci'[1, 2]) in `i'
			}
		}
	end
	
	/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS: cmlCII +++++++++++++++++++++++++
								CI for RR
	++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
	cap program drop cmlcii
	program define cmlcii, rclass
		syntax anything(name=data id="data"), [alpha(real 0.05)]
		
		local len: word count `data'
		if `len' != 4 {
			di as error "Specify full data: a b c d"
			exit
		}
		
		foreach num of local data {
			cap confirm integer number `num'
			if _rc != 0 {
				di as error "`num' found where integer expected"
				exit
			}
		}
		
		tokenize `data'
		mata: cml_ci((`1', `2', `3', `4'), `alpha')
		
		return matrix ci = ci
		return scalar alpha = `alpha'	

	end
/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS: 	ORCCCI +++++++++++++++++++++++++
								CI for OR
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
	cap program drop orccci
	program define orccci

		syntax varlist, r(name) lowerci(name) upperci(name) [level(real 95) mpair mcbnetwork icimethod(string) transform]
		
		if "`transform'" != "" {
			local transform "ln"
		}
		
		qui {	
			tokenize `varlist'
			gen `r' = . 
			gen `lowerci' = .
			gen `upperci' = .
			
			count
			forvalues i = 1/`r(N)' {
				//matched data
				if "`mcbnetwork'`mpair'" != ""  {
					local a = `1'[`i']
					local b = `2'[`i']
					local c = `3'[`i']
					local d = `4'[`i']

					mcci `a' `b' `c' `d', l(`level') 
				}
				else {
					//unmatched data
					local n1 = `1'[`i']
					local N1 = `2'[`i']
					local n2 = `3'[`i']
					local N2 = `4'[`i']

					cci `n1' `=`N1'-`n1'' `n2' `=`N2'-`n2'', l(`level') `icimethod'
				}
				local OR =  r(or)
				local lor = r(lb_or)
				local uor = r(ub_or)
				
				replace `r' = `transform'(`OR') in `i'
				replace `lowerci' = `transform'(`lor') in `i'
				replace `upperci' = `transform'(`uor') in `i'
			}
		}
	end

	/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS: absexactci +++++++++++++++++++++++++
								CI for proportions
	++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
	cap program drop absexactci
	program define absexactci, rclass

		syntax anything(name=data id="data"), [level(real 95) icimethod(string)]
		
		tempname absexact
		mat `absexact' = J(1, 6, .)
		
		local len: word count `data'
		if `len' != 2 {
			di as error "Specify full data: N n"
			exit
		}
		
		foreach num of local data {
			cap confirm integer number `num'
			if _rc != 0 {
				di as error "`num' found where integer expected"
				exit
			}
		}
		tokenize `data'
		cap assert (`2' <= `1') 
		if _rc != 0 {
			di as err "Order should be N n"
			exit _rc
		}
		
		cii proportions `1' `2', `icimethod' level(`level')
		
		mat `absexact'[1, 1] = r(proportion) 
		mat `absexact'[1, 2] = r(se)
		mat `absexact'[1, 5] = r(lb) 
		mat `absexact'[1, 6] = r(ub)
		
		local zvalue = (`absexact'[1, 1] - 0.5)/sqrt(0.25/`1')
		mat `absexact'[1, 3] = `zvalue'
		
		local pvalue = normprob(-abs(`zvalue'))*2
		mat `absexact'[1, 4] = `pvalue'
		
		return matrix absexact = `absexact'
	end	
/*==================================== GETWIDTH  ================================================*/
/*===============================================================================================*/
capture program drop getlen
program define getlen
//From metaprop

qui{

	gen `2' = 0
	count
	local N = r(N)
	forvalues i = 1/`N'{
		local this = `1'[`i']
		local width: _length "`this'"
		replace `2' =  `width' in `i'
	}
} 
end

/*+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
METABAYESOPTCHECK : Options for bayesian inference
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
capture program drop metabayesoptscheck
program define metabayesoptscheck, rclass
	#delimit ;
	syntax [,
		nchains(integer 3)  /*3*/
		thinning(integer 5) /*5*/
		burnin(integer 5000) /*5000*/
		mcmcsize(integer 2500) /*2500*/
		rseed(integer 1)
		refsampling(integer 1)
		varprior(passthru)
		feprior(passthru)
		*
	]
	;
	#delimit cr
	
	local bayesopts = `"nchains(`nchains') thinning(`thinning') burnin(`burnin') mcmcsize(`mcmcsize') rseed(`rseed') `feprior' `varprior'  `options'"'
	
	return local modelopts = `"`bayesopts'"'
	return local mcmcsize = "`=`mcmcsize'*`nchains''"
	return local refsampling = "`refsampling'"
end



/*	SUPPORTING FUNCTIONS: 	METAPLOTCHECK ++++++++++++++++++++++++++++++++++++++++++
			Advance housekeeping for the metapplot
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
	capture program drop metapplotcheck
	program define metapplotcheck, rclass
	#delimit ;
	syntax  [,
		/*Passed from top*/
		SUMMARYonly
		
		/*passed via foptions/coptions*/
		noFPlot
		CATPplot
		noOVerall 
		noOVLine 
		noSTats 
		noBox
		DOUBLE 
		AStext(integer 50) 
		CIOpts(passthru) 
		DIAMopts(passthru) 
		OLineopts(passthru) 
		POINTopts(passthru) 
		BOXopts(passthru) 
		SORtby(varlist) //varlist
		LCols(varlist) 
		RCols(varlist) 		
		SUBLine
		TEXts(real 1.0) 
		XLAbel(passthru)
		XLIne(passthru)	/*silent option*/	
		XTick(passthru)  
		graphsave(passthru)
		logscale	
		grid
		*
	  ];
	#delimit cr
	
	if `astext' > 90 | `astext' < 10 {
		di as error "Percentage of graph as text (ASTEXT) must be within 10-90%"
		di as error "Must have some space for text and graph"
		exit
	}
	if `texts' < 0 {
		di as res "Warning: Negative text size (TEXTSize) are ignored"
		local texts 1
	}	
	
	if "`summaryonly'" != ""  {
		local box "nobox"
	}
	
	foreach var of local rcols {
		cap confirm var `var'
		if _rc!=0  {
			di in re "Variable `var' not in the dataset"
			exit _rc
		}
	}
	foreach var of local lcols {
		cap confirm var `var'
		if _rc!=0  {
			di in re "Variable `var' not in the dataset"
			exit _rc
		}
	}
	if "`lcols'" =="" {
		local lcols " "
	}
	if "`rcols'" =="" {
		local rcols " "
	}
	if "`astext'" != "" {
		local astext "astext(`astext')"
	}
	if "`texts'" != "" {
		local texts "texts(`texts')"
	}
	local plotopts `"`overall' `ovline' `stats' `box' `double' `astext' `ciopts' `diamopts' `olineopts' `pointopts' `boxopts' `predciopts' `prediction' `subline' `texts' `xlabel' `xline' `xtick' `graphsave' `logscale' `grid' `options'"'
	return local lcols ="`lcols'"
	return local rcols ="`rcols'"
	return local plotopts = `"`plotopts'"'
end

/*	SUPPORTING FUNCTIONS: 	METAPLOT ++++++++++++++++++++++++++++++++++++++++++++++++
			The forest/catterpillar plot
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
// Some re-used code from metaprop, metadta

	capture program drop metapplot
	program define metapplot

	#delimit ;
	syntax varlist [if] [in] [,
		STudyid(varname)
		POWer(integer 0)
		DP(integer 2) 
		Level(integer 95)
		Groupvar(varname)
		design(string)
		aliasdesign(string)
		smooth
		model(string)
		varxlabs(string)
		type(string)
		noWT
		
		/*Passed through*/
		logscale
		AStext(integer 50)
		ARRowopts(string) 		
		CIOpts(string) 
		DIAMopts(string) 
		DOUble 
 		LCols(varlist)
		RCols(varlist) 		
		noOVerall 
		noOVLine 		
		noSTATS
		noBox
		OLineopts(string) 
		outplot(string) 
		SUMStat(string asis) 
		POINTopts(string) 
		BOXopts(string) 
		SUBLine 
		TEXts(real 1.0) 
		XLAbel(string asis) 
		XLIne(string asis) 
		XTick(string asis)
		GRID
		GRAphsave(string asis)

		*
	  ];
	#delimit cr
	
	preserve
	
	local plotopts `"`options'"'
	
	if strpos(`"`plotopts'"', "graphregion") == 0 {
			local plotopts `"graphregion(color(white)) `plotopts'"'
	}
	
	tempvar es modeles lci modellci uci modeluci lpi upi ilci iuci predid use label tlabel id newid rid gid df expand expanded order orig flag ///
	
	tokenize "`varlist'", parse(" ")
	
	qui {
		gen double `es'		=`1'*(10^`power')
		gen double `lci'   	=`2'*(10^`power')
		gen double `uci'   	=`3'*(10^`power')
		gen byte `use'	=`4'
		gen str `label'	=`5'
		gen `df' 		= `6'
		gen `id' 		= `7'
		
		if "`smooth'" !="" {
			gen double `modeles' 	= `8'*(10^`power')
			gen double `modellci' 	= `9'*(10^`power')
			gen double `modeluci' 	= `10'*(10^`power')
		}
		
		//Toggle for comparative
		if ("`design'" == "comparative" | "`aliasdesign'" == "comparative" | "`design'" == "mpair") & "`outplot'" == "abs" & "`groupvar'" != "" {
			local compabs "compabs"
		}		
		
		gen  `newid' = `id'
		
		//Add five spaces on top of the dataset and 1 space below
		*qui summ `id'
		gen `expand' = 1
		replace `expand' = 1 + 5*(_n==1)  + 1*(_n==_N) 
		expand `expand'
		sort `newid' `use'

		replace `newid' = _n in 1/6
		replace `newid' = `newid' + 5 if _n>6
		replace `label' = "" in 1/5
		replace `use' = -2 in 1/4
		replace `use' = 3 in 5
		replace `newid' = _N  if _N==_n
		replace `use' = 3  if _N==_n
		replace `label' = "" if _N==_n
		
		gen `flag' = 1
		replace `flag' = 0 in 1/4
						
		//studylables
		if "`design'" == "abnetwork" & "`outplot'" != "abs" {
			local studylb: variable label `groupvar'
			if "`studylb'" == "" {
				label var `label' "`groupvar'"
			}
			else {
				label var `label' "`studylb'"
			}
		}
		else {
			local studylb: variable label `studyid'
			if "`studylb'" == "" {
				label var `label' "`studyid'"
			}
			else {
				label var `label' "`studylb'"
			}
		}
		
		if "`lcols'" == "" {
			local lcols = "`label'"
		}
		else {
			local lcols "`label' `lcols'"
		}
		
		if "`compabs'" != "" { 
			replace `id' = `newid'
			drop `newid'
		}
		else{		
			egen `rid' = group(`newid')
			replace `id' = `rid'
			drop `rid' `newid'
		}
	
		//Values above 1e37 cannot be estimated: "." in the text columns, drawn up to the edge of the axis with an arrow
		//(they do not stretch the axis)
		foreach mplimv in `es' `lci' `uci' {
			replace `mplimv' = . if `mplimv' > 1e37 & `mplimv' < .
		}
		if "`smooth'" != "" {
			foreach mplimv in `modeles' `modellci' `modeluci' {
				replace `mplimv' = . if `mplimv' > 1e37 & `mplimv' < .
			}
		}
		
		tempvar estText index predText predLabel wtText modelestText
		
		gen str `estText' = string(`es', "%10.`=`dp''f") + " (" + string(`lci', "%10.`=`dp''f") + ", " + string(`uci', "%10.`=`dp''f") + ")"  if (`use' == 1 | `use' == 2 | `use' == 4 | `use' == 5)
		
		if "`smooth'" !="" {
			gen str `modelestText' = string(`modeles', "%10.`=`dp''f") + " (" + string(`modellci', "%10.`=`dp''f") + ", " + string(`modeluci', "%10.`=`dp''f") + ")"  if (`use' == 1 )
			replace `modelestText' = string(`es', "%10.`=`dp''f") + " (" + string(`lci', "%10.`=`dp''f") + ", " + string(`uci', "%10.`=`dp''f") + ")"  if (`use' == 2 | `use' == 5)
			replace `estText' = " " if (`use' == 2 | `use' == 4 | `use' == 5)
			replace `modelestText' = string(`es', "%10.`=`dp''f") + " (" + string(`lci', "%10.`=`dp''f") + ", " + string(`uci', "%10.`=`dp''f") + ")"  if (`use' == 4)
		}
		if "`wt'" == "" {
			gen str `wtText' = string(_WT, "%10.`=`dp''f") if (`use' == 1 | `use' == 2 | `use' == 5) & _WT !=.
		}
		/*
		if "`prediction'" != "" {
			tempvar lenestext

			replace `estText' =  " (" + string(`lci', "%10.`=`dp''f") + ", " + string(`uci', "%10.`=`dp''f") + ")"  if (`use' == 4)
			qui gen `lenestext' = length(`estText')
			qui summ `lenestext' if `use' == 1
			local lentext = r(max)
			qui summ `lenestext' if `use' == 4
			local lenic = r(min)
			local lenwhite = `lentext' - `lenic' 
			
			replace `estText' = ".  `=`lenwhite'*" "'" + `estText'  if (`use' == 4)
			
		}
		*/
		// GET MIN AND MAX DISPLAY
		// SORT OUT TICKS- CODE PINCHED FROM MIKE AND FIRandomED. TURNS OUT I'VE BEEN USING SIMILAR NAMES...
		// AS SUGGESTED BY JS JUST ACCEPT ANYTHING AS TICKS AND RESPONSIBILITY IS TO USER!
	
		if "`logscale'" != "" {
			tempvar tes tlci tuci 
			gen `tes' = ln(`es') if `es' != . & `es' > 0
			gen `tlci' = ln(`lci') if `lci' != . & `lci' > 0
			gen `tuci' = ln(`uci') if `uci' != . & `uci' > 0
			
			replace `tes' = ln(0.00001) if `es' != . & `es' == 0
			replace `tlci' = ln(0.00001) if `lci' != . & `lci' == 0
			replace `tuci' = ln(0.00001) if `uci' != . & `uci' == 0

			replace `es' = `tes'
            replace `lci' = `tlci'
			replace `uci' = `tuci'
				
			if "`smooth'" !="" { 
				tempvar tmodeles tmodellci tmodeluci
				gen `tmodeles'  = ln(`modeles') if `modeles' != . & `modeles' > 0
				gen `tmodellci' = ln(`modellci') if `modellci' != . & `modellci' > 0
				gen `tmodeluci' = ln(`modeluci') if `modeluci' != . & `modeluci' > 0
				
				replace `tmodeles'  = ln(0.00001) if `modeles' != . & `modeles' == 0
				replace `tmodellci' = ln(0.00001) if `modellci' != . & `modellci' == 0
				replace `tmodeluci' = ln(0.00001) if `modeluci' != . & `modeluci' == 0
				 
				replace `modeles' = `tmodeles'
				replace `modellci' = `tmodellci'
				replace `modeluci' = `tmodeluci'
			}
		}
		qui summ `lci', detail
		local DXmin = r(min)
		
		qui summ `uci', detail
		local DXmax = r(max)
		
		//smooth: the axis covers the model-based CIs too (min/max ignore missing values)
		if "`smooth'" != "" {
			qui summ `modellci'
			local DXmin = min(`DXmin', r(min))
			qui summ `modeluci'
			local DXmax = max(`DXmax', r(max))
		}
		
		if "`DXmax'" == "." & "`DXmin'" != "" {
			if `DXmin' < 0 {
				local DXmax = - `DXmin'
			}
		}  
		
		/*
		if "`DXmax'" != "" & "`DXmin'" == "" {
			if `DXmax' > 1 {
				local DXmin = 0
			}
			else {
			}
		}
		*/
		
		if "`xlabel'" != "" {
			if "`logscale'" != "" {
				*local DXmin = ln(max(min(`xlabel'), 0.00001))
				local DXmin = ln(max(`xlabel'))
				local DXmax = ln(max(`xlabel'))
			}
			else{
				local DXmin = min(`xlabel')
				local DXmax = max(`xlabel')
			}
		}
		if "`xlabel'"=="" {
			*local xlabel "`DXmin', `DXmax'"
			
			if `DXmin' < 0 {
				local xlabel "`DXmin', 0, `DXmax'"
			}
			else {
				if `DXmax' > 1 {
					local xlabel "0, 1, `DXmax'"
				}
				else {
					local xlabel "0, `DXmax'"
				}
			}
		}

		local lblcmd ""
		tokenize "`xlabel'", parse(",")
		while "`1'" != ""{
			if "`1'" != ","{
				local lbl = string(`1',"%7.3g")
				if "`logscale'" != "" {
					*local val = ln(max(`1', 0.00001))
					
					if "`1'" == "0" {
						local val = ln(`=10^(-`dp')')
					}
					else {
						local val = ln(`1')
					}
				}
				else {
					local val = `1'
				}

				local lblcmd `lblcmd' `val' "`lbl'"
			}
			mac shift
		}
		
		if "`xtick'" == ""{
			local xtick = "`xlabel'"
		}

		local xtick2 = ""
		tokenize "`xtick'", parse(",")
		while "`1'" != ""{
			if "`1'" != ","{
				if "`logscale'" != "" {
					*local val = ln(max(`1', 0.00001))
					
					if "`1'" == "0" {
						local val = ln(`=10^(-`dp')')
					}
					else {
						local val = ln(`1')
					}
				}
				else {
					local val = `1'
				}
				local xtick2 = "`xtick2' " + string(`val')
			}
			if "`1'" == ","{
				local xtick2 = "`xtick2'`1'"
			}
			mac shift
		}
		local xtick = "`xtick2'"
		
		local DXmin = (min(`xtick',`DXmin'))
		local DXmax = (max(`xtick',`DXmax'))
		
		*local DXmin= (min(`xlabel',`xtick',`DXmin'))
		*local DXmax= (max(`xlabel',`xtick',`DXmax'))

		local DXwidth = `DXmax'-`DXmin'
	} // END QUI


	/*==================================== COLUMNS   ================================================*/
	qui {	// KEEP QUIET UNTIL AFTER DIAMONDS
			
		// DOUBLE LINE OPTION
		if "`double'" != "" & ("`lcols'" != "" | "`rcols'" != ""){
			replace `expand' = 1
			replace `expand' = 2 if `use' == 1
			expand `expand'
			sort `id' `use'
			bys `id' : gen `index' = _n
			sort  `id' `use' `index'
			egen `newid' = group(`id' `index')
			replace `id' = `newid'
			drop `newid'
			
			replace `use' = 1 if `index' == 2
			replace `es' = . if `index' == 2
			replace `lci' = . if `index' == 2
			replace `uci' = . if `index' == 2
			replace `estText' = "" if `index' == 2			

			foreach var of varlist `lcols' `rcols' {
			   cap confirm string var `var'
			   if _rc == 0 {				
					tempvar length words tosplit splitwhere best
					gen `splitwhere' = 0
					gen `best' = .
					gen `length' = length(`var')
					summ `length', det
					gen `words' = wordcount(`var')
					gen `tosplit' = 1 if `length' > r(max)/2+1 & `words' >= 2
					summ `words', det
					local max = r(max)
					forvalues i = 1/`max'{
						replace `splitwhere' = strpos(`var', word(`var',`i')) ///
						 if abs( strpos(`var',word(`var',`i')) - length(`var')/2 ) < `best' ///
						 & `tosplit' == 1
						replace `best' = abs(strpos(`var',word(`var',`i')) - length(`var')/2) ///
						 if abs(strpos(`var',word(`var',`i')) - length(`var')/2) < `best' 
					}

					replace `var' = substr(`var',1,(`splitwhere'-1)) if (`tosplit' == 1) & (`index' == 1)
					replace `var' = substr(`var',`splitwhere',length(`var')) if (`tosplit' == 1) & (`index' == 2)
					replace `var' = "" if (`tosplit' != 1) & (`index' == 2) & (`use' == 1)
					drop `length' `words' `tosplit' `splitwhere' `best'
			   }
			   if _rc != 0{
				replace `var' = . if (`index' == 2) & (`use' == 1)
			   }
			}
		}
				
		local maxline = 1
		
		//two-row headings: hdst_<side><i> = 1 first, 2 second column of a pair (same variable, two arms), 0 otherwise;
		//hdnl_<side><i> = number of title lines of the column
		local hdpairs = 0

		if "`lcols'" != "" {
			tokenize "`lcols'"
			local lcolsN = 0

			while "`1'" != "" {
				cap confirm var `1'
				if _rc!=0  {
					di in re "Variable `1' not defined"
					exit _rc
				}
				local lcolsN = `lcolsN' + 1
				tempvar left`lcolsN' leftLB`lcolsN' leftWD`lcolsN'
				
				local hdst_left`lcolsN' = 0
				local hdthis : char `1'[metapreg_hdvar]
				local hdnext
				if "`2'" != "" local hdnext : char `2'[metapreg_hdvar]
				if "`hdthis'" != "" {
					local hdprev = 0
					if `lcolsN' > 1 local hdprev = `hdst_left`=`lcolsN' - 1''
					if `hdprev' == 1 local hdst_left`lcolsN' = 2
					else if "`hdnext'" == "`hdthis'" {
						local hdst_left`lcolsN' = 1
						local ++hdpairs
					}
				}
				cap confirm string var `1'
				if _rc == 0{
					gen str `leftLB`lcolsN'' = `1'
				}
				if _rc != 0{
					cap decode `1', gen(`leftLB`lcolsN'')
					if _rc != 0{
						local f: format `1'
						gen str `leftLB`lcolsN'' = string(`1', "`f'")
						replace `leftLB`lcolsN'' = "" if `leftLB`lcolsN'' == "."
					}
				}
				replace `leftLB`lcolsN'' = "" if (`use' != 1) & (`lcolsN' != 1)
				local colName: variable label `1'
				if "`colName'"==""{
					local colName = "`1'"
				}
				//pair: the arm is the column title (at most 3 lines, the variable goes above it)
				local hdmax = 4
				if `hdst_left`lcolsN'' > 0 {
					local colName : char `1'[metapreg_hdarm]
					local hdmax = 3
				}

				// WORK OUT IF TITLE IS BIGGER THAN THE VARIABLE
				// SPREAD OVER UP TO FOUR LINES IF NECESSARY
				local titleln = length("`colName'")
				tempvar tmpln
				gen `tmpln' = length(`leftLB`lcolsN'')
				qui summ `tmpln' if `use' == 1
				local otherln = r(max)
				drop `tmpln'
				// NOW HAVE LENGTH OF TITLE AND MAX LENGTH OF VARIABLE
				local spread = int(`titleln'/`otherln') + 1
				if `spread' > 4{
					local spread = 4
				}
				local line = 1
				local end = 0
				gettoken now remain : colName
				
				//study column: lines filled up to the width of the study names (at least 20 characters; without other
				//left columns also the width of the summary labels), at most 4 lines
				if `lcolsN' == 1 {
					tempvar hdlen
					gen `hdlen' = length(`leftLB1')
					if "`2'" == "" qui summ `hdlen' if inlist(`use', 1, 2, 4, 5)
					else qui summ `hdlen' if `use' == 1
					local hdroom = max(20, r(max))
					drop `hdlen'
					local hdtext "`now'"
					gettoken now remain : remain
					while "`now'" != "" {
						if length("`hdtext' `now'") > `hdroom' & `line' < 4 {
							replace `leftLB1' = `leftLB1' + " " + "`hdtext'" in `line'
							local ++line
							local hdtext "`now'"
						}
						else local hdtext "`hdtext' `now'"
						gettoken now remain : remain
					}
					replace `leftLB1' = `leftLB1' + " " + "`hdtext'" in `line'
					local end = 1
				}

				while `end' == 0 {
					replace `leftLB`lcolsN'' =  `leftLB`lcolsN'' + " " + "`now'" in `line' 
					
					gettoken now remain : remain
					//last line: the rest of the title, no words are lost
					if `line' == `hdmax' & "`now'" != "" {
						replace `leftLB`lcolsN'' = `leftLB`lcolsN'' + " " + "`now' `remain'" in `line'
					}
					if ("`now'" == "") | (`line' == `hdmax') {
						local end = 1
					}
					if length("`remain'") > `titleln'/`spread' {
						if `end' == 0 {
							local line = `line' + 1
						}
					}
				}
				local hdnl_left`lcolsN' = `line'
				if `line' > `maxline' {
					local maxline = `line'
				}
				mac shift
			}
		}
		
		if "`rcols'" != "" {
			foreach rcol of local rcols {
				cap confirm str `rcol'
				if _rc == 0 {
					replace `rcol' = "" if (`use' != 1)
				}
				else {
					replace `rcol' = . if (`use' != 1)
				}
			}
		}
		
		if "`wt'" == "" {
			local rcols = "`wtText'" + " " + "`rcols'"
			label var `wtText' "% Weight"
		}
		
		if "`smooth'" !=""  {
			local rcols = "`modelestText'" + " " + "`rcols'"
			label var `modelestText' "Smooth Est (`level'% CI)"
		}
		
		if "`stats'" == "" {
			local rcols = "`estText'" + " " +  "`rcols'"
			label var `estText' "`sumstat' (`level'% CI)"
		}	

		tempvar extra
		gen `extra' = " "
		label var `extra' " "
		local rcols = "`rcols' `extra'"

		local rcolsN = 0
		if "`rcols'" != "" {
			tokenize "`rcols'"
			local rcolsN = 0
			
			while "`1'" != ""{
				cap confirm var `1'
				if _rc!=0  {
					di in re "Variable `1' not defined"
					exit _rc
				}
				local rcolsN = `rcolsN' + 1
				tempvar right`rcolsN' rightLB`rcolsN' rightWD`rcolsN'
				
				local hdst_right`rcolsN' = 0
				local hdthis : char `1'[metapreg_hdvar]
				local hdnext
				if "`2'" != "" local hdnext : char `2'[metapreg_hdvar]
				if "`hdthis'" != "" {
					local hdprev = 0
					if `rcolsN' > 1 local hdprev = `hdst_right`=`rcolsN' - 1''
					if `hdprev' == 1 local hdst_right`rcolsN' = 2
					else if "`hdnext'" == "`hdthis'" {
						local hdst_right`rcolsN' = 1
						local ++hdpairs
					}
				}
				cap confirm string var `1'
				if _rc == 0{
					gen str `rightLB`rcolsN'' = `1'
				}
				if _rc != 0{
					local f: format `1'
					gen str `rightLB`rcolsN'' = string(`1', "`f'")
					replace `rightLB`rcolsN'' = "" if `rightLB`rcolsN'' == "."
				}
								
				local colName: variable label `1'
				if "`colName'"==""{
					local colName = "`1'"
				}
				//pair: the arm is the column title (at most 3 lines, the variable goes above it)
				local hdmax = 4
				if `hdst_right`rcolsN'' > 0 {
					local colName : char `1'[metapreg_hdarm]
					local hdmax = 3
				}

				// WORK OUT IF TITLE IS BIGGER THAN THE VARIABLE
				// SPREAD OVER UP TO FOUR LINES IF NECESSARY
				local titleln = length("`colName'")
				tempvar tmpln
				gen `tmpln' = length(`rightLB`rcolsN'')
				qui summ `tmpln' if `use' == 1
				local otherln = r(max)
				drop `tmpln'
				
				// NOW HAVE LENGTH OF TITLE AND MAX LENGTH OF VARIABLE
				local spread = int(`titleln'/`otherln')+1
				if `spread' > 4{
					local spread = 4
				}

				local line = 1
				local end = 0

				gettoken now remain : colName
				while `end' == 0 {
					replace `rightLB`rcolsN'' = `rightLB`rcolsN'' + " " + "`now'" in `line'
					gettoken now remain : remain
					//last line: the rest of the title, no words are lost
					if `line' == `hdmax' & "`now'" != "" {
						replace `rightLB`rcolsN'' = `rightLB`rcolsN'' + " " + "`now' `remain'" in `line'
					}

					if ("`now'" == "") | (`line' == `hdmax') {
						local end = 1
					}
					if  length("`remain'") > `titleln'/`spread' {
						if `end' == 0 {
							local line = `line' + 1
						}
					}
				}
				local hdnl_right`rcolsN' = `line'
				if `line' > `maxline'{
					local maxline = `line'
				}
				mac shift
			}
		}

		//with two-row headings all titles stand on the last title row; the variable goes on the row above its arms
		if `hdpairs' > 0 {
			foreach s in left right {
				local hdn = cond("`s'" == "left", `lcolsN', `rcolsN')
				forvalues i = 1/`hdn' {
					if `hdst_`s'`i'' > 0 local maxline = max(`maxline', `hdnl_`s'`i'' + 1)
				}
			}
			foreach s in left right {
				local hdn = cond("`s'" == "left", `lcolsN', `rcolsN')
				forvalues i = 1/`hdn' {
					local hdshift = `maxline' - `hdnl_`s'`i''
					if `hdshift' > 0 {
						forvalues l = `maxline'(-1)1 {
							if `l' > `hdshift' replace ``s'LB`i'' = ``s'LB`i''[`=`l' - `hdshift''] in `l'
							else replace ``s'LB`i'' = "" in `l'
						}
					}
				}
			}
		}

		// now get rid of extra title rows if they weren't used
		if `maxline'==3 {
			drop in 4	
		}
		if `maxline'==2 {
			drop in 3/4 
		}
		if `maxline'==1 {
			drop in 2/4 
		}
				
		egen `newid' = group(`id')
		replace `id' = `newid'
		drop `newid'
		
		
		if "`compabs'" != "" {
			summ `id' if `use'==1 & `groupvar'==1

			local startg1 = r(min)
			local stopg1 = r(max)
			drop if (`use' == 0 | `use' == -2) & (_n > `startg1' & _n!=_N)

			egen `newid' = group(`id')
			replace `id' = `newid'
			drop `newid'

			bys `groupvar' : egen `gid' =seq() if `use'==1 | `use'==2
			replace `gid' = `gid' + `startg1' - 1
			replace `id' = `gid' if `gid'!=.
			sort `id' `groupvar'
			
			cap drop `expand'
			cap gen `expand' = 1 + 2*(`id'[_n]==`id'[_n-1])

			expand `expand', gen(`expanded')
			gsort `id' `expanded' `groupvar'

			replace `id' = _n
			
			replace `use' = 3 if `expanded' //blanks
			
			sort `expanded' `gid' `id'
			
			by `expanded' `gid': egen `order' = seq() if !`expanded' & `gid' != .
			replace `id' = `id' + 0.75 if `order' == 2
			
			sort `id'
			replace `id' = `id' + 0.75 if _n == 2
		
		}
		
		if "`compabs'" != "" {
			local borderline = `maxline' + 1.5
		}
		else {
			local borderline = `maxline' + 0.75
		}
		 
		local leftWDtot = 0
		local rightWDtot = 0
		local leftWDtotNoTi = 0

		forvalues i = 1/`lcolsN'{
			getlen `leftLB`i'' `leftWD`i''
			qui summ `leftWD`i'' if `use' != 5 	// DON'T INCLUDE OVERALL STATS AT THIS POINT
			local maxL = r(max)
			local hdwd_left`i' = `maxL'
		}
		forvalues i = 1/`rcolsN'{
			getlen `rightLB`i'' `rightWD`i''
			qui summ `rightWD`i'' if  `use' != 5
			local hdwd_right`i' = r(max)
		}
		//two-row headings: space after each arm column; a heading wider than its two columns widens them. The variable
		//label is the heading when it fits over the two columns, otherwise the variable name
		local hdgap : _length "00"
		if `hdpairs' > 0 {
			foreach s in left right {
				local hdn = cond("`s'" == "left", `lcolsN', `rcolsN')
				forvalues i = 1/`hdn' {
					if `hdst_`s'`i'' != 1 continue
					local j = `i' + 1
					local hdwd_`s'`i' = `hdwd_`s'`i'' + `hdgap'
					local hdwd_`s'`j' = `hdwd_`s'`j'' + `hdgap'
					local hdspan = `hdwd_`s'`i'' + `hdwd_`s'`j'' - `hdgap'
					local hdcol : word `i' of ``=substr("`s'", 1, 1)'cols'
					local hdtop_`s'`i' : char `hdcol'[metapreg_hdlab]
					local hdtopw : _length "`hdtop_`s'`i''"
					if `hdtopw' > `hdspan' {
						local hdtop_`s'`i' : char `hdcol'[metapreg_hdname]
						local hdtopw : _length "`hdtop_`s'`i''"
					}
					if `hdtopw' > `hdspan' {
						local hdwd_`s'`i' = `hdwd_`s'`i'' + (`hdtopw' - `hdspan')/2
						local hdwd_`s'`j' = `hdwd_`s'`j'' + (`hdtopw' - `hdspan')/2
					}
				}
			}
		}
		forvalues i = 1/`lcolsN'{
			local maxL = `hdwd_left`i''
			local leftWDtotNoTi = `leftWDtotNoTi' + `maxL'
			replace `leftWD`i'' = `maxL'
		}
		tempvar titleLN				// CHECK IF OVERALL LENGTH BIGGER THAN REST OF LCOLS
		getlen `leftLB1' `titleLN'	
		qui summ `titleLN' if `use' == 5
		local leftWDtot = max(`leftWDtotNoTi', r(max))

		forvalues i = 1/`rcolsN'{
			replace `rightWD`i'' = `hdwd_right`i''
			local rightWDtot = `rightWDtot' + `hdwd_right`i''
		}
		// CHECK IF NOT WIDE ENOUGH (I.E., OVERALL INFO TOO WIDE)
		// LOOK FOR EDGE OF DIAMOND summ `lci' if `use' == ...

		tempvar maxLeft
		getlen `leftLB1' `maxLeft'
		qui count if `use' == 2 | `use' == 4 | `use' == 5 
		if r(N) > 0 {
			summ `maxLeft' if `use' == 2 | `use' == 4 | `use' == 5 	// NOT TITLES THOUGH!
			local max = r(max)
			if `max' > `leftWDtotNoTi'{
				// WORK OUT HOW FAR INTO PLOT CAN EXTEND
				// WIDTH OF LEFT COLUMNS AS FRACTION OF WHOLE GRAPH
				local x = `leftWDtot'*(`astext'/100)/(`leftWDtot'+`rightWDtot')
				tempvar y
				// SPACE TO LEFT OF DIAMOND WITHIN PLOT (FRAC OF GRAPH)
				gen `y' = ((100-`astext')/100)*(`lci'-`DXmin') / (`DXmax'-`DXmin') 
				qui summ `y' if `use' == 2 | `use' == 4 | `use' == 5
				local extend = 1*(r(min)+`x')/`x'
				local leftWDtot = max(`leftWDtot'/`extend',`leftWDtotNoTi') // TRIM TO KEEP ON SAFE SIDE
													// ALSO MAKE SURE NOT LESS THAN BEFORE!
			}
		}
		local LEFT_WD = `leftWDtot'
		local RIGHT_WD = `rightWDtot'
		
		local textWD = (`DXwidth'*(`astext'/(100-`astext'))) /(`leftWDtot' + `rightWDtot')
		
		local AXmin = `DXmin' - 0.05*(`DXmax' - `DXmin') - `leftWDtot'*`textWD'
		forvalues i = 1/`lcolsN'{
			gen `left`i'' = `DXmin' - 0.05*(`DXmax' - `DXmin') - `leftWDtot'*`textWD'
			local leftWDtot = `leftWDtot'-`leftWD`i''
		}

		gen `right1' = `DXmax' + 0.05*(`DXmax' - `DXmin')
		forvalues i = 2/`rcolsN'{
			local r2 = `i' - 1
			gen `right`i'' = `right`r2'' + `rightWD`r2''*`textWD'
		}

		*local AXmin = `left1'
		local AXmax = `DXmax' + `rightWDtot'*`textWD'

		//two-row headings: the variable, centred over its two arm columns
		local headCommands
		if `hdpairs' > 0 {
			foreach s in left right {
				local hdn = cond("`s'" == "left", `lcolsN', `rcolsN')
				forvalues i = 1/`hdn' {
					if `hdst_`s'`i'' != 1 continue
					local j = `i' + 1
					local hdy = `maxline' - max(`hdnl_`s'`i'', `hdnl_`s'`j'')
					local hdx = ``s'`i''[1] + `textWD'*(`hdwd_`s'`i'' + `hdwd_`s'`j'' - `hdgap')/2
					local headCommands `"`headCommands' (scatteri `hdy' `hdx' "`hdtop_`s'`i''", msymbol(i) mlabcolor(black) mlabpos(0) mlabsize(`texts'))"'
				}
			}
		}

		// DIAMONDS 
		tempvar DIAMleftX DIAMrightX DIAMbottomX DIAMtopX DIAMleftY1 DIAMrightY1 DIAMleftY2 DIAMrightY2 DIAMbottomY DIAMtopY
		
		//Complete diamond
		gen `DIAMleftX'   = `lci' if `use' == 2 | `use' == 5 
		gen `DIAMleftY1'  = `id' if (`use' == 2 | `use' == 5) 
		gen `DIAMleftY2'  = `id' if (`use' == 2 | `use' == 5) 
		
		gen `DIAMrightX'  = `uci' if (`use' == 2 | `use' == 5)
		gen `DIAMrightY1' = `id' if (`use' == 2 | `use' == 5)
		gen `DIAMrightY2' = `id' if (`use' == 2 | `use' == 5)
		
		gen `DIAMbottomY' = `id' - 0.4 if (`use' == 2 | `use' == 5)
		gen `DIAMtopY' 	  = `id' + 0.4 if (`use' == 2 | `use' == 5)
		gen `DIAMtopX'    = `es' if (`use' == 2 | `use' == 5)
		
		//Incomplete diamonds
		replace `DIAMleftX' = `DXmin' if (`lci' < `DXmin' ) & (`use' == 2 | `use' == 5) //cut the left side to the left limit
		replace `DIAMleftX' = . if (`es' < `DXmin' ) & (`use' == 2 | `use' == 5) //miss it if outside limit
		replace `DIAMleftX' = . if (`df' < 2) & (`use' == 2 | `use' == 5)  //miss it if one study
		
		replace `DIAMleftY1' = `id' + 0.4*(abs((`DXmin' -`lci')/(`es'-`lci'))) if (`lci' < `DXmin' ) & (`use' == 2 | `use' == 5) 
		replace `DIAMleftY1' = . if (`es' < `DXmin' ) & (`use' == 2 | `use' == 5) //miss it if outside limit
	
		replace `DIAMleftY2' = `id' - 0.4*( abs((`DXmin' -`lci')/(`es'-`lci')) ) if (`lci' < `DXmin' ) & (`use' == 2 | `use' == 5) 
		replace `DIAMleftY2' = . if (`es' < `DXmin' ) & (`use' == 2 | `use' == 5) 
		
		//Cutting the right side 
		replace `DIAMrightX' = `DXmax' if (`uci' > `DXmax' ) & (`use' == 2 | `use' == 5) 
		replace `DIAMrightX' = . if (`es' > `DXmax' ) & (`use' == 2 | `use' == 5) 
		
		//If one study, no diamond
		replace `DIAMrightX' = . if (`df' == 1) & (`use' == 2 | `use' == 5) 
	
		replace `DIAMrightY1' = `id' + 0.4*( abs((`uci'-`DXmax' )/(`uci'-`es')) ) if (`uci' > `DXmax' ) & (`use' == 2 | `use' == 5) 
		replace `DIAMrightY1' = . if (`es' > `DXmax' ) & (`use' == 2 | `use' == 5) 

		replace `DIAMrightY2' = `id' - 0.4*( abs((`uci'-`DXmax' )/(`uci'-`es')) ) if (`uci' > `DXmax' ) & (`use' == 2 | `use' == 5) 
		replace `DIAMrightY2' = . if (`es' > `DXmax' ) & (`use' == 2 | `use' == 5) 
		
		//Upper limit missing (not estimable or too large): cut at the axis at full height (the limit of the formula above)
		replace `DIAMrightY1' = `id' + 0.4 if (`uci' == .) & (`lci' != .) & (`es' <= `DXmax') & (`use' == 2 | `use' == 5)
		replace `DIAMrightY2' = `id' - 0.4 if (`uci' == .) & (`lci' != .) & (`es' <= `DXmax') & (`use' == 2 | `use' == 5)
			
		
		replace `DIAMbottomY' = `id' - 0.4*( abs((`uci'-`DXmin' )/(`uci'-`es')) ) if (`es' < `DXmin' ) & (`use' == 2 | `use' == 5) & (abs((`uci'-`DXmin' )/(`uci'-`es')) < 1)
		replace `DIAMbottomY' = `id' - 0.4*( abs((`DXmax' -`lci')/(`es'-`lci')) ) if (`es' > `DXmax' ) & (`use' == 2 | `use' == 5) & abs((`DXmax' -`lci')/(`es'-`lci')) < 1

		replace `DIAMtopY' = `id' + 0.4*( abs((`uci'-`DXmin' )/(`uci'-`es')) ) if (`es' < `DXmin' ) & (`use' == 2 | `use' == 5) & (abs((`uci'-`DXmin' )/(`uci'-`es')) < 1)
		replace `DIAMtopY' = `id' + 0.4*( abs((`DXmax' -`lci')/(`es'-`lci')) ) if (`es' > `DXmax' ) & (`use' == 2 | `use' == 5) & (abs((`DXmax' -`lci')/(`es'-`lci')) < 1)
		
		
		replace `DIAMtopX' = `DXmin'  if (`es' < `DXmin' ) & (`use' == 2 | `use' == 5) 
		replace `DIAMtopX' = `DXmax'  if (`es' > `DXmax' ) & (`use' == 2 | `use' == 5) 
		replace `DIAMtopX' = . if ((`uci' < `DXmin' ) | (`lci' > `DXmax' )) & (`use' == 2 | `use' == 5) //miss it if outside limit
		
		gen `DIAMbottomX' = `DIAMtopX'
	} // END QUI
	
	if "`compabs'" != "" {
		tempvar strgroupvar 
		decode `groupvar', gen(`strgroupvar')
	}
	forvalues i = 1/`lcolsN'{
		if "`compabs'" != "" {
			qui replace `leftLB`i'' = "" if (`expanded')
			if `i'==1 {
				qui replace `leftLB`i'' = "" if (`order' == 2 & `use'==1) | (`use' == -2 & `id' == `=`startg1'-1')
				qui replace `leftLB`i'' = "Summary: " + "`groupvar'" + " = " + `strgroupvar' if `use'==2
			}
		}
		local lcolCommands`i' "(scatter `id' `left`i'', msymbol(none) mlabel(`leftLB`i'') mlabcolor(black) mlabpos(3) mlabsize(`texts'))"
	}

	forvalues i = 1/`rcolsN' {
		if "`compabs'" != "" {
			qui replace `rightLB`i'' = "" if (`expanded') 
		}
		local rcolCommands`i' "(scatter `id' `right`i'', msymbol(none) mlabel(`rightLB`i'') mlabcolor(black) mlabpos(3) mlabsize(`texts'))"
	}
	
	if `"`diamopts'"' == "" {
		local diamopts "lcolor(red)"
	}
	else {
		if strpos(`"`diamopts'"',"hor") != 0 | strpos(`"`diamopts'"',"vert") != 0 {
			di as error "Options horizontal/vertical not allowed in diamopts()"
			exit
		}
		if strpos(`"`diamopts'"',"con") != 0{
			di as error "Option connect() not allowed in diamopts()"
			exit
		}
		if strpos(`"`diamopts'"',"lp") != 0{
			di as error "Option lpattern() not allowed in diamopts()"
			exit
		}
		local diamopts `"`diamopts'"'
	}
	
	if "`compabs'" != "" {
		local diamopts0 "lcolor("40 40 85")"
		local diamopts1 "lcolor("163 100 249")"
	}
	
	//Box options
	if "`box'" == "" {
		local iw = "[aw = _WT]"
		if `"`boxopts'"' != "" & strpos(`"`boxopts'"',"msy") == 0{
			local boxopts = `"`boxopts' msymbol(square)"' 
		}
		if `"`boxopts'"' != "" & strpos(`"`boxopts'"',"msi") == 0{
			local boxopts = `"`boxopts' msize(0.5)"' 
		}
		if `"`boxopts'"' != "" & strpos(`"`boxopts'"',"mco") == 0{
			local boxopts = `"`boxopts' mcolor("180 180 180")"' 
		}
		if `"`boxopts'"' == "" {
			local boxopts "msymbol(square) msize(.5) mcolor("180 180 180")"
		}
		else{
			local boxopts `"`boxopts'"'
		}
	}
	if ("`box'" != "") {
		local boxopts "msymbol(none)"
		local iw
	}
	
	//Comparative, abs: CIs, points and arrows in the colour of the arm (as the diamonds and the legend), unless the
	//user gives a colour. With smooth the observed CIs stay grey and the smooth ones carry the colours.
	local armci = 0
	local armpoint = 0
	local armarrow = 0
	local userarrow `"`arrowopts'"'
	if "`compabs'" != "" & "`smooth'" == "" {
		local armci = strpos(`"`ciopts'"', "lc") == 0
		local armpoint = strpos(`"`pointopts'"', "mc") == 0
		local armarrow = strpos(`"`arrowopts'"', "mc") == 0
		local armciopts `"`ciopts'"'
		local armarrowopts `"`arrowopts'"'
	}
	
	//Point options
	if "`smooth'" != "" {
		local pointsymbol "msymbol(Oh)"
		local pointcolor "mcolor("128 128 128")"
		local pointsize "msize(small)"
	}
	else {
		local pointsymbol "msymbol(O)"
		local pointcolor "mcolor("0 0 0")"
		local pointsize "msize(vsmall)"
	}
	
	if `"`pointopts'"' != "" & strpos(`"`pointopts'"',"msy") == 0 {
		local pointopts = `"`pointopts' `pointsymbol'"' 
	}
	if `"`pointopts'"' != "" & strpos(`"`pointopts'"',"ms") == 0 {
		local pointopts = `"`pointopts' `pointsize'"' 
	}
	if `"`pointopts'"' != "" & strpos(`"`pointopts'"',"mc") == 0 {
		local pointopts = `"`pointopts' `pointcolor'"' 
	}
	if `"`pointopts'"' == "" {
		local pointopts `"`pointsymbol' `pointsize' `pointcolor'"'
	}
	else{
		local pointopts `"`pointopts'"'
	}
	
	if `armpoint' {
		//the last mcolor() given is the one used
		local pointopts0 `"`pointopts' mcolor("40 40 85")"'
		local pointopts1 `"`pointopts' mcolor("163 100 249")"'
	}
	
	//Smooth Point options

	if `"`smoothpointopts'"' == "" {
		local smoothpointopts "msymbol(D) msize(vsmall) mcolor("0 0 0")"
		if "`compabs'" != "" {
			local smoothpointopts0 "msymbol(D) msize(vsmall) mcolor("40 40 85")"
			local smoothpointopts1 "msymbol(D) msize(vsmall) mcolor("163 100 249")"
		}
	}
	else {
		local smoothpointopts `"`smoothpointopts'"'
	}
	
	// CI options
	if `"`ciopts'"' == "" {
		
		if "`smooth'" != "" {
			local ciopts = `"`ciopts' lwidth(1.25) lcolor(gs13)"'
		}
		else {
			local ciopts = `"`ciopts' lcolor("0 0 0")"' 	
		}
	}
	else {
		if strpos(`"`ciopts'"',"hor") != 0 | strpos(`"`ciopts'"',"vert") != 0{
			di as error "Options horizontal/vertical not allowed in ciopts()"
			exit
		}
		if strpos(`"`ciopts'"',"con") != 0{
			di as error "Option connect() not allowed in ciopts()"
			exit
		}
		if strpos(`"`ciopts'"',"lp") != 0 {
			di as error "Option lpattern() not allowed in ciopts()"
			exit
		}		
		local ciopts `"`ciopts'"'
	}
	//Smooth ci
	if `"`smoothciopts'"' == "" {
		local smoothciopts "lcolor("0 0 0")"
		
		if "`compabs'" != "" {
			local smoothciopts0 "lcolor("40 40 85")"
			local smoothciopts1 "lcolor("163 100 249")"
		}
	}
	else {
		if strpos(`"`smoothciopts'"',"hor") != 0 | strpos(`"`smoothciopts'"',"vert") != 0{
			di as error "Options horizontal/vertical not allowed in ciopts()"
			exit
		}
		if strpos(`"`smoothciopts'"',"con") != 0{
			di as error "Option connect() not allowed in ciopts()"
			exit
		}
		if strpos(`"`smoothciopts'"',"lp") != 0 {
			di as error "Option lpattern() not allowed in ciopts()"
			exit
		}
		if strpos(`"`smoothciopts'"',"lw") == 0 {
				local smoothciopts = `"`smoothciopts' lwidth(.5)"' 
		}

		local smoothciopts `"`smoothciopts'"'
	}
	
	// Arrow options
	if `"`arrowopts'"' == "" {
		if "`smooth'" != "" {
			local arrowopts "mcolor(red) lstyle(none)"
			
			if "`compabs'" != "" {
				local arrowopts0 "mcolor("0 0 0") lstyle(none)"
				local arrowopts1 "mcolor("255 127 0") lstyle(none)"
			}
		}
		else {
			local arrowopts "mcolor("0 0 0") lstyle(none)"
		}
	}
	else {
		local forbidden "connect horizontal vertical lpattern lwidth lcolor lsytle"
		foreach option of local forbidden {
			if strpos(`"`arrowopts'"',"`option'")  != 0 {
				di as error "Option `option'() not allowed in arrowopts()"
				exit
			}
		}
		if `"`arrowopts'"' != "" & strpos(`"`arrowopts'"',"mc") == 0{
			local arrowopts = `"`arrowopts' mcolor("0 0 0")"' 
		}
		local arrowopts `"`arrowopts' lstyle(none)"'
	}

	if `armci' {
		local ciopts0 `"`armciopts' lcolor("40 40 85")"'
		local ciopts1 `"`armciopts' lcolor("163 100 249")"'
	}
	if `armarrow' {
		local arrowopts0 `"`armarrowopts' mcolor("40 40 85") lstyle(none)"'
		local arrowopts1 `"`armarrowopts' mcolor("163 100 249") lstyle(none)"'
	}

	// END GRAPH OPTS

	tempvar tempOv overrallLine ovMin ovMax h0Line
	
	if `"`olineopts'"' == "" {
		local olineopts "lwidth(thin) lcolor(red) lpattern(shortdash)"
	}
	qui summ `id'
	local DYmin = r(min)
	local DYmax = r(max) + 2
	
	qui summ `es' if `use' == 5 
	local overall = r(max)
	if `overall' > `DXmax' | `overall' < `DXmin' | "`ovline'" != "" {	// ditch if not on graph
		local overallCommand ""
	}
	else {
		local overallCommand `" (pci `=`DYmax'-2' `overall' `borderline' `overall', `olineopts') "'
	
	}
	if "`ovline'" != "" {
		local overallCommand ""
	}
	if "`subline'" != "" & "`groupvar'" != "" {
		local sublineCommand ""		
		
		qui levelsof `groupvar', local(codelevels)
		local nlevels : word count `r(levels)'
		
		foreach l of local codelevels {			
			qui summ `es' if `use' == 2  & `groupvar' == `l' 
			local tempSub`l' = r(mean)
			qui summ `id' if `use' == 1 & `groupvar' == `l'
			local subMax`l' = r(max) + 1
			local subMin`l' = r(min) - 2
			qui count if `use' == 1 & `groupvar' == `l' 
			if r(N) > 1 {
				local sublineCommand `" `sublineCommand' (pci `subMin`l'' `tempSub`l'' `subMax`l'' `tempSub`l'', `olineopts')"'
			}
		}
	}
	else {
		local sublineCommand ""
	}

	if `"`xline'"' != "" {
		tokenize "`xline'", parse(",")
		if "`logscale'" != "" {
			if "`1'" == "0" {
				local xlineval = ln(`=10^(-`dp')')
			}
			else {
				local xlineval = ln(`1')
			}
		}
		else {
			local xlineval = `1'
		}
		if "`3'" != "" {
			local xlineopts = "`3'"
		}
		else {
			local xlineopts = "lcolor(gs10)"
		}
		local xlineCommand `" (pci `=`DYmax'-2' `xlineval' `borderline' `xlineval', `xlineopts') "'
	}

	qui {
		//Generate indicator on direction of the off-scale arro
		tempvar rightarrow leftarrow biarrow noarrow rightlimit leftlimit offRhiY offRhiX offRloY offRloX offLloY offLloX offLhiY offLhiX
		gen `rightarrow' = 0
		gen `leftarrow' = 0
		gen `biarrow' = 0
		gen `noarrow' = 0
		
		//CIs entirely outside the axis: start and end of an arrow head at the edge (observed; smooth)
		local offlen = 0.02*(`DXmax' - `DXmin')
		tempvar offs offe
		gen `offs' = `DXmin' + `offlen' if (round(`uci', 0.001) < round(`DXmin' , 0.001)) & (`uci' != .) & (`use' == 1)
		gen `offe' = `DXmin' if `offs' != .
		replace `offe' = `DXmax' if (round(`lci', 0.001) > round(`DXmax' , 0.001)) & (`lci' != .) & (`use' == 1)
		replace `offs' = `DXmax' - `offlen' if (round(`lci', 0.001) > round(`DXmax' , 0.001)) & (`lci' != .) & (`use' == 1)
		if "`smooth'" != "" {
			tempvar smoffs smoffe
			gen `smoffs' = `DXmin' + `offlen' if (round(`modeluci', 0.001) < round(`DXmin' , 0.001)) & (`modeluci' != .) & (`use' == 1)
			gen `smoffe' = `DXmin' if `smoffs' != .
			replace `smoffe' = `DXmax' if (round(`modellci', 0.001) > round(`DXmax' , 0.001)) & (`modellci' != .) & (`use' == 1)
			replace `smoffs' = `DXmax' - `offlen' if (round(`modellci', 0.001) > round(`DXmax' , 0.001)) & (`modellci' != .) & (`use' == 1)
		}
		
		replace `rightarrow' = 1 if ///
			(round(`uci', 0.001) > round(`DXmax' , 0.001)) & ///
			(round(`lci', 0.001) >= round(`DXmin' , 0.001))  & ///
			(`use' == 1 | `use' == 4) & (`uci' != .) & (`lci' != .)
			
		replace `leftarrow' = 1 if ///
			(round(`lci', 0.001) < round(`DXmin' , 0.001)) & ///
			(round(`uci', 0.001) <= round(`DXmax' , 0.001)) & ///
			(`use' == 1 | `use' == 4) & (`uci' != .) & (`lci' != .)
		
		replace `biarrow' = 1 if ///
			(round(`lci', 0.001) < round(`DXmin' , 0.001)) & ///
			(round(`uci', 0.001) > round(`DXmax' , 0.001)) & ///
			(`use' == 1 | `use' == 4) & (`uci' != .) & (`lci' != .)
			
		replace `noarrow' = 1 if ///
			(`leftarrow' != 1) & (`rightarrow' != 1) & (`biarrow' != 1) & ///
			(`use' == 1 | `use' == 4) & (`uci' != .) & (`lci' != .)	

		replace `lci' = `DXmin'  if (round(`lci', 0.001) < round(`DXmin' , 0.001)) & (`use' == 1 | `use' == 4) 
		replace `uci' = `DXmax'  if (round(`uci', 0.001) > round(`DXmax' , 0.001)) & (`uci' !=.) & (`use' == 1 | `use' == 4) 
		
		//Upper bound not estimable
		replace `rightarrow' = 1 if  (`lci' !=.) & (`uci' ==.) & (`use' == 1 | `use' == 4) 
		replace `uci' = `DXmax'  if  (`lci' !=.) & (`uci' ==.) & (`use' == 1 | `use' == 4) 
		
		replace `lci' = . if (round(`uci', 0.001) < round(`DXmin' , 0.001)) & (`uci' !=. ) & (`use' == 1 | `use' == 4) 
		replace `uci' = . if (round(`lci', 0.001) > round(`DXmax' , 0.001)) & (`lci' !=. ) & (`use' == 1 | `use' == 4)
		replace `es' = . if (round(`es', 0.001) < round(`DXmin' , 0.001)) & (`use' == 1 | `use' == 4) 
		replace `es' = . if (round(`es', 0.001) > round(`DXmax' , 0.001)) & (`use' == 1 | `use' == 4) 

		if "`smooth'" != "" {		
			//model-based CIs beyond the axis: flagged before they are cut
			tempvar smright smleft smkeyobs smkeymod
			//upper limit missing (not estimable or too large): beyond the axis, as for the observed CIs
			replace `modeluci' = `DXmax' + 1 if (`modellci' != .) & (`modeluci' == .) & (`use' == 1)
			gen byte `smright' = (round(`modeluci', 0.001) > round(`DXmax' , 0.001)) & (`modeluci' != .) & (`modellci' != .) & (`use' == 1)
			gen byte `smleft' = (round(`modellci', 0.001) < round(`DXmin' , 0.001)) & (`modeluci' != .) & (`modellci' != .) & (`use' == 1)
			
			replace `modellci' = `DXmin'  if (round(`modellci', 0.001) < round(`DXmin' , 0.001)) & (`use' == 1) 
			replace `modeluci' = `DXmax'  if (round(`modeluci', 0.001) > round(`DXmax' , 0.001)) & (`modeluci' !=.) & (`use' == 1 ) 
			
			replace `modellci' = . if (round(`modeluci', 0.001) < round(`DXmin' , 0.001)) & (`modeluci' !=. ) & (`use' == 1 ) 
			replace `modeluci' = . if (round(`modellci', 0.001) > round(`DXmax' , 0.001)) & (`modellci' !=. ) & (`use' == 1 )
			replace `modeles' = . if (round(`modeles', 0.001) < round(`DXmin' , 0.001)) & (`use' == 1 ) 
			replace `modeles' = . if (round(`modeles', 0.001) > round(`DXmax' , 0.001)) & (`use' == 1 )
			
			//middle of the CIs: zero-length lines under the CIs, to make the legend keys
			gen `smkeyobs' = (`lci' + `uci')/2 if `use' == 1
			gen `smkeymod' = (`modellci' + `modeluci')/2 if `use' == 1
			//all CIs of a kind outside the axis: the key line sits under the arrow heads at the edge
			count if `smkeyobs' != .
			if r(N) == 0 replace `smkeyobs' = `offe'
			count if `smkeymod' != .
			if r(N) == 0 replace `smkeymod' = `smoffe'
		}
		
		//Prediction for a new study: its own row under the summary ("Prediction (new study)"): a small hollow diamond at
		//the median and lines from its edges out to the prediction limits
		tempvar PREDy PREDdl PREDdr PREDtop PREDbot
		gen `PREDy' = `id' if `use' == 4 & `lci' != . & `uci' != . & `es' != .
		local predhw = 0.012*(`DXmax' - `DXmin')
		gen `PREDdl' = `es' - `predhw' if `PREDy' != .
		gen `PREDdr' = `es' + `predhw' if `PREDy' != .
		gen `PREDtop' = `PREDy' + 0.3 if `PREDy' != .
		gen `PREDbot' = `PREDy' - 0.3 if `PREDy' != .
		qui count if `PREDy' != .
		if r(N) > 0 {
			local predcommand1 "(pcspike `PREDy' `lci' `PREDy' `PREDdl' if `PREDy' != . & `lci' < `PREDdl', `diamopts') (pcspike `PREDy' `PREDdr' `PREDy' `uci' if `PREDy' != . & `uci' > `PREDdr', `diamopts')"
			local predcommand2 "(pcspike `PREDy' `PREDdl' `PREDtop' `es' if `PREDy' != ., `diamopts') (pcspike `PREDtop' `es' `PREDy' `PREDdr' if `PREDy' != ., `diamopts') (pcspike `PREDy' `PREDdr' `PREDbot' `es' if `PREDy' != ., `diamopts') (pcspike `PREDbot' `es' `PREDy' `PREDdl' if `PREDy' != ., `diamopts')"
		}
		
		summ `id'
		local xaxislineposition = r(max)

		local xaxis "(pci `xaxislineposition' `DXmin' `xaxislineposition' `DXmax', lwidth(thin) lcolor(black))"
		/*Xaxis 1 title */
		local xaxistitlex `=(`DXmax' + `DXmin')*0.5'
		local xaxistitle  (scatteri `=`xaxislineposition' + 2.25' `xaxistitlex' "`sumstat'", msymbol(i) mlabcolor(black) mlabpos(0) mlabsize(`texts'))
		/*xticks*/
		local ticksx
		tokenize "`xtick'", parse(",")	
		while "`1'" != "" {
			if "`1'" != "," {
				local ticksx "`ticksx' (pci `xaxislineposition'  `1' 	`=`xaxislineposition'+.25' 	`1' , lwidth(thin) lcolor(black)) "
			}
			macro shift 
		}
		/*labels*/
		local xaxislabels
		tokenize `lblcmd'
		while "`1'" != ""{			
			local xaxislabels "`xaxislabels' (scatteri `=`xaxislineposition'+1' `1' "`2'", msymbol(i) mlabcolor(black) mlabpos(0) mlabsize(`texts'))"
			macro shift 2
		}
		if "`grid'" != "" {
			tempvar gridy gridxmax gridxmin
			
			gen `gridy' = `id' + 0.5
			gen `gridxmax' = `AXmax'
			gen `gridxmin' = `left1'
			local betweengrids "(pcspike `gridy' `gridxmin' `gridy' `gridxmax'  if `use' == 1 , lwidth(vvthin) lcolor(gs12))"	
		}		
	}	// end qui	
	/*===============================================================================================*/
	/*====================================  GRAPH    ================================================*/
	/*===============================================================================================*/
	//Smooth stats
	if "`smooth'" != "" {
		local xboxcenter "`modeles'"
		local smoothcommands1 "(pcspike `id' `modellci' `id' `modeluci' if `use' == 1 , `smoothciopts')"
		local smoothcommands2 "(scatter `id' `modeles' if `use' == 1 , `smoothpointopts')"
		
		if "`compabs'" != "" {
			local smoothcommands10 "(pcspike `id' `modellci' `id' `modeluci' if `use' == 1 & `groupvar'==1  , `smoothciopts0')"
			local smoothcommands11 "(pcspike `id' `modellci' `id' `modeluci' if `use' == 1 & `groupvar'==2 , `smoothciopts1')"
			
			local smoothcommands20 "(scatter `id' `modeles' if `use' == 1 & `groupvar'==1, `smoothpointopts0')"
			local smoothcommands21 "(scatter `id' `modeles' if `use' == 1 & `groupvar'==2, `smoothpointopts1')"
		}
	}
	else {
		local xboxcenter "`es'"
	}
	
	//Observed CI
	local cicommand "(pcspike `id' `lci' `id' `uci' if `use' == 1 , `ciopts')"
	if `armci' {
		local cicommand `"(pcspike `id' `lci' `id' `uci' if `use' == 1 & `groupvar'==1, `ciopts0') (pcspike `id' `lci' `id' `uci' if `use' == 1 & `groupvar'==2, `ciopts1')"'
	} 
	
	//Arrows (CI beyond the axis)
	local arrowcommand
	local arrowsets = cond(`armarrow', "0 1", "all")
	foreach k of local arrowsets {
		local arrowif
		local arrowk `"`arrowopts'"'
		if "`k'" != "all" {
			local arrowif "& `groupvar' == `=`k' + 1'"
			local arrowk `"`arrowopts`k''"'
		}
		local arrowcommand `"`arrowcommand' (pcarrow `id' `uci' `id' `lci' if `leftarrow' == 1 & `use' == 1 `arrowif', `arrowk')"'
		local arrowcommand `"`arrowcommand' (pcarrow `id' `lci' `id' `uci' if `rightarrow' == 1 & `use' == 1 `arrowif', `arrowk')"'
		local arrowcommand `"`arrowcommand' (pcbarrow `id' `lci' `id' `uci' if `biarrow' == 1 & `use' == 1 `arrowif', `arrowk')"'
		local arrowcommand `"`arrowcommand' (pcarrow `id' `offs' `id' `offe' if `offs' != . `arrowif', `arrowk')"'
	}
	
	//Arrows of the model-based CIs: in the colour of their line (arms in abs), smaller than those of the observed CIs;
	//what is given in arrowopts() comes last and is used
	if "`smooth'" != "" {
		local smsets = cond("`compabs'" != "", "1 2", "0")
		foreach k of local smsets {
			local smif
			local smcol "0 0 0"
			if `k' > 0 local smif "& `groupvar' == `k'"
			if `k' == 1 local smcol "40 40 85"
			if `k' == 2 local smcol "163 100 249"
			local smarrow `"msize(small) mcolor("`smcol'") `userarrow' lstyle(none)"'
			local arrowcommand `"`arrowcommand' (pcarrow `id' `modeluci' `id' `modellci' if `smleft' == 1 & `smright' == 0 `smif', `smarrow')"'
			local arrowcommand `"`arrowcommand' (pcarrow `id' `modellci' `id' `modeluci' if `smright' == 1 & `smleft' == 0 `smif', `smarrow')"'
			local arrowcommand `"`arrowcommand' (pcbarrow `id' `modellci' `id' `modeluci' if `smright' == 1 & `smleft' == 1 `smif', `smarrow')"'
			local arrowcommand `"`arrowcommand' (pcarrow `id' `smoffs' `id' `smoffe' if `smoffs' != . `smif', `smarrow')"'
		}
	}
	
	//Points
	local pointcommand `"(scatter `id' `es' if `use' == 1, `pointopts')"'
	if `armpoint' {
		local pointcommand `"(scatter `id' `es' if `use' == 1 & `groupvar' == 1, `pointopts0') (scatter `id' `es' if `use' == 1 & `groupvar' == 2, `pointopts1')"'
	}
	
	//Diamonds
	if "`compabs'" != "" {
		local diamondcommand11 "(pcspike `DIAMleftY1' `DIAMleftX' `DIAMtopY' `DIAMtopX' if (`use' == 2 & `groupvar'==1) , `diamopts0')"
		local diamondcommand12 " (pcspike `DIAMtopY' `DIAMtopX' `DIAMrightY1' `DIAMrightX' if (`use' == 2 & `groupvar'==1) , `diamopts0')"
		local diamondcommand13 " (pcspike `DIAMrightY2' `DIAMrightX' `DIAMbottomY' `DIAMbottomX' if (`use' == 2 & `groupvar'==1) , `diamopts0')"
		local diamondcommand14 " (pcspike `DIAMbottomY' `DIAMbottomX' `DIAMleftY2' `DIAMleftX' if (`use' == 2 & `groupvar'==1) , `diamopts0')" 
		
		local diamondcommand21 " (pcspike `DIAMleftY1' `DIAMleftX' `DIAMtopY' `DIAMtopX' if (`use' == 2 & `groupvar'==2) , `diamopts1')"
		local diamondcommand22 " (pcspike `DIAMtopY' `DIAMtopX' `DIAMrightY1' `DIAMrightX' if (`use' == 2 & `groupvar'==2) , `diamopts1')"
		local diamondcommand23 " (pcspike `DIAMrightY2' `DIAMrightX' `DIAMbottomY' `DIAMbottomX' if (`use' == 2 & `groupvar'==2) , `diamopts1')"
		local diamondcommand24 " (pcspike `DIAMbottomY' `DIAMbottomX' `DIAMleftY2' `DIAMleftX' if (`use' == 2 & `groupvar'==2) , `diamopts1')"
		
		local diamondcommand1 "(pcspike `DIAMleftY1' `DIAMleftX' `DIAMtopY' `DIAMtopX' if (`use' == 5) , `diamopts')"
		local diamondcommand2 "(pcspike `DIAMtopY' `DIAMtopX' `DIAMrightY1' `DIAMrightX' if (`use' == 5) , `diamopts')"
		local diamondcommand3 "(pcspike `DIAMrightY2' `DIAMrightX' `DIAMbottomY' `DIAMbottomX' if (`use' == 5) , `diamopts')"
		local diamondcommand4 "(pcspike `DIAMbottomY' `DIAMbottomX' `DIAMleftY2' `DIAMleftX' if (`use' == 5) , `diamopts')"

	}
	else {
		local diamondcommand1 "(pcspike `DIAMleftY1' `DIAMleftX' `DIAMtopY' `DIAMtopX' if ( `use' == 2 |`use' == 5) , `diamopts')"
		local diamondcommand2 "(pcspike `DIAMtopY' `DIAMtopX' `DIAMrightY1' `DIAMrightX' if (`use' == 2 |`use' == 5) , `diamopts')"
		local diamondcommand3 "(pcspike `DIAMrightY2' `DIAMrightX' `DIAMbottomY' `DIAMbottomX' if (`use' == 2 |`use' == 5) , `diamopts')"
		local diamondcommand4 "(pcspike `DIAMbottomY' `DIAMbottomX' `DIAMleftY2' `DIAMleftX' if (`use' == 2 |`use' == 5) , `diamopts')"
	}
	
	//legend
	if "`compabs'" != "" {
		local lab0:label `groupvar' 1
		local lab1:label `groupvar' 2
		local legendon "legend(order(1 2) lab(1 "`groupvar' = `lab0'") lab(2 "`groupvar' = `lab1'") bmargin(zero) size(`texts') cols(2) ring(2) position(5))"
	}
	else {
		local legendoff "legend(off)"
	}
	//smooth: observed CI (thick line) and model-based CI (thin line). In abs the model-based CIs carry the arm colours.
	//The keys are the first plots: in abs 1 and 2 are the arms, 3 the observed CI; otherwise 1 observed, 2 model-based
	local legendkeys
	if "`smooth'" != "" {
		qui count if `use' == 1 & `smkeyobs' < .
		local hasobs = r(N) > 0
		qui count if `use' == 1 & `smkeymod' < .
		if `hasobs' & r(N) > 0 {
			local legendkeys `"(pcspike `id' `smkeyobs' `id' `smkeyobs' if `use' == 1, `ciopts')"'
			if "`compabs'" != "" {
				local legendon `"legend(order(3 "Observed (`level'% CI)" 1 "Model-based (`level'% CI), `groupvar' = `lab0'" 2 "Model-based (`level'% CI), `groupvar' = `lab1'") bmargin(zero) size(`texts') cols(3) ring(2) position(5))"'
			}
			else {
				local legendoff
				local legendkeys `"`legendkeys' (pcspike `id' `smkeymod' `id' `smkeymod' if `use' == 1, `smoothciopts')"'
				local legendon `"legend(order(1 "Observed (`level'% CI)" 2 "Model-based (`level'% CI)") bmargin(zero) size(`texts') cols(2) ring(2) position(5))"'
			}
		}
	}
	
	//Give name if none
	if "`type'" == "fplot" {
		local fullname "forest"
	}
	else {
		local fullname "caterpillar"
	}
	
	if strpos(`"`plotopts'"',"name") == 0 {
		local plotname = "name(`outplot'`type', replace)"
	}
	if "$by_index_" != "" {
		local plotname = "name(`outplot'`type'" + "$by_index_" + ", replace)"
		noi di as res _n  "NOTE: `fullname' plot name -> `outplot'`type'$by_index_"
	}

	#delimit ;
	twoway
		/* Draw diamond to make it to construct the legend*/
		`diamondcommand11' `diamondcommand21'
		`legendkeys'
		
		`xlineCommand' `xaxis' `xaxistitle' 
		`ticksx' `xaxislabels' 
		
		/*LEFT COLUMN VARIABLES */	 
		`lcolCommands1' `lcolCommands2' `lcolCommands3' `lcolCommands4'  `lcolCommands5'  `lcolCommands6'
		`lcolCommands7' `lcolCommands8' `lcolCommands9' `lcolCommands10' `lcolCommands11' `lcolCommands12'
		
		/*RIGHT COLUMN VARIABLES */	 	
		`rcolCommands1' `rcolCommands2' `rcolCommands3' `rcolCommands4'  `rcolCommands5'  `rcolCommands6' 
		`rcolCommands7' `rcolCommands8' `rcolCommands9' `rcolCommands10' `rcolCommands11' `rcolCommands12' 
		
		/*TWO-ROW COLUMN HEADINGS */
		`headCommands'
		
		/*PLOT BOXES AND PUT ALL THE GRAPH OPTIONS IN THERE */ 
		(scatter `id' `xboxcenter' `iw' if `use' == 1, 
			`boxopts'		
			yscale(range(`DYmin' `DYmax') noline reverse)
			ylabel(none) ytitle("")
			xscale(range(`AXmin' `AXmax') noline)
			xlabel(none)
			yline(`borderline', lwidth(thin) lcolor(gs12))
			xtitle("") `legendoff' xtick(""))
			
		/*GRIDS */
		`betweengrids'	
		
		/*CONFIDENCE INTERVALS */
		`cicommand' 
		`smoothcommands1'	`smoothcommands10' `smoothcommands11' `smoothcommands2' `smoothcommands21' `smoothcommands20'	
		
		/*ARROWS */
		`arrowcommand'
		
		/*DIAMONDS FOR SUMMARY ESTIMATES  */
		`diamondcommand1' `diamondcommand11' `diamondcommand21'
		`diamondcommand2' `diamondcommand12' `diamondcommand22'
		`diamondcommand3' `diamondcommand13' `diamondcommand23'
		`diamondcommand4' `diamondcommand14' `diamondcommand24'
		
		/*PREDICTION INTERVALS */
		`predcommand1' `predcommand2'
		
		/*POINTS */
		`pointcommand'
		
		/*overall & sublines*/	
		`overallCommand' `sublineCommand'
		
		,
		/*OTHER OPTIONS*/	
		`legendon' `plotopts' `plotname' 
		;
		#delimit cr	
		
		if `"`graphsave'"' != `""' {
			di _n
			noi graph save `graphsave', replace
		}
		restore, preserve
end

/*++++++++++++++++++++++	IPD EXTENSION (beta)  +++++++++++++++++++++++++++++++++++
	Individual patient data: binary outcome y (0/1), one row per patient, clustered in studyid.
	Syntax: metapreg y [covariates], studyid(varname) ipd [rslope(varlist) nosplit ...]

	Route 1 (collapse): no patient-level continuous covariates and no rslope()
		-> collapse to Events/Total per study x covariate pattern and run the usual metapreg engine.
		   The binomial model on the collapsed data has the same likelihood as the Bernoulli model on the IPD.
	Route 2 (bernoulli): patient-level continuous covariates and/or rslope()
		-> melogit (random) or logit (fixed) on the IPD; results presented at study level.
		   Continuous patient-level covariates are split into a within-study part (centred on the
		   study mean) and a between-study part (the study mean), unless nosplit.
	Frequentist, design(general), link(logit) only.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*IPD: validate the data and decide the analysis route

/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS: metapreg_armcheck +++++++++++++++++++++++++++++++++++++++++++
09.12.2026 Comparative designs: a continuous covariate constant in one arm and varying in the other (e.g. cone depth
= 0 for all controls): the arm effect is then the effect at that constant. NOTE once per variable; a variable made by
armcentre (characteristic armcentre) gets a short reminder instead. Called from buildregexpr (aggregate data) and from
ipd_check (IPD: before the within/between split, which would hide the pattern).
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/

/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS: metapreg_vpc +++++++++++++++++++++++++++++++++++++++++++++++++
10.12.2026 Latent-scale variance partition, below the heterogeneity table. Total latent variance of an individual's
outcome (link scale) in an arm with treatment code z: tau2 + z^2*sigma2 + 2z*cov + L, with L the individual-level
variance of the latent-variable form of the link (logit pi^2/3, probit 1, cloglog/loglog pi^2/6). Shares of the
three parts per arm (comparative, mpair) or of tau2 and L (general). z = -0.5/+0.5 (centred) or 0/1 (indicator).
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/

/*+++++++++++++++++++++++++	SUPPORTING FUNCTIONS: mpnote, mpnotes_flush ++++++++++++++++++++++++++++++++++++++++
10.12.2026 The notes under a table: mpnote adds one (global metapreg_note<k>), mpnotes_flush prints them -
"NOTE: ..." when there is one, "NOTES:" and a numbered list when there are several (wrapped to the window width).
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
cap program drop mpnote
program define mpnote
	args txt
	if "$metapreg_nnote" == "" global metapreg_nnote 0
	global metapreg_nnote = $metapreg_nnote + 1
	global metapreg_note$metapreg_nnote `"`txt'"'
end

cap program drop mpnotes_flush
program define mpnotes_flush
	local n = 0$metapreg_nnote
	if `n' == 1 di as txt `"{p 0 6 2}NOTE: ${metapreg_note1}{p_end}"'
	else if `n' > 1 {
		di as txt "NOTES:"
		forvalues k = 1/`n' {
			di as txt `"{p 2 5 2}`k'. ${metapreg_note`k'}{p_end}"'
		}
	}
	forvalues k = 1/`n' {
		global metapreg_note`k'
	}
	global metapreg_nnote 0
end

cap program drop metapreg_vpc
program define metapreg_vpc
	syntax, hetout(name) [link(string) design(string) cov(string) armlabs(string asis)]
	confirm matrix `hetout'
	if "`link'" == "" local link "logit"
	if "`link'" == "logit" {
		local L = c(pi)^2/3
		local Ltxt "pi^2/3"
	}
	else if "`link'" == "probit" {
		local L = 1
		local Ltxt "1"
	}
	else if inlist("`link'", "cloglog", "loglog") {
		local L = c(pi)^2/6
		local Ltxt "pi^2/6"
	}
	else exit
	local jt = colnumb(`hetout', "tau2")
	local js = colnumb(`hetout', "sigma2")
	local jr = colnumb(`hetout', "rho")
	if `jt' >= . exit
	local arms = ("`design'" == "comparative" | "`design'" == "mpair") & `js' < . & "`cov'" != "commonslope"
	if !`arms' & !inlist("`design'", "", "general") exit
	
	local zs = cond("$metapreg_coding" == "indicator", 0, 0.5)
	local z1 = cond(`zs' == 0.5, -0.5, 0)
	local z2 = cond(`zs' == 0.5, 0.5, 1)
	local lab1 : word 1 of `armlabs'
	local lab2 : word 2 of `armlabs'
	if `"`lab1'"' == "" local lab1 "arm 1"
	if `"`lab2'"' == "" local lab2 "arm 2"
	local rn : rownames `hetout'
	local nr = rowsof(`hetout')
	
	di _n as txt "Latent-scale variance partition (`link' scale; individual-level variance `Ltxt' = " %4.2f `L' ")"
	if `arms' {
		di as txt "{hline 25}{c TT}{hline 66}"
		di as txt %24s "Arm" " {c |}" %13s "Baseline" %16s "Treatment" %14s "Individual" %10s "Total" %12s "ICC"
		di as txt %24s "" " {c |}" %13s "(tau2)" %16s "effect" %14s "" %10s "variance" %12s ""
		di as txt "{hline 25}{c +}{hline 66}"
	}
	else {
		di as txt "{hline 25}{c TT}{hline 50}"
		di as txt %24s "" " {c |}" %13s "Baseline" %14s "Individual" %12s "Total"
		di as txt %24s "" " {c |}" %13s "(tau2)" %14s "" %12s "variance"
		di as txt "{hline 25}{c +}{hline 50}"
	}
	forvalues r = 1/`nr' {
		local rlab : word `r' of `rn'
		local t2 = `hetout'[`r', `jt']
		if `t2' >= . continue
		if `arms' {
			local s2 = `hetout'[`r', `js']
			if `s2' >= . local s2 = 0
			local cv = 0
			if `jr' < . {
				local rho = `hetout'[`r', `jr']
				if `rho' < . local cv = `rho'*sqrt(`t2'*`s2')
			}
			forvalues a = 1/2 {
				local z = `z`a''
				//(`z')^2: a bare -0.5^2 is -(0.5^2) in Stata
				local tr = (`z')^2*`s2' + 2*(`z')*`cv'
				local tot = `t2' + `tr' + `L'
				local alab = cond(`nr' > 1, "`rlab': ", "") + `"`lab`a''"'
				di as txt %24s abbrev(`"`alab'"', 24) " {c |}" as res %12.1f 100*`t2'/`tot' "%" %15.1f 100*`tr'/`tot' "%" ///
					%13.1f 100*`L'/`tot' "%" %10.2f `tot' %11.1f 100*(`t2' + `tr')/`tot' "%"
			}
		}
		else {
			local tot = `t2' + `L'
			local alab = cond(`nr' > 1, "`rlab'", "")
			di as txt %24s abbrev(`"`alab'"', 24) " {c |}" as res %12.1f 100*`t2'/`tot' "%" %13.1f 100*`L'/`tot' "%" %12.2f `tot'
		}
	}
	if `arms' {
		di as txt "{hline 25}{c BT}{hline 66}"
		local zt = cond(`zs' == 0.5, "z = -0.5/+0.5 (centred coding)", "z = 0/1 (indicator coding)")
		di as txt `"{p 0 6 2}NOTE: shares of the total latent variance of an individual's outcome in each arm, tau2 + z^2*sigma2 + 2z*cov + `Ltxt' with `zt'. Baseline (tau2) + Treatment effect (z^2*sigma2 + 2z*cov) + Individual (`Ltxt') = 100%; ICC = Baseline + Treatment effect, the between-study share. A negative treatment-effect share comes from a negative correlation (cov) between the study effects.{p_end}"'
	}
	else {
		di as txt "{hline 25}{c BT}{hline 50}"
		di as txt "NOTE: shares of the total latent variance of an individual's outcome; the baseline share is the ICC."
	}
end

cap program drop metapreg_armcheck
program define metapreg_armcheck
	args arm v
	local armnoted "$metapreg_armnoted"
	if `: list v in armnoted' exit
	global metapreg_armnoted "$metapreg_armnoted `v'"
	local acdone : char `v'[armcentre]
	if `"`acdone'"' != "" {
		di as txt `"NOTE: `v' was centred with armcentre (`acdone'): the `arm' effect is at that value"'
		exit
	}
	qui levelsof `arm', local(armlevs)
	if `: word count `armlevs'' != 2 exit
	local cstarm
	local cstval
	local nvary = 0
	foreach a of local armlevs {
		cap confirm string variable `arm'
		if _rc == 0 qui sum `v' if `arm' == `"`a'"', meanonly
		else qui sum `v' if `arm' == `a', meanonly
		if r(N) == 0 continue
		if r(min) == r(max) {
			local cstarm "`a'"
			local cstval = r(min)
		}
		else local ++nvary
	}
	if "`cstarm'" == "" | `nvary' != 1 exit
	cap confirm string variable `arm'
	if _rc == 0 local carmlab "`cstarm'"
	else local carmlab : label (`arm') `cstarm'
	di as txt "NOTE: `v' is constant (`cstval') in the arm `arm' = `carmlab' and varies in the other arm (arm-specific covariate):"
	di as txt "      the `arm' effect is the effect at `v' = `cstval' in the other arm. To get it at the arm's mean or at"
	di as txt "      another value, centre `v' in that arm before fitting: {help armcentre}"
end

cap program drop ipd_check
program define ipd_check, rclass
	syntax varlist, STudyid(varname) [by(varname) model(string) inference(string) design(string asis) link(string) rslope(varlist) noSPLit]

	gettoken y covars : varlist

	cap assert inlist(`y', 0, 1)
	if _rc != 0 {
		di as error "With ipd, the outcome `y' must be coded 0/1 (one row per individual)"
		exit 198
	}

	gettoken des : design, parse(",")
	local des = strtrim(`"`des'"')
	if !inlist("`des'", "", "general", "comparative") {
		di as error "ipd currently only supports design(general) and design(comparative)"
		exit 198
	}
	if "`inference'" == "bayesian" {
		di as error "ipd currently only supports frequentist inference"
		exit 198
	}
	if !inlist("`model'", "random", "fixed") {
		di as error "ipd currently only supports model(random) or model(fixed)"
		exit 198
	}
	if "`link'" != "logit" {
		di as error "ipd currently only supports link(logit)"
		exit 198
	}
	//ipd: every Stata from 14 (tested in 14, 17 and 19; before 16.12.2026 limited to 16+)

	if "`by'" != "" {
		cap bys `studyid' (`by') : assert `by'[1] == `by'[_N]
		if _rc != 0 {
			di as error "by(`by') must be constant within study (a study-level variable)"
			exit 198
		}
	}

	//comparative: arm-specific continuous covariates (before the split, which hides the pattern)
	if "`des'" == "comparative" {
		gettoken armv othcov : covars
		local fvc "$metapreg_fvcont"
		foreach v of local othcov {
			cap confirm string variable `v'
			if _rc == 0 continue
			local vl : value label `v'
			if "`vl'" != "" & !`: list v in fvc' continue
			metapreg_armcheck `armv' `v'
		}
	}

	//Classify covariates: categorical (string or value-labelled), continuous study-level, continuous patient-level
	local catvars
	local contstudy
	local contpat
	foreach v of local covars {
		cap confirm string variable `v'
		if _rc == 0 {
			local catvars "`catvars' `v'"
			continue
		}
		local vl : value label `v'
		if "`vl'" != "" {
			local catvars "`catvars' `v'"
			continue
		}
		//few integer values, no value label: probably categorical (once per variable; not for c.var)
		local fvc "$metapreg_fvcont"
		local fvn "$metapreg_fvnoted"
		if !`: list v in fvc' & !`: list v in fvn' {
			cap assert `v' == round(`v') if !missing(`v')
			if _rc == 0 {
				qui levelsof `v', local(fvlev)
				local fvnlev : word count `fvlev'
				if `fvnlev' <= 5 di as txt "NOTE: `v' has `fvnlev' integer values and no value label: treated as continuous; use i.`v' if it is categorical"
			}
			global metapreg_fvnoted "$metapreg_fvnoted `v'"
		}
		cap bys `studyid' (`v') : assert `v'[1] == `v'[_N]
		if _rc == 0 {
			local contstudy "`contstudy' `v'"
		}
		else {
			local contpat "`contpat' `v'"
		}
	}

	if "`rslope'" != "" {
		if "`model'" != "random" {
			di as error "rslope() requires a random-effects model"
			exit 198
		}
		local notin : list rslope - covars
		if "`notin'" != "" {
			di as error "rslope(): `notin' not among the covariates"
			exit 198
		}
		local catslope : list rslope & catvars
		if "`catslope'" != "" {
			di as error "rslope() currently supports continuous covariates only"
			exit 198
		}
	}

	//Categorical covariates that vary within a study (patient-level): split into within/between unless nosplit.
	//Not split: the comparison of design(comparative) (first covariate) and by().
	local splitvars "$metapreg_splitvars"
	if "`splitvars'" != "" {
		if "`split'" != "" {
			di as error "split() and nosplit cannot be combined"
			exit 198
		}
		local notcov : list splitvars - covars
		if "`notcov'" != "" {
			di as error "split(): `notcov' not among the covariates"
			exit 198
		}
	}
	local catpat
	if "`split'" == "" {
		local notsplit "`by'"
		if "`des'" == "comparative" {
			gettoken cfirst : covars
			local notsplit "`notsplit' `cfirst'"
		}
		foreach v of local catvars {
			if `: list v in notsplit' continue
			if "`splitvars'" != "" & !`: list v in splitvars' continue
			cap bys `studyid' (`v') : assert `v'[1] == `v'[_N]
			if _rc != 0 local catpat "`catpat' `v'"
		}
		if "`splitvars'" != "" {
			local eligible "`catpat' `contpat'"
			local bad : list splitvars - eligible
			if "`bad'" != "" {
				di as error "split(): `bad' cannot be split: constant within studies, by(), or the comparison of design(comparative)"
				exit 198
			}
		}
	}
	
	if "`contpat'`rslope'`catpat'" == "" {
		local mode "collapse"
	}
	else {
		local mode "bernoulli"
	}
	
	//Comparative design: first covariate = binary comparison present in every study; other covariates study-level
	if "`des'" == "comparative" {
		if "`rslope'" != "" {
			di as error "ipd with design(comparative): rslope() is not yet available"
			exit 198
		}
		gettoken first others : covars
		if !`: list first in catvars' {
			di as error "design(comparative): the first covariate (`first') must be categorical"
			exit 198
		}
		qui levelsof `first', local(flevs)
		if `: word count `flevs'' != 2 {
			di as error "design(comparative): the first covariate (`first') must have exactly 2 levels"
			exit 198
		}
		//both arms in every study (x by): the same check (and message, with an if-condition) as for aggregate data
		check_arms, event(`y') studyid(`studyid') first(`first') by(`by')
		//Other covariates: study-level ones collapse with the arms; any patient-level covariate (categorical or
		//continuous) needs the patient-level route (fit on the patients, results reported per study arm)
		foreach v of local others {
			cap bys `studyid' (`v') : assert `v'[1] == `v'[_N]
			if _rc != 0 & "`mode'" == "collapse" {
				local mode "bernoulli"
			}
		}
	}

	return local mode "`mode'"
	return local catvars "`catvars'"
	return local catpat "`catpat'"
	return local contstudy "`contstudy'"
	return local contpat "`contpat'"
end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*at(): margins at() specification for combination c ($metapreg_atcombo<c>); IPD within/between split:
*age a -> agewithin = a - overall mean (exact for the linear predictor averaged over the patients; agebetween as observed).
*r(spec): margins at() content; r(covered): model variables set by the combination
**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*copy of a matrix with only (or, with drop, without) the rows whose equation is in eqs() ("_" = no equation)
cap program drop at_eqrows
program define at_eqrows
	syntax anything(name=A), out(name) [eqs(string) drop]
	cap mat drop `out'
	//the input may not exist (a summary pass that failed or made no rows): nothing to copy
	cap confirm matrix `A'
	if _rc exit
	local re : roweq `A'
	local nr = rowsof(`A')
	cap mat drop `out'
	forvalues r = 1(1)`nr' {
		local ee : word `r' of `re'
		local in : list ee in eqs
		if ("`drop'" == "" & `in') | ("`drop'" != "" & !`in') mat `out' = nullmat(`out') \ `A'[`r', 1...]
	}
end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*at(): copy of a matrix without the at() rows (eq "_", rows named $metapreg_atname<c>)
cap program drop at_droprows
program define at_droprows
	syntax anything(name=A), out(name)
	local rn : rownames `A'
	local re : roweq `A'
	local nr = rowsof(`A')
	cap mat drop `out'
	forvalues r = 1(1)`nr' {
		local rr : word `r' of `rn'
		local ee : word `r' of `re'
		local isat 0
		if "`ee'" == "_" {
			forvalues c = 1(1)$metapreg_atn {
				if "`rr'" == "${metapreg_atname`c'}" local isat 1
			}
		}
		if !`isat' mat `out' = nullmat(`out') \ `A'[`r', 1...]
	}
	cap confirm matrix `out'
	if _rc mat `out' = `A'
end

*at(), Bayesian (general design): bayesstats expressions per at() value c, averaged over the observed patterns of
*the categorical covariates (weights $metapreg_mwt), as the "at mean of x" row: r(p<c>) proportion, r(lo<c>) log-odds
*(pattern-averaged linear predictor). Continuous covariates were centred for the fit ($metapreg_bcmean_<var>);
*the covariates not set by at() stay at their means.
cap program drop bayes_atexpr
program define bayes_atexpr, rclass
	syntax , event(string) [catreg(string) contreg(string) baselevel(integer 1) link(string) interaction]
	local invfn = cond("`link'" == "log", "exp", "invlogit")
	tempvar bsamp bpat bwv
	qui gen byte `bsamp' = e(sample)
	local wvar = ustrregexra(`"$metapreg_mwt"', "^\[aw=(.*)\]$", "$1")
	if `"$metapreg_mwt"' == "" | "`wvar'" == `"$metapreg_mwt"' qui gen double `bwv' = 1
	else qui gen double `bwv' = `wvar'
	local bcentered "$metapreg_bcentered"
	//patterns of the categorical covariates: weight and linear-predictor term
	local npat 1
	local w1 1
	local term1
	local pcats
	if "`interaction'" == "" local pcats "`catreg'"
	if strtrim("`pcats'") != "" {
		qui egen `bpat' = group(`pcats') if `bsamp'
		qui summ `bwv' if `bsamp', meanonly
		local W = r(sum)
		qui levelsof `bpat', local(pats)
		local npat 0
		foreach q of local pats {
			local ++npat
			qui summ `bwv' if `bpat' == `q', meanonly
			local w`npat' = r(sum)/`W'
			local term`npat'
			foreach c of local pcats {
				qui summ `c' if `bpat' == `q', meanonly
				local lq = r(min)
				if `lq' != `baselevel' local term`npat' "`term`npat'' + {`event':`lq'.`c'}"
			}
		}
	}
	forvalues c = 1(1)$metapreg_atn {
		local xb "{`event':mu}"
		local atvars
		foreach atpair of global metapreg_atcombo`c' {
			gettoken atv atval : atpair, parse("=")
			local atval = subinstr("`atval'", "=", "", 1)
			local atvars "`atvars' `atv'"
			local m 0
			if `: list atv in bcentered' local m = ${metapreg_bcmean_`atv'}
			local d : di %21.0g `atval' - `m'
			local xb "`xb' + {`event':`atv'}*(`=strtrim("`d'")')"
		}
		foreach v of local contreg {
			if `: list v in atvars' continue
			if `: list v in bcentered' continue
			qui summ `v' [aw=`bwv'] if `bsamp', meanonly
			local xb "`xb' + {`event':`v'}*(`r(mean)')"
		}
		local sp
		local sl
		forvalues q = 1(1)`npat' {
			local sp "`sp' + `w`q''*`invfn'(`xb' `term`q'')"
			local sl "`sl' + `w`q''*(`xb' `term`q'')"
		}
		return local p`c' "(0`sp')"
		return local lo`c' "(0`sl')"
	}
end

cap program drop at_spec
program define at_spec, rclass
	syntax , c(integer)
	local spec
	local covered
	foreach atpair of global metapreg_atcombo`c' {
		gettoken atv atval : atpair, parse("=")
		local atval = subinstr("`atval'", "=", "", 1)
		local wv = substr("`atv'", 1, 26) + "within"
		local bv = substr("`atv'", 1, 25) + "between"
		cap confirm variable `wv'
		local ipdl "$metapreg_ipdsplit"
		local ix : list posof "`atv'" in ipdl
		if _rc == 0 & "${metapreg_ipdg`ix'}" != "" & `ix' > 0 {
			local spec "`spec' `wv' = `=`atval' - ${metapreg_ipdg`ix'}'"
			local covered "`covered' `wv' `bv'"
		}
		else {
			local spec "`spec' `atv' = `atval'"
			local covered "`covered' `atv'"
		}
	}
	return local spec "`spec'"
	return local covered "`covered'"
end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*IPD (one row per patient): collapse to the reporting rows - one per study (and categorical pattern) for the
*general design, one per study arm for the comparative design - so the itable and forest plot are as with
*aggregate data. Model-based values: patient-weighted means; with smooth (comparative), the medians and
*centiles of the simulated arm proportions and study RR/RD/OR (matrix metapreg_ipdP from postsim_frequentist).
cap program drop ipd_display
program define ipd_display
	syntax varlist, event(varname) nonevent(varname) total(varname) studyid(varname) rid(name) use(name) ///
		neolabel(varname) design(string) [by(varname) first(varname) catreg(string) keepvars(string) means(string) level(real 95) smooth ///
		link(string) noSUBgroup]
	
	tokenize `varlist'
	local modelp "`1'"
	local modelrr "`2'"
	local modelrd "`3'"
	local modellrr "`4'"
	local modelor "`5'"
	local modellor "`6'"
	local modelplci "`7'"
	local modelpuci "`13'"
	
	if "`design'" == "comparative" {
		local cellvars "`studyid' `by' `first'"
	}
	else {
		//rows: study x by x the grouping variable of the table/plot (first categorical covariate, unless by()
		//or nosubgroup); the other categorical covariates are averaged over, not split into rows
		local gvar
		if "`by'" == "" & "`subgroup'" == "" local gvar : word 1 of `catreg'
		local cellvars "`studyid' `by' `gvar'"
	}
	local cellvars : list uniq cellvars
	local keepvars : list uniq keepvars
	local keepvars : list keepvars - cellvars
	local others "`neolabel' `use' mu"
	local others : list others - cellvars
	//regressors not defining the rows: means over the patients (display only; e.g. agewithin, agebetween)
	local means : list uniq means
	//covariates of the fixed-study fits (categorical included: the rows are adjusted for them)
	local fitcov "`means'"
	local means : list means - cellvars
	//categorical covariates are not averaged; those varying within a reporting row are dropped by the collapse
	local means : list means - catreg
	local keepvars : list keepvars - means
	local meanvars
	tempvar mgrp mdif
	qui egen `mgrp' = group(`cellvars'), missing
	foreach v of local means {
		cap confirm numeric variable `v'
		if _rc continue
		//constant within the reporting row (e.g. agebetween): kept as is (exact), not averaged
		cap drop `mdif'
		qui bysort `mgrp' (`v'): gen byte `mdif' = (`v'[1] != `v'[_N])
		qui count if `mdif'
		if r(N) == 0 local keepvars "`keepvars' `v'"
		else local meanvars "`meanvars' `v'"
	}
	drop `mgrp'
	cap drop `mdif'
	
	//Comparative: the "observed" study rows are conditional margins from a fixed-study fit - each study its own
	//intercept and treatment effect (i.study##i.first), the other covariates shared - margins first over the study's
	//rows, averaged over its patients ([aw=total]); delta-method SEs; p on the logit scale, RR/OR on the log scale.
	//A study whose fit is degenerate: no conditional estimate -> label marked *, observed estimate and CI (footnote).
	if "`design'" == "comparative" {
		tempvar sg
		qui egen `sg' = group(`studyid' `by')
		qui sum `sg', meanonly
		local nsg = r(max)
		local oterms
		local condcov : list fitcov - cellvars
		foreach v of local condcov {
			cap confirm numeric variable `v'
			if _rc continue
			local isc : list v in catreg
			if `isc' local oterms "`oterms' i.`v'"
			else local oterms "`oterms' c.`v'"
		}
		if "`link'" == "" local link "logit"
		if "`link'" == "logit" local invf "invlogit(predict(xb))"
		else if "`link'" == "log" local invf "exp(predict(xb))"
		else if "`link'" == "cloglog" local invf "invcloglog(predict(xb))"
		else local invf "exp(-exp(-predict(xb)))"
		local z = invnormal(1 - (100 - `level')/200)
		forvalues k = 1(1)`nsg' {
			foreach m in p0 p0l p0u p1 p1l p1u rr rrl rru rd rdl rdu or orl oru {
				local c`m'`k' = .
			}
		}
		cap qui glm `event' i.`sg'##i.`first' `oterms', family(binomial `total') link(`link') iterate(100)
		local condok = (_rc == 0)
		if `condok' local condok = e(converged)
		local degen
		if `condok' {
			forvalues k = 1(1)`nsg' {
				cap qui margins `first' if `sg' == `k' [aw=`total'], expression(`invf')
				if _rc {
					local degen "`degen' `k'"
					continue
				}
				tempname mb mV
				mat `mb' = r(b)
				mat `mV' = r(V)
				local p0 = `mb'[1, 1]
				local p1 = `mb'[1, 2]
				local v0 = `mV'[1, 1]
				local v1 = `mV'[2, 2]
				local v01 = `mV'[1, 2]
				//degenerate (e.g. zero events in an arm: quasi-separation): p at the boundary and/or a huge SE on the logit scale
				local sl0 = sqrt(`v0')/(`p0'*(1 - `p0'))
				local sl1 = sqrt(`v1')/(`p1'*(1 - `p1'))
				if missing(`v0', `v1', `sl0', `sl1') | `v0' <= 0 | `v1' <= 0 | `p0' <= 1e-6 | `p1' <= 1e-6 | `p0' >= 1 - 1e-6 | `p1' >= 1 - 1e-6 | `sl0' > 10 | `sl1' > 10 {
					local degen "`degen' `k'"
					continue
				}
				foreach a in 0 1 {
					local se = sqrt(`v`a'')/(`p`a''*(1 - `p`a''))
					local cp`a'`k' = `p`a''
					local cp`a'l`k' = invlogit(logit(`p`a'') - `z'*`se')
					local cp`a'u`k' = invlogit(logit(`p`a'') + `z'*`se')
				}
				local se = sqrt(`v0'/`p0'^2 + `v1'/`p1'^2 - 2*`v01'/(`p0'*`p1'))
				local crr`k' = `p1'/`p0'
				local crrl`k' = exp(ln(`p1'/`p0') - `z'*`se')
				local crru`k' = exp(ln(`p1'/`p0') + `z'*`se')
				local q0 = `p0'*(1 - `p0')
				local q1 = `p1'*(1 - `p1')
				local se = sqrt(`v0'/`q0'^2 + `v1'/`q1'^2 - 2*`v01'/(`q0'*`q1'))
				local lor = logit(`p1') - logit(`p0')
				local cor`k' = exp(`lor')
				local corl`k' = exp(`lor' - `z'*`se')
				local coru`k' = exp(`lor' + `z'*`se')
				local se = sqrt(`v0' + `v1' - 2*`v01')
				local crd`k' = `p1' - `p0'
				local crdl`k' = `p1' - `p0' - `z'*`se'
				local crdu`k' = `p1' - `p0' + `z'*`se'
			}
		}
		else {
			numlist "1/`nsg'"
			local degen "`r(numlist)'"
		}
		if "`degen'" != "" {
			local dnames
			foreach k of local degen {
				qui levelsof `neolabel' if `sg' == `k', local(dn) clean
				local dnames `"`dnames' `dn';"'
			}
			//marked * in the table/plot (observed estimate and CI), see the footnote
		}
		global metapreg_cond 1
	}
	
	//General design: the same conditional study rows as the comparative design - a fixed-study fit with an
	//intercept per reporting row (study x by x grouping level; the other covariates shared), margins over each
	//row's own individuals ([aw=total]); delta-method CI on the logit scale. Degenerate rows: model-based only.
	if "`design'" != "comparative" {
		tempvar sg
		qui egen `sg' = group(`cellvars')
		qui sum `sg', meanonly
		local nsg = r(max)
		local oterms
		local condcov : list fitcov - cellvars
		foreach v of local condcov {
			cap confirm numeric variable `v'
			if _rc continue
			local isc : list v in catreg
			if `isc' local oterms "`oterms' i.`v'"
			else local oterms "`oterms' c.`v'"
		}
		if "`link'" == "" local link "logit"
		if "`link'" == "logit" local invf "invlogit(predict(xb))"
		else if "`link'" == "log" local invf "exp(predict(xb))"
		else if "`link'" == "cloglog" local invf "invcloglog(predict(xb))"
		else local invf "exp(-exp(-predict(xb)))"
		local z = invnormal(1 - (100 - `level')/200)
		forvalues k = 1(1)`nsg' {
			foreach m in p pl pu {
				local g`m'`k' = .
			}
		}
		cap qui glm `event' i.`sg' `oterms', family(binomial `total') link(`link') iterate(100)
		local condok = (_rc == 0)
		if `condok' local condok = e(converged)
		local degen
		if `condok' {
			forvalues k = 1(1)`nsg' {
				cap qui margins if `sg' == `k' [aw=`total'], expression(`invf')
				if _rc {
					local degen "`degen' `k'"
					continue
				}
				tempname mb mV
				mat `mb' = r(b)
				mat `mV' = r(V)
				local p0 = `mb'[1, 1]
				local v0 = `mV'[1, 1]
				local sl0 = sqrt(`v0')/(`p0'*(1 - `p0'))
				if missing(`v0', `sl0') | `v0' <= 0 | `p0' <= 1e-6 | `p0' >= 1 - 1e-6 | `sl0' > 10 {
					local degen "`degen' `k'"
					continue
				}
				local gp`k' = `p0'
				local gpl`k' = invlogit(logit(`p0') - `z'*`sl0')
				local gpu`k' = invlogit(logit(`p0') + `z'*`sl0')
			}
		}
		else {
			numlist "1/`nsg'"
			local degen "`r(numlist)'"
		}
		if "`degen'" != "" {
			local dnames
			foreach k of local degen {
				qui levelsof `neolabel' if `sg' == `k', local(dn) clean
				//the cell: study (grouping level)
				if "`gvar'" != "" {
					qui sum `gvar' if `sg' == `k', meanonly
					local gl = r(min)
					cap local gll : label (`gvar') `gl'
					if _rc | `"`gll'"' == "" local gll "`gl'"
					local dn `"`dn' (`gvar' = `gll')"'
				}
				local dnames `"`dnames' `dn';"'
			}
			//marked * in the table/plot (observed estimate and CI), see the footnote
		}
		drop `sg'
		global metapreg_cond 1
	}

	//lcols/rcols/sortby are shown per reporting row: they must be constant within it
	tempvar ckg ckc
	qui egen `ckg' = group(`cellvars'), missing
	foreach v of local keepvars {
		cap confirm variable `v'
		if _rc continue
		cap drop `ckc'
		qui bysort `ckg' (`v'): gen byte `ckc' = (`v'[1] != `v'[_N])
		qui count if `ckc'
		if r(N) {
			qui levelsof `neolabel' if `ckc', local(bads) clean
			local bads : word 1 of `bads'
			di as error "`v' (lcols/rcols/sortby) is not constant within study and arm (e.g. `bads')."
			di as error "With several rows per study arm, only study- or arm-level variables can be displayed."
			exit 459
		}
	}
	drop `ckg'
	cap drop `ckc'
	
	tempvar wp wl wu
	qui {
		keep if `total' < .
		gen double `wp' = `modelp'*`total'
		gen double `wl' = `modelplci'*`total'
		gen double `wu' = `modelpuci'*`total'
		local firsts
		foreach v of local keepvars {
			cap confirm variable `v'
			if _rc == 0 local firsts "`firsts' `v'"
		}
		foreach v of local others {
			cap confirm variable `v'
			if _rc == 0 local firsts "`firsts' `v'"
		}
		//means over the patients: rows can be covariate patterns (Total > 1), so weight by Total
		local meanpart
		if "`meanvars'" != "" {
			local meanpart "(sum)"
			local j 0
			foreach v of local meanvars {
				local ++j
				tempvar cm`j'
				gen double `cm`j'' = `v'*`total'
				local meanpart "`meanpart' `cm`j''=`cm`j''"
			}
		}
		//categorical covariates that vary within a reporting row (e.g. smoke within a study arm) are dropped
		local catdrop : list catreg - cellvars
		local firsts : list firsts - catdrop
		local firsts : list firsts - meanvars
		local firsts : list uniq firsts
		//targets are tempvars (no name conflicts between the parts), renamed after the collapse
		local firstpart
		if strtrim("`firsts'") != "" {
			local firstpart "(first)"
			local j 0
			foreach v of local firsts {
				local ++j
				tempvar cf`j'
				local firstlab`j' : variable label `v'
				local firstpart "`firstpart' `cf`j''=`v'"
			}
		}
		//study weights (% per patient row) summed per reporting row; estimation-sample flag kept
		local wtpart
		cap confirm variable _WT
		if _rc == 0 local wtpart "(sum) _WT (max) _ESAMPLE"
		collapse (sum) `event' `nonevent' `total' `wp' `wl' `wu' `firstpart' `meanpart' `wtpart', by(`cellvars')
		local j 0
		foreach v of local firsts {
			local ++j
			rename `cf`j'' `v'
			//collapse relabels it "(first) ...": its own label back
			label var `v' `"`firstlab`j''"'
		}
		//categorical covariates varying within a reporting row: kept as variables (later steps expect the
		//regressors), but without a value - they have no single value per study arm
		foreach v of local catdrop {
			cap confirm variable `v'
			if _rc gen byte `v' = .
		}
		//not used for grouping in the itable/forest plot
		global metapreg_catdrop "`catdrop'"
		local j 0
		foreach v of local meanvars {
			local ++j
			gen double `v' = `cm`j''/`total'
			drop `cm`j''
		}
		cap confirm variable _WT
		if _rc == 0 replace _WT = . if _WT == 0
		sort `cellvars'
		foreach v of local varlist {
			cap gen double `v' = .
		}
		replace `modelp' = `wp'/`total'
		replace `modelplci' = `wl'/`total'
		replace `modelpuci' = `wu'/`total'
		drop `wp' `wl' `wu'
		gen `rid' = _n
		
		if "`design'" != "comparative" {
			//conditional study rows (from the fixed-study fit above); rows in the order of group(cellvars)
			tempvar gid
			egen `gid' = group(`cellvars')
			foreach m in p pl pu {
				cap drop _MPC_`m'
				gen double _MPC_`m' = .
			}
			forvalues k = 1(1)`nsg' {
				replace _MPC_p = `gp`k'' if `gid' == `k'
				replace _MPC_pl = `gpl`k'' if `gid' == `k'
				replace _MPC_pu = `gpu`k'' if `gid' == `k'
			}
			drop `gid'
		}

		if "`design'" == "comparative" {
			tempvar gid idpair
			egen `gid' = group(`studyid' `by')
			bys `gid' (`first'): gen `idpair' = _n
			//conditional study rows (from the fixed-study fit above)
			foreach m in p pl pu rr rrl rru rd rdl rdu or orl oru {
				cap drop _MPC_`m'
				gen double _MPC_`m' = .
			}
			forvalues k = 1(1)`nsg' {
				foreach a in 0 1 {
					replace _MPC_p = `cp`a'`k'' if `gid' == `k' & `idpair' == `a' + 1
					replace _MPC_pl = `cp`a'l`k'' if `gid' == `k' & `idpair' == `a' + 1
					replace _MPC_pu = `cp`a'u`k'' if `gid' == `k' & `idpair' == `a' + 1
				}
				foreach m in rr rrl rru rd rdl rdu or orl oru {
					replace _MPC_`m' = `c`m'`k'' if `gid' == `k'
				}
			}
			sort `rid'
			replace `modelrr' = `modelp'[_n] / `modelp'[_n-1] if (`gid'[_n]==`gid'[_n-1]) & (`idpair' == 2)
			replace `modelrd' = `modelp'[_n] - `modelp'[_n-1] if (`gid'[_n]==`gid'[_n-1]) & (`idpair' == 2)
			replace `modellrr' = ln(`modelrr')
			replace `modelor' = (`modelp'[_n]/(1 - `modelp'[_n])) / (`modelp'[_n-1]/(1 - `modelp'[_n-1])) if (`gid'[_n]==`gid'[_n-1]) & (`idpair' == 2)
			replace `modellor' = ln(`modelor')
			
			//smooth: medians and centiles of the simulations (rows = cells in the same order)
			cap confirm matrix metapreg_ipdP
			if _rc == 0 & "`smooth'" != "" {
				if colsof(metapreg_ipdP) == _N {
					mata: metapreg_ipdsmooth("metapreg_ipdP", `level', "`varlist'")
				}
			}
			drop `gid' `idpair'
		}
		
		//rows without a conditional estimate (degenerate fit): label marked *, footnote under the table/plot
		cap confirm variable _MPC_p
		if _rc == 0 {
			count if _MPC_p >= .
			if r(N) {
				cap replace `neolabel' = `neolabel' + "*" if _MPC_p >= .
				global metapreg_degenobs 1
			}
		}
	}
end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*IPD: collapse to Events/Total per study x covariate pattern (route 1)
**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*IPD: within- and between-study effects of the split covariates (from the fitted model metapreg_modest)
*Rows: continuous v (vwithin, vbetween) and, per non-base level j of a categorical v, the level indicator j.v (within)
*and the study proportion v<j>between (contextual = between - within; Mundlak). Columns (log-odds scale):
*within, se, between, se, chi2 and p of within = between, range of the study means/proportions, type (0 continuous, 1 categorical)
cap program drop ipd_ecotable
program define ipd_ecotable
	syntax , matrix(name) [level(real 95)]
	
	qui estimates restore metapreg_modest
	local rn
	local r 0
	local ix 0
	foreach v of global metapreg_ipdsplit {
		local ++ix
		local wv = substr("`v'", 1, 26) + "within"
		local bv = substr("`v'", 1, 25) + "between"
		cap qui lincom _b[`wv']
		if _rc continue
		local w = r(estimate)
		local sw = r(se)
		qui lincom _b[`bv']
		local b = r(estimate)
		local sb = r(se)
		qui test _b[`wv'] = _b[`bv']
		local chi = r(chi2)
		local pv = r(p)
		local lo : word 1 of ${metapreg_ipdr`ix'}
		local hi : word 2 of ${metapreg_ipdr`ix'}
		mat `matrix' = nullmat(`matrix') \ (`w', `sw', `b', `sb', `chi', `pv', `lo', `hi', 0)
		local rn "`rn' `v'"
		local ++r
		global metapreg_ecol`r' "`v'"
	}
	local kx 0
	foreach bv of global metapreg_ipdbetween {
		local ++kx
		local v "${metapreg_ipdcv`kx'}"
		local j "${metapreg_ipdcc`kx'}"
		cap qui lincom _b[`j'.`v']
		if _rc continue
		local w = r(estimate)
		local sw = r(se)
		cap qui lincom _b[`j'.`v'] + _b[`bv']
		if _rc continue
		local b = r(estimate)
		local sb = r(se)
		qui test _b[`bv'] = 0
		local chi = r(chi2)
		local pv = r(p)
		local lo : word 1 of ${metapreg_ipdcr`kx'}
		local hi : word 2 of ${metapreg_ipdcr`kx'}
		mat `matrix' = nullmat(`matrix') \ (`w', `sw', `b', `sb', `chi', `pv', `lo', `hi', 1)
		local rn "`rn' `bv'"
		local ++r
		global metapreg_ecol`r' `"${metapreg_ipdcl`kx'}"'
	}
	cap confirm matrix `matrix'
	if _rc == 0 {
		mat rownames `matrix' = `rn'
		mat colnames `matrix' = within se_w between se_b chi2 p min max categorical
	}
end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*IPD, general design: replace the population-averaged rows of the categorical covariates by standardized ones.
*smats: one matrix per scenario (draws x studies: the study's individuals predicted with var = level, Total-weighted);
*levspec: var=level per scenario, in the same order. Per draw: mean over the studies (equal weight) -> level summary;
*contrasts against the base (first) level of each covariate. Columns as postsim_summary_p/_r (Mean SE Median Lower
*Upper Simulation_size [prediction columns: missing]).
cap program drop ipd_stdrows
program define ipd_stdrows
	syntax , smats(string) levspec(string) todo(string) [level(real 95) popabsout(name) poprrout(name) poprdout(name) ///
		poplrrout(name) poporout(name) poplorout(name)]
	
	local lo = (100 - `level')/2
	local hi = 100 - `lo'
	local k = 0
	foreach sp of local levspec {
		local ++k
		gettoken v l : sp, parse("=")
		local l = subinstr("`l'", "=", "", 1)
		local S : word `k' of `smats'
		local svar`k' "`v'"
		local slev`k' "`l'"
		local smat`k' "`S'"
		if "`base_`v''" == "" local base_`v' "`k'"
	}
	local nk = `k'
	
	forvalues k = 1(1)`nk' {
		local v "`svar`k''"
		local l "`slev`k''"
		local b "`base_`v''"
		local glab : label (`v') `l'
		//row names as in the summary tables: "_" -> "-", then spaces -> "_"
		local glab = ustrregexra(`"`glab'"', "_", "-")
		local glab = ustrregexra(`"`glab'"', " ", "_")
		if "`todo'" == "p" {
			cap confirm matrix `popabsout'
			if _rc continue
			mata: metapreg_stdrow("`smat`k''", "`smat`b''", "p", `lo', `hi', "`popabsout'", "`v'", `"`glab'"')
		}
		else if `k' != `b' {
			foreach m in rr rd lrr or lor {
				cap confirm matrix `pop`m'out'
				if _rc continue
				mata: metapreg_stdrow("`smat`k''", "`smat`b''", "`m'", `lo', `hi', "`pop`m'out'", "`v'", `"`glab'"')
			}
		}
	}
end


**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*IPD: print the within/between table (odds ratios). Categorical: within = this level vs the base for an individual;
*between = a study with betweenpct() percentage points more individuals at this level (display only)
cap program drop ipd_ecoprint
program define ipd_ecoprint
	syntax , matrix(name) [betweenpct(real 10) level(real 95)]
	
	local z = invnormal(1 - (1 - `level'/100)/2)
	local pct = strtrim("`: di %9.0g `betweenpct''")
	di as txt _n "{hline 113}"
	di as txt "Within- and between-study effects (individual participant data), odds ratios"
	di as txt "{hline 113}"
	di as txt %24s "Covariate" " {c |}" %9s "Within" %8s "Lower" %8s "Upper" " {c |}" %9s "Between" %8s "Lower" %8s "Upper" %10s "per" %15s "Study range" " {c |}" %7s "p"
	di as txt "{hline 25}{c +}{hline 26}{c +}{hline 51}{c +}{hline 8}"
	local rn : rownames `matrix'
	local r = 0
	foreach t of local rn {
		local ++r
		local lab `"${metapreg_ecol`r'}"'
		if `"`lab'"' == "" local lab "`t'"
		if ustrlen(`"`lab'"') > 24 local lab = usubstr(`"`lab'"', 1, 23) + "~"
		local cat = `matrix'[`r', 9]
		local s = cond(`cat', `betweenpct'/100, 1)
		local w = `matrix'[`r', 1]
		local sw = `matrix'[`r', 2]
		local b = `matrix'[`r', 3]*`s'
		local sb = `matrix'[`r', 4]*`s'
		if `cat' {
			local per "`pct' pts"
			local rng = strtrim("`: di %5.1f 100*`matrix'[`r', 7]'") + "%-" + strtrim("`: di %5.1f 100*`matrix'[`r', 8]'") + "%"
		}
		else {
			local per "1 unit"
			local rng = strtrim("`: di %9.2f `matrix'[`r', 7]'") + "-" + strtrim("`: di %9.2f `matrix'[`r', 8]'")
		}
		di as txt %24s `"`lab'"' " {c |}" as res %9.2f exp(`w') %8.2f exp(`w' - `z'*`sw') %8.2f exp(`w' + `z'*`sw') ///
			as txt " {c |}" as res %9.2f exp(`b') %8.2f exp(`b' - `z'*`sb') %8.2f exp(`b' + `z'*`sb') ///
			as txt %10s "`per'" %15s "`rng'" " {c |}" as res %7.3f `matrix'[`r', 6]
	}
	di as txt "{hline 25}{c BT}{hline 26}{c BT}{hline 51}{c BT}{hline 8}"
	di as txt "NOTE: Within = effect within studies (the estimate to interpret); Between = effect across study means/proportions"
	di as txt "      (ecological: can be confounded by study-level differences). p: test within = between (contextual effect = 0)"
	di as txt "NOTE: categorical covariates: Within = this level vs the base level for an individual; Between = a study with"
	di as txt "      `pct' percentage points more individuals at this level (betweenpct(`pct')); read it against the study range"
end

cap program drop ipd_codecat
program define ipd_codecat
	syntax [, catvars(string)]
	
	//metapreg treats a numeric covariate as categorical only if a value label with the same name is attached
	if "`catvars'" != "" {
		foreach v of local catvars {
			cap confirm string variable `v'
			if _rc != 0 {
				local vl : value label `v'
				//Recode to 1..k (keeping order and labels): parts of metapreg assume codes 1..k
				qui levelsof `v', local(levs)
				local nlevs : word count `levs'
				local firstlev : word 1 of `levs'
				local lastlev : word `nlevs' of `levs'
				if (`firstlev' != 1) | (`lastlev' != `nlevs') {
					tempvar recoded
					tempname newlab
					qui gen `recoded' = .
					local j = 0
					foreach l of local levs {
						local ++j
						local lab : label (`v') `l'
						qui replace `recoded' = `j' if `v' == `l'
						label define `newlab' `j' `"`lab'"', modify
					}
					local vlab : variable label `v'
					drop `v'
					rename `recoded' `v'
					if `"`vlab'"' != "" label var `v' `"`vlab'"'
					label copy `newlab' `v', replace
					label values `v' `v'
				}
				else if "`vl'" != "`v'" {
					label copy `vl' `v', replace
					label values `v' `v'
				}
			}
		}
	}

end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*IPD: prepare one row per patient for the existing engine (route 2)
*Total = 1; patient-level continuous covariates split into within-study and between-study parts
cap program drop ipd_bernoulli
program define ipd_bernoulli, rclass
	syntax varlist, STudyid(varname) [by(string) catvars(string) contpat(string) catpat(string) noSPLit noCOLlapse keep(string)]
	
	gettoken y covars : varlist
	
	foreach v in Events Total {
		cap confirm new variable `v'
		if _rc != 0 {
			di as error "ipd: variable `v' already exists; rename or drop it"
			exit 110
		}
	}
	
	ipd_codecat, catvars(`catvars')
	
	local newcovars
	foreach v of local covars {
		local splitvars "$metapreg_splitvars"
		if `: list v in contpat' & "`split'" == "" & ("`splitvars'" == "" | `: list v in splitvars') {
			local wv = substr("`v'", 1, 26) + "within"
			local bv = substr("`v'", 1, 25) + "between"
			confirm new variable `wv' `bv'
			qui bys `studyid' : egen double `bv' = mean(`v')
			qui gen double `wv' = `v' - `bv'
			//between part centred on the overall (patient) mean: otherwise the intercept is an extrapolation to a
			//study mean of 0 and nearly collinear with it (e.g. age ~ 30 gives mu ~ -43, SE ~ 11)
			qui sum `v', meanonly
			qui replace `bv' = `bv' - r(mean)
			//globals indexed by position in $metapreg_ipdsplit (names keyed by the variable could exceed 32 characters)
			global metapreg_ipdsplit "$metapreg_ipdsplit `v'"
			local ix : word count $metapreg_ipdsplit
			global metapreg_ipdg`ix' = r(mean)
			label var `wv' "`v': within-study (centred on the study mean)"
			label var `bv' "`v': study mean (centred on the overall mean)"
			//range of the study means (ecological table)
			qui sum `bv', meanonly
			global metapreg_ipdr`ix' "`=r(min) + ${metapreg_ipdg`ix'}' `=r(max) + ${metapreg_ipdg`ix'}'"
			local newcovars "`newcovars' `wv' `bv'"
		}
		else {
			local newcovars "`newcovars' `v'"
		}
	}
	//Categorical covariates varying within studies (Mundlak): the level indicators stay in the model as i.var (their
	//coefficients are then the within-study contrasts) and, per non-base level, the study proportion of that level
	//(centred on the overall proportion) is added. Its coefficient is the contextual effect (between - within);
	//between = within + contextual. The level rows, contrasts and tests of i.var keep their meaning (within).
	if "`split'" == "" {
		foreach v of local catpat {
			tempvar vcode
			cap confirm string variable `v'
			if _rc == 0 {
				//coded as metapreg codes a string covariate: sorted levels 1..k, base = first
				qui encode `v', gen(`vcode')
			}
			else {
				qui gen `vcode' = `v'
				local vvl : value label `v'
				if "`vvl'" != "" label values `vcode' `vvl'
			}
			qui levelsof `vcode', local(vlevs)
			gettoken vbase vlevs : vlevs
			local vlabs
			foreach j of local vlevs {
				local bv = substr("`v'", 1, 22) + "`j'between"
				confirm new variable `bv'
				tempvar ind
				qui gen byte `ind' = (`vcode' == `j') if !missing(`vcode')
				qui bys `studyid' : egen double `bv' = mean(`ind')
				qui sum `ind', meanonly
				local gp = r(mean)
				qui replace `bv' = `bv' - `gp'
				qui sum `bv', meanonly
				local jlab : label (`vcode') `j'
				//globals indexed by position in $metapreg_ipdbetween (name-keyed globals could exceed 32 characters)
				global metapreg_ipdbetween "$metapreg_ipdbetween `bv'"
				local kx : word count $metapreg_ipdbetween
				global metapreg_ipdcp`kx' = `gp'
				global metapreg_ipdcr`kx' "`=r(min) + `gp'' `=r(max) + `gp''"
				global metapreg_ipdcl`kx' `"`v' = `jlab'"'
				global metapreg_ipdcc`kx' "`j'"
				global metapreg_ipdcv`kx' "`v'"
				label var `bv' `"`=substr(`"`v' = `jlab': study proportion, centred on the overall"', 1, 80)'"'
				local newcovars "`newcovars' `bv'"
				drop `ind'
			}
			drop `vcode'
			global metapreg_ipdcatsplit "$metapreg_ipdcatsplit `v'"
		}
	}
	//Collapse to Events/Total per study x covariate pattern: patients with the same covariates (and study, arm) share
	//all fixed and random effects, so the binomial likelihood equals the Bernoulli likelihood. The within/between parts
	//are computed on the patients above and are constant within a pattern.
	if "`collapse'" == "" {
		local byvars "`studyid' `by' `covars' `newcovars'"
		local byvars : list uniq byvars
		ipd_keepfirst, byvars(`byvars') keep(`keep')
		local keepfirst "`r(first)'"
		//collapse relabels the kept variables "(first) ...": put their own labels back
		local keepvars : subinstr local keepfirst "(first)" "", word
		local k = 0
		foreach v of local keepvars {
			local ++k
			local keeplab`k' : variable label `v'
		}
		qui collapse (sum) Events = `y' (count) Total = `y' `keepfirst', by(`byvars')
		local k = 0
		foreach v of local keepvars {
			local ++k
			label var `v' `"`keeplab`k''"'
		}
		label var Events "Events"
		label var Total "Total"
		return local varlist "Events Total `newcovars'"
	}
	else {
		qui gen byte Total = 1
		label var Total "Total"
		return local varlist "`y' Total `newcovars'"
	}
end

**++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*IPD: collapse to Events/Total per study x covariate pattern (route 1)
cap program drop ipd_collapse
program define ipd_collapse, rclass
	syntax varlist, STudyid(varname) [by(varname) catvars(string) keep(string)]

	gettoken y covars : varlist

	foreach v in Events Total {
		cap confirm new variable `v'
		if _rc != 0 {
			di as error "ipd: variable `v' already exists; rename or drop it"
			exit 110
		}
	}

	ipd_codecat, catvars(`catvars')

	local byvars "`studyid' `by' `covars'"
	local byvars : list uniq byvars
	ipd_keepfirst, byvars(`byvars') keep(`keep')
	local keepfirst "`r(first)'"
	//collapse relabels the kept variables "(first) ...": put their own labels back
	local keepvars : subinstr local keepfirst "(first)" "", word
	local k = 0
	foreach v of local keepvars {
		local ++k
		local keeplab`k' : variable label `v'
	}
	collapse (sum) Events = `y' (count) Total = `y' `keepfirst', by(`byvars')
	local k = 0
	foreach v of local keepvars {
		local ++k
		label var `v' `"`keeplab`k''"'
	}
	label var Events "Events"
	label var Total "Total"

	return local varlist "Events Total `covars'"
end


*IPD: lcols/rcols/sortby variables kept through the collapse to covariate patterns; they must be constant within a
*pattern (study, arm and covariates), else they cannot be shown per study row
cap program drop ipd_keepfirst
program define ipd_keepfirst, rclass
	syntax , byvars(string) [keep(string)]
	local keep : list keep - byvars
	local first
	if strtrim("`keep'") == "" exit
	tempvar g d
	qui egen `g' = group(`byvars'), missing
	foreach v of local keep {
		cap confirm variable `v'
		if _rc continue
		cap drop `d'
		qui bysort `g' (`v'): gen byte `d' = (`v'[1] != `v'[_N])
		qui count if `d'
		if r(N) {
			di as error "`v' (lcols/rcols/sortby) varies within a study (and arm); with ipd show a summary of it instead,"
			di as error "e.g. lcols(`v'm=mean(`v')): computed over the individuals of each study row"
			exit 459
		}
		local first "`first' `v'"
	}
	if "`first'" != "" return local first "(first) `first'"
end



/*Mata functions used by metapreg (simulation, degenerate-fit check) are in Utils\lmetapreg.do -> lmetapreg.mlib*/
