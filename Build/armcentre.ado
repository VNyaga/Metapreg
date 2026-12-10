*! version 1.0.0 09Dec2026  Victoria N Nyaga
*! armcentre: centre an arm-specific (e.g. treated-only) covariate within the arm in which it varies
*! companion to metapreg; works with any two-arm data (aggregate rows or individual participants)
cap program drop armcentre
program define armcentre, rclass
	version 14.0
	syntax varname(numeric) [if] [in], ARM(varname) GENerate(name) [AT(real -999999.123) REPLACE]

	local x `varlist'
	marksample touse, novarlist
	qui replace `touse' = 0 if missing(`arm')

	if "`replace'" == "" confirm new variable `generate'
	else cap drop `generate'

	//the two arms
	tempvar armg
	qui egen `armg' = group(`arm') if `touse'
	qui sum `armg', meanonly
	if r(max) != 2 {
		di as error "arm(`arm') must have exactly two levels in the sample (it has `=r(max)')"
		exit 198
	}

	//which arm is constant (the reference arm) and which varies
	local cstarm
	local varyarm
	forvalues a = 1/2 {
		qui sum `x' if `touse' & `armg' == `a'
		if r(N) == 0 {
			di as error "`x' has no non-missing values in one arm"
			exit 2000
		}
		if r(min) == r(max) {
			local cstarm `a'
			local cstval = r(min)
		}
		else local varyarm `a'
	}
	if "`cstarm'" == "" | "`varyarm'" == "" {
		if "`cstarm'" == "" di as error "`x' varies in both arms: not an arm-specific covariate, nothing to centre"
		else di as error "`x' is constant in both arms: nothing to centre"
		exit 198
	}

	//labels of the arms (value label, string or number)
	forvalues a = 1/2 {
		qui levelsof `arm' if `touse' & `armg' == `a', local(lv) clean
		cap confirm string variable `arm'
		if _rc {
			local ll : label (`arm') `lv'
			local armlab`a' `"`ll'"'
		}
		else local armlab`a' `"`lv'"'
	}

	//centring value: the mean in the varying arm (every row counts once), or at()
	qui sum `x' if `touse' & `armg' == `varyarm'
	local xmean = r(mean)
	local xmin = r(min)
	local xmax = r(max)
	if `at' == -999999.123 {
		local c = `xmean'
		local ctxt "its mean"
	}
	else {
		local c = `at'
		local ctxt "`at'"
		if `c' < `xmin' | `c' > `xmax' {
			di as txt "NOTE: at(`at') is outside the observed range of `x' in `arm' = `armlab`varyarm'' (`=strofreal(`xmin', "%9.0g")'-`=strofreal(`xmax', "%9.0g")'): extrapolation"
		}
	}

	qui gen double `generate' = cond(`armg' == `varyarm', `x' - `c', 0) if `touse' & !missing(`x')
	label var `generate' `"`x' - `=strofreal(`c', "%9.0g")' in `arm' = `armlab`varyarm''; 0 in `arm' = `armlab`cstarm''"'
	char `generate'[armcentre] `"`x' = `=strofreal(`c', "%9.0g")' in `arm' = `armlab`varyarm''"'

	di as txt "`generate' = `x' - " as res strofreal(`c', "%9.0g") as txt " (`ctxt') in `arm' = `armlab`varyarm''; 0 in `arm' = `armlab`cstarm'' (where `x' = `=strofreal(`cstval', "%9.0g")')"
	di as txt "The `arm' effect in a model with `generate' is the effect at `x' = " as res strofreal(`c', "%9.0g") as txt " in `arm' = `armlab`varyarm''"

	return scalar at = `c'
	return scalar mean = `xmean'
	return scalar min = `xmin'
	return scalar max = `xmax'
	return scalar constant = `cstval'
	return local arm "`arm'"
	return local varyarm `"`armlab`varyarm''"'
	return local constarm `"`armlab`cstarm''"'
end
