/*
Name:	lmetapreg.do
Creator:	Victoria N Nyaga
Date: 19th October 2018
Purpose:	Facilitate maintanance of mata functions in lmetaprop.mlib.
			These functions are used in metapreg.

NOTE:	THE LIBRARY THAT IS SHIPPED (Build\lmetapreg.mlib) SHOULD ALWAYS BE BUILT IN STATA 14.
		A library built in a newer Stata is ignored by the older ones ("too new to be run by this version of Stata")
		and metapreg then fails there; a library built in Stata 14 works in every later version.
		After every change of this file, in Stata 14:
			do C:\DATA\WIV\Projects\GitHub\Metapreg\Utils\buildlib14.do
		and commit Build\lmetapreg.mlib. Running this file itself only builds the library in the PLUS folder of this
		computer (see cd below), for tests: do not copy that one to Build.
*/

cd "C:\ado\plus\l"
*cd "C:\DATA\WIV\Projects\GitHub\Metapreg\Build\"
mata:mata mlib create lmetapreg, replace

version 14.0 
//the functions use undeclared variables: compile with matastrict off (a session or Stata 19 setting may have it on)
mata: mata set matastrict off
mata:
	mata clear

//************************************************************************ Added 7.12.2020
	void hetgrp(real rowvector ES, real rowvector se) {
			real scalar mu, chisq, g, diff
			g = length(se)
			ones = J(1, g, 1)
			
			mu = (sum(ES :/ (se :* se)))/ sum(ones :/ (se :* se))
			MU = J(1, g, mu)
			diff = (ES - MU)
			chisq = sum((diff :* diff) :*(ones :/ (se :* se)))
			st_local("chisq", chisq)
	}

//************************************************************************
	void bayesRR(real rowvector x, real scalar nsim, real scalar seed) {

		rseed(seed)
		real scalar a1, b1, a2, b2, prop1, prop2
		RR = J(nsim, 1, .)
		
		a1 = x[1]
		b1 = x[2]
		a2 = x[3]
		b2 = x[4]
		
		for (i=1; i<=nsim; i++) {
			prop1 = rbeta(1, 1, a1, b1)
			prop2 = rbeta(1, 1, a2, b2)		
			RR[i] = prop1/prop2
		}

		st_matrix("RR", RR)
	}
//************************************************************************	
	void cml_ci(real rowvector x, real scalar alpha) {
	
	real scalar a, b, c, d, n, p1, p0, RR, inits_l, inits_u

	ci = J(1, 2, .)

	a = x[1]
	b = x[2]
	c = x[3]
	d = x[4]
	
	n = a + b + c + d
	
	p1 = (a + b)/n
	p0 = (a + c)/n
	
	RR = p1/p0
	
	inits_l = RR*exp(-1*invnormal(1 - alpha/2)*sqrt((b + c)/((a + b)*(a + c))))*0.9
	inits_u = RR*exp(invnormal(1 - alpha/2)*sqrt((b + c)/((a + b)*(a + c))))*1.1	
		
	S = solvenl_init()
	solvenl_init_evaluator(S, &cmlfun())
	solvenl_init_type(S, "zero")
	solvenl_init_technique(S, "newton")
	solvenl_init_numeq(S, 1)
	solvenl_init_narguments(S, 1)	
	
	//solvenl_init_argument(S, 1, (a, b, c, n, alpha, 1))
	solvenl_init_argument(S, 1, (a, b, c, n, alpha))
	solvenl_init_startingvals(S, inits_l)
	solvenl_init_iter_log(S, "off")
	lower = solvenl_solve(S)

	//solvenl_init_argument(S, 1, (a, b, c, n, alpha, -1))
	solvenl_init_startingvals(S, inits_u)
	solvenl_init_iter_log(S, "off")
	upper = solvenl_solve(S)
	
	ci = (lower, upper)
	st_matrix("ci", ci)
}
//************************************************************************
//score
//	void fun(real scalar RR, real scalar y, real rowvector x){
//		a = x[1]
//		b = x[2]
//		c = x[3]
//		n = x[4]
//		alpha = x[5]
//		sign = x[6]
//		
//		real scalar p10_tilde
//		real scalar p01_tilde
//		
//		z_alpha = invnormal(alpha/2)
//		
//		A = n*(1 + RR)
//		B = (c + a)*RR^2 - (a + b + 2*c)
//		C = c*(1 - RR)*(a + b + c)/n
//		p01_tilde = (-B + sqrt(B^2 - 4*A*C))/(2*A)
//		p10_tilde = ((a + b + c)/n - p01_tilde)/RR
//		y = ((b + a - (a + c)*RR)/(RR*(2*p01_tilde + p10_tilde*(RR - 1))))/sqrt((n)/(RR*(2*p01_tilde + p10_tilde*(RR - 1)))) + sign*z_alpha
//	}
//************************************************************************
	void cmlfun(real scalar RR, real scalar y, real rowvector df){
		n11 = df[1] 
		n10 = df[2]
		n01 = df[3]
		n00 = df[4]
		alpha = df[5]

		n = n11 + n01 + n10 + n00
		
		p1_hat = (n11 + n10)/n
		p0_hat = (n11 + n01)/n
		p01_hat = n01/n
		p10_hat = n10/n
		p00_hat = n00/n       

		p10_tilde =(-p1_hat + (RR^2)*(p0_hat + 2*p10_hat) + sqrt((p1_hat - (RR^2)*p0_hat)^2 + 4*(RR^2)*p10_hat*p01_hat))/(2*RR*(RR + 1))
		p01_tilde = RR*p10_tilde - (RR - 1)*(1 - p00_hat)
		y = n*((p1_hat - RR*p0_hat)^2)/(RR*(p10_tilde + p01_tilde)) - invnormal(alpha/2)^2
	}
//************************************************************************	
	void koopmancifun(real scalar RR, real scalar y, real rowvector x){
		x1 = x[1]
		n1 = x[2]
		x2 = x[3]
		n2 = x[4]
		level = x[5]
	
		real scalar p1_tilde
		
		ki = invchi2(1, 1 - level)		
		
		p1_tilde = (RR*(n1 + x2) + x1 + n2 - sqrt((RR*(n1 + x2) + x1 + n2)^2 - 4*RR*(n1 + n2)*(x1 + x2)))/(2*(n1 + n2))
		y = (((x1 - n1*p1_tilde)^2)/(n1*p1_tilde*(1 - p1_tilde)))*(1 + (n1*(RR - p1_tilde))/(n2*(1 - p1_tilde))) -  ki
	}

//************************************************************************
	void bootpi_matchre(real rowvector x, real scalar breps, real scalar seed){		
		
		rseed(seed)
		real scalar b0, b1, s_b0, v_b0_plus_b1, tausq, w_tausq
		predodds = J(breps, 2, .)
		predRR = J(breps, 1, .)
		
		b0 = x[1]
		b1 = x[2]
		v_b0 = x[3]
		v_b0_plus_b1 = x[4]
		tausq = x[5]
		w_tausq = x[6]		
		
		for (i=1; i<=breps; i++) {
			predodds[i, 1] = rnormal(1, 1, b0, sqrt(w_tausq + tausq + v_b0))
			predodds[i, 2] = rnormal(1, 1, b0 + b1, sqrt(w_tausq + tausq + v_b0_plus_b1))
			predRR[i, 1] = invlogit(predodds[i, 2])/invlogit(predodds[i, 1])						
		}
		st_matrix("predRR", predRR)
	}

//************************************************************************
	void bootpi_matchfe(real rowvector x, real scalar breps, real scalar seed){		
		
		rseed(seed)
		real scalar b0, b1, v_b0, v_b0_plus_b1, tausq
		predodds = J(breps, 2, .)
		predRR = J(breps, 1, .)
		
		b0 = x[1]
		b1 = x[2]
		v_b0 = x[3]
		v_b0_plus_b1 = x[4]
		tausq = x[5]		
		
		for (i=1; i<=breps; i++) {
			predodds[i, 1] = rnormal(1, 1, b0, sqrt(tausq + v_b0))
			predodds[i, 2] = rnormal(1, 1, b0 + b1, sqrt(tausq + v_b0_plus_b1))
			predRR[i, 1] = invlogit(predodds[i, 2])/invlogit(predodds[i, 1])						
		}
		st_matrix("predRR", predRR)
	}

//************************************************************************
//Added on 17 Jan 2019
void koopman_ci(real rowvector v, real scalar alpha) {
	real scalar zstar, x, m, y, n, CIL, CIU, nrat, varhat
	
	zstar = invnormal(1 - alpha/2)
	x = v[1] 
	m = v[2] 
	y = v[3] 
	n = v[4] 
	
	if (x == 0 & y == 0) {
		CIL = 0
		CIU = .
	}
	else {
	    a1 = n * (n * (n + m) * x + m * (n + x) * (zstar^2))
        a2 = -n * (n * m * (y + x) + 2 * (n + m) * y * x + m * (n + y + 2 * x) * (zstar^2))
        a3 = 2 * n * m * y * (y + x) + (n + m) * (y^2) * x + n * m * (y + x) * (zstar^2)
        a4 = -m * (y^2) * (y + x)
        b1 = a2/a1
        b2 = a3/a1
        b3 = a4/a1
        c1 = b2 - (b1^2)/3
        c2 = b3 - b1 * b2/3 + 2 * (b1^3)/27
        ceta = (acos(sqrt(27) * c2/(2 * c1 * sqrt(-c1))))
        t1 = (-2 * sqrt(-c1/3) * cos(pi()/3 - ceta/3))
        t2 = (-2 * sqrt(-c1/3) * cos(pi()/3 + ceta/3))
        t3 = (2 * sqrt(-c1/3) * cos(ceta/3))
        p01 = t1 - b1/3
        p02 = t2 - b1/3
        p03 = t3 - b1/3
        p0sum = p01 + p02 + p03
        p0up = min((p01, p02, p03))
        p0low = p0sum - p0up - max((p01, p02, p03))
        
        rat = (x/m)/(y/n)
        nrat = (x/m)/(y/n)
        varhat = (1/x) - (1/m) + (1/y) - (1/n)
        
        if ((x == 0) & (y != 0)) {
            nrat = ((x + 0.5)/m)/(y/n)
            varhat = (1/(x + 0.5)) - (1/m) + (1/y) - (1/n)
        }
        if ((y == 0) & (x != 0)) {
            nrat = (x/m)/((y + 0.5)/n)
            varhat = (1/x) - (1/m) + (1/(y + 0.5)) - (1/n)
        }
        if ((y == n) & (x == m)) {
            nrat = 1
            varhat = (1/(m - 0.5)) - (1/m) + 1/(n - 0.5) - (1/n)
        }
        La = nrat * exp(-1 * zstar * sqrt(varhat)) * 1/4
        Ha = nrat
	
	if ((x != 0) & (y == 0)) {
	  if (x == m) {
		CIL = (1 - (m - x) * (1 - p0low)/(y + m - (n + m) * p0low))/p0low
		CIU = .
	  }
	  else {
		S = solvenl_init()
		solvenl_init_evaluator(S, &U())
		solvenl_init_type(S, "zero")
		solvenl_init_technique(S, "newton")
		solvenl_init_numeq(S, 1)
		solvenl_init_narguments(S, 1)	
		solvenl_init_argument(S, 1, (x, m, y, n, alpha))
		solvenl_init_startingvals(S, La)
		solvenl_init_iter_log(S, "off")
		
		CIL = solvenl_solve(S)
		CIU = .
	  }
	}
	
	if ((x == 0) & (y != n)) {
		S = solvenl_init()
		solvenl_init_evaluator(S, &U())
		solvenl_init_type(S, "zero")
		solvenl_init_technique(S, "newton")
		solvenl_init_numeq(S, 1)
		solvenl_init_narguments(S, 1)	
		solvenl_init_argument(S, 1, (x, m, y, n, alpha))
		solvenl_init_startingvals(S, Ha)
		solvenl_init_iter_log(S, "off")
		
		CIU = solvenl_solve(S)
		CIL = 0
	}
	
	if (((x == m) | (y == n)) & (y != 0)) {
	  if ((x == m) & (y == n)) {
		CIL = m/(m + invchi2(1, 1 - alpha))
		CIU = (n + invchi2(1, 1 - alpha))/n	
	  }
	  if ((x == m) & (y != n)) {
		phat1 = x/m
		phat2 = y/n
		phihat = phat2/phat1
		phiu = 1.1 * phihat
		r = 0
		while (r >= -zstar) {
		  a = (m + n) * phiu
		  b = -((x + n) * phiu + y + m)
		  c = x + y
		  p1hat = (-b - sqrt(b^2 - 4 * a * c))/(2 * a)
		  p2hat = p1hat * phiu
		  q2hat = 1 - p2hat
		  var = (m * n * p2hat)/(n * (phiu - p2hat) + m * q2hat)
		  r = ((y - n * p2hat)/q2hat)/sqrt(var)
		  phiu1 = phiu
		  phiu = 1.0001 * phiu1
		}
		CIU = (1 - (m - x) * (1 - p0up)/(y + m - (n + m) * p0up))/p0up
		CIL = 1/phiu1
	  }
	  
	  if ((y == n) & (x != m)) {
		phat2 = y/n
		phat1 = x/m
		phihat = phat1/phat2
		phil = 0.95 * phihat
		r = 0
		if (x != 0) {
		  while (r <= zstar) {
			a = (n + m) * phil
			b = -((y + m) * phil + x + n)
			c = y + x
			p1hat = (-b - sqrt(b^2 - 4 * a * c))/(2 * a)
			p2hat = p1hat * phil
			q2hat = 1 - p2hat
			var = (n * m * p2hat)/(m * (phil - p2hat) + n * q2hat)
			r = ((x - m * p2hat)/q2hat)/sqrt(var)
			CIL = phil
			phil = CIL/1.0001
		  }
		}
		
		phiu = 1.1 * phihat
		if (x == 0) {
		  CIL = 0
		  if (n < 100) {
			phiu =  0.01
		  }
		  else {
			phiu = 0.001
		  }
		}
		
		r = 0
		while (r >= -zstar) {
		  a = (n + m) * phiu
		  b = -((y + m) * phiu + x + n)
		  c = y + x
		  p1hat = (-b - sqrt(b^2 - 4 * a * c))/(2 * a)
		  p2hat = p1hat * phiu
		  q2hat = 1 - p2hat
		  var = (n * m * p2hat)/(m * (phiu - p2hat) + n * q2hat)
		  r = ((x - m * p2hat)/q2hat)/sqrt(var)
		  phiu1 = phiu
		  phiu = 1.0001 * phiu1
		}
		
		CIU = phiu1
	  }
	}
	
	else if ((y != n) & (x != m) & (x != 0) & (y != 0)) {
	
		inits_l = rat*exp(-1*invnormal(1 - alpha/2)*sqrt(1/x + 1/y - 1/m - 1/n))
		inits_u = rat*exp(invnormal(1 - alpha/2)*sqrt(1/x  + 1/y - 1/n - 1/m))
		
		S = solvenl_init()
		solvenl_init_evaluator(S, &koopmancifun())
		solvenl_init_type(S, "zero")
		solvenl_init_technique(S, "newton")
		solvenl_init_numeq(S, 1)
		solvenl_init_narguments(S, 1)	
		solvenl_init_argument(S, 1, (x, m, y, n, alpha))
		solvenl_init_startingvals(S, inits_l)
		solvenl_init_iter_log(S, "off")
		CIL = solvenl_solve(S)
	  
		S = solvenl_init()
		solvenl_init_evaluator(S, &koopmancifun())
		solvenl_init_type(S, "zero")
		solvenl_init_technique(S, "newton")
		solvenl_init_numeq(S, 1)
		solvenl_init_narguments(S, 1)	
		solvenl_init_argument(S, 1, (x, m, y, n, alpha))
		solvenl_init_startingvals(S, inits_u)
		solvenl_init_iter_log(S, "off")
		CIU = solvenl_solve(S)
	}
}
	ci = (CIL, CIU)
	
	st_matrix("ci", ci)	
}
//************************************************************************	  
void U(real scalar a, real scalar r, real rowvector v){

	real scalar phat
	x = v[1] 
	m = v[2] 
	y = v[3] 
	n = v[4]
	alpha = v[5]
	
	phat = (a * (m + y) + x + n - ((a * (m + y) + x + n)^2 - 4 * a * (m + n) * (x + y))^0.5)/(2 * (m + n))
	r = (((x - m * phat)^2)/(m * phat * (1 - phat))) * (1 + (m * (a - phat))/(n * (1 - phat))) - invchi2(1, 1 - alpha)
}
//************************************************************************	
void U0(real scalar a, real scalar r, real rowvector v){

	m = v[2] 
	n = v[4]
	alpha = v[5]
	
	if (a <= 1) {
		r = m * (1 - a)/a - invchi2(1, 1 - alpha)
	}
	else {
		r = (n * (a - 1)) - invchi2(1, 1 - alpha)
	}
}
//************************************************************************	
/*
void numint_fe(real scalar len) {
	nu = st_data(., ("nu_b"))
	Ocoef = st_matrix("e(b)")
	ncols = cols(Ocoef)
	sigma_u = exp(Ocoef[ncols])

	pi = J(len, 1, .)
	u = range(0.001, 0.999, 0.001)
	z = invnormal(u)*sigma_u

	for (i=1; i<=len; i++) {
		nu_i = J(999, 1, nu[i])
		pi[i] = mean(invlogit(nu_i + z))
	}

	st_store(., "pi_int", pi)
}
*/
//************************************************************************
/*void numint_re(real scalar len) {
	nu = st_data(., ("nu_b"))
	Ocoef = st_matrix("e(b)")
	ncols = cols(Ocoef)
	sigma_u = exp(Ocoef[ncols-1])
	sigma_t = exp(Ocoef[ncols])

	pi = J(len, 1, .)
	u = range(0.001, 0.999, 0.001)
	z_u = invnormal(u)*sigma_u
	z_t = invnormal(u)*sigma_t

	for (i=1; i<=len; i++) {
		nu_i = J(999, 1, nu[i])
		pi[i] = mean(invlogit(nu_i + z_u + z_t))
	}

	st_store(., "pi_int", pi)
}*/


//************************************************************************ Added 26.11.2026 (metapreg_beta)
//Simulation of the study effects (exact conditional posterior), cell/row summaries, paired designs,
//degenerate-fit check. Moved from metapreg_beta.ado.
/*
Simulation of the study-specific proportions (postsim_frequentist, general design)
Per draw s: (beta_s, tau2_s) from drawnorm (joint N(b, V)).
Study effect u_j: drawn from its exact conditional posterior given the study's own data and (beta_s, tau2_s):
	log posterior = sum_rows [y*log(p) + (n - y)*log(1 - p)] - u^2/(2*tau2_s), p = invlink(X*beta_s + u);
	mode by damped Fisher scoring (step cap 2, step-halving; start at the EB estimate), then 20 steps of
	independence Metropolis-Hastings with proposal N(mode, (1.5 sd)^2), sd from the curvature at the mode.
	Paired designs (metapreg_pairsim): the same for the q <= 2 study effects (intercept/slope), Newton from 0.
The study's characteristics stay fixed; beta and tau2 uncertainty both propagate.
(25.11.2026 version, kept below as a comment: u_j = EB + se(EB)*z, i.e. tau2 and beta fixed in the study effect.)
*/

//Summaries of the simulations (postsim_summary_p/_r): weighted mean over the selected rows, per draw.
//Row j's draws are in variable <prefix><idx_j> (observations = draws); weights from wvar ("" = 1).
//Creates genvar (double) = sum_j w_j*draw_j / sum_j w_j; missing where any selected draw is missing.
//Does nothing if a <prefix><idx> variable does not exist (e.g. no new-study draws).
void metapreg_wmean(string scalar prefix, string scalar idxvar, string scalar wvar, string scalar touse,
	string scalar genvar)
{
	real colvector idx, w, m, miss
	real matrix D
	string rowvector names
	real scalar k
	
	idx = st_data(., idxvar, touse)
	if (rows(idx) == 0) return
	if (wvar == "") w = J(rows(idx), 1, 1)
	else w = st_data(., wvar, touse)
	names = (prefix :+ strtrim(strofreal(idx, "%20.0f")))'
	for (k = 1; k <= cols(names); k++) {
		if (_st_varindex(names[k]) >= .) return
	}
	D = st_data(., names)
	miss = (rowmissing(D) :> 0)
	m = (editmissing(D, 0)*w) :/ sum(w)
	if (any(miss)) m[selectindex(miss)] = J(sum(miss), 1, .)
	(void) st_addvar("double", genvar)
	st_store(., genvar, m)
}

//Separated data (all events or no events in the subset): set the simulated values of the selected rows to value
void metapreg_fillsep(string scalar prefix, string scalar idxvar, string scalar touse, real scalar value)
{
	real colvector idx, v
	string scalar name
	real scalar k
	
	idx = st_data(., idxvar, touse)
	for (k = 1; k <= rows(idx); k++) {
		name = prefix + strtrim(strofreal(idx[k], "%20.0f"))
		if (_st_varindex(name) >= .) continue
		v = st_data(., name)
		if (sum(v :< .) > 0) v[selectindex(v :< .)] = J(sum(v :< .), 1, value)
		st_store(., name, v)
	}
}

//Paired designs: per study pair (gid), the ratios/differences of the simulated row proportions
//postsim__phat_<rid> of the pair's two rows (idpair 2 vs idpair 1):
//creates postsim__rrhat_<gid>, postsim__rdhat_<gid>, postsim__lrrhat_<gid>, postsim__orhat_<gid>, postsim__lorhat_<gid>
void metapreg_pairvars(string scalar ridvar, string scalar gidvar, string scalar pairvar, string scalar touse, | string scalar kind)
{
	//kind == "new" (prediction): from postsim__pnew_<rid> to postsim__<m>new_<gid>; default postsim__phat_ -> postsim__<m>hat_
	real colvector rid, gid, pair, ids, p1, p2, rr, orr, r1, r2
	real scalar k
	string scalar g, pin, sfx
	
	pin = "postsim__phat_"
	sfx = "hat_"
	if (args() >= 5) {
		if (kind == "new") {
			pin = "postsim__pnew_"
			sfx = "new_"
		}
	}
	rid = st_data(., ridvar, touse)
	gid = st_data(., gidvar, touse)
	pair = st_data(., pairvar, touse)
	ids = uniqrows(gid)
	for (k = 1; k <= rows(ids); k++) {
		r1 = select(rid, (gid :== ids[k]) :& (pair :== 1))
		r2 = select(rid, (gid :== ids[k]) :& (pair :== 2))
		if (rows(r1) != 1 | rows(r2) != 1) continue
		p1 = st_data(., pin + strtrim(strofreal(r1, "%20.0f")))
		p2 = st_data(., pin + strtrim(strofreal(r2, "%20.0f")))
		rr = p2 :/ p1
		orr = (p2 :/ (1 :- p2)) :/ (p1 :/ (1 :- p1))
		g = strtrim(strofreal(ids[k], "%20.0f"))
		(void) st_addvar("double", "postsim__rr" + sfx + g)
		st_store(., "postsim__rr" + sfx + g, rr)
		(void) st_addvar("double", "postsim__rd" + sfx + g)
		st_store(., "postsim__rd" + sfx + g, p2 - p1)
		(void) st_addvar("double", "postsim__lrr" + sfx + g)
		st_store(., "postsim__lrr" + sfx + g, ln(rr))
		(void) st_addvar("double", "postsim__or" + sfx + g)
		st_store(., "postsim__or" + sfx + g, orr)
		(void) st_addvar("double", "postsim__lor" + sfx + g)
		st_store(., "postsim__lor" + sfx + g, ln(orr))
	}
}

//Bayesian: postsim__phat_<rid> = _mu1_<rid>/total of row rid (posterior draws of the expected events)
void metapreg_bayesphat(string scalar ridvar, string scalar totalvar, string scalar touse)
{
	real colvector rid, n
	real scalar k
	string scalar j
	
	rid = st_data(., ridvar, touse)
	n = st_data(., totalvar, touse)
	for (k = 1; k <= rows(rid); k++) {
		j = strtrim(strofreal(rid[k], "%20.0f"))
		(void) st_addvar("double", "postsim__phat_" + j)
		st_store(., "postsim__phat_" + j, st_data(., "_mu1_" + j) :/ n[k])
	}
}

//Centile as Stata's -centile- (default): R = (n+1)p/100, linear interpolation between order statistics
real scalar metapreg_centile(real colvector x, real scalar pc)
{
	real colvector v
	real scalar n, R, k
	v = sort(select(x, x :< .), 1)
	n = rows(v)
	if (n == 0) return(.)
	R = (n + 1)*pc/100
	if (R <= 1) return(v[1])
	if (R >= n) return(v[n])
	k = floor(R)
	return(v[k] + (R - k)*(v[k + 1] - v[k]))
}

//IPD comparative, smooth: rows = study arms in cell order (2 per study). From the simulated arm proportions
//(matname: draws x cells) store per arm the median and centiles of p; per study (second arm row) those of
//RR, RD, log RR, OR, log OR. varlist: modelp rr rd lrr or lor, then their lci (6) and uci (6).
void metapreg_ipdsmooth(string scalar matname, real scalar level, string scalar vars)
{
	real matrix P, M
	real colvector p1, p2, x
	real scalar C, c, k, j, lo, hi
	string rowvector vn
	
	P = st_matrix(matname)
	vn = tokens(vars)
	C = cols(P)
	M = J(C, 18, .)
	lo = (100 - level)/2
	hi = 100 - lo
	for (c = 1; c <= C; c++) {
		M[c, 1] = metapreg_centile(P[., c], 50)
		M[c, 7] = metapreg_centile(P[., c], lo)
		M[c, 13] = metapreg_centile(P[., c], hi)
	}
	for (k = 2; k <= C; k = k + 2) {
		p1 = P[., k - 1]
		p2 = P[., k]
		for (j = 2; j <= 6; j++) {
			if (j == 2) x = p2 :/ p1
			if (j == 3) x = p2 - p1
			if (j == 4) x = ln(p2 :/ p1)
			if (j == 5) x = (p2 :/ (1 :- p2)) :/ (p1 :/ (1 :- p1))
			if (j == 6) x = ln((p2 :/ (1 :- p2)) :/ (p1 :/ (1 :- p1)))
			M[k, j] = metapreg_centile(x, 50)
			M[k, j + 6] = metapreg_centile(x, lo)
			M[k, j + 12] = metapreg_centile(x, hi)
		}
	}
	for (j = 1; j <= 18; j++) {
		st_store((1, C), vn[j], M[., j])
	}
}

//inverse link
real colvector metapreg_invlink(real colvector eta, string scalar link)
{
	if (link == "cloglog") return(invcloglog(eta))
	else if (link == "loglog") return(1 :- invcloglog(eta))
	else if (link == "log") return(exp(eta))
	else return(invlogit(eta))
}

//one draw of the study effects (K x 1) given the fixed part eta0 (rows), events y, totals n
//log posterior per study (binomial likelihood + N(0, t2) prior), general design
real colvector metapreg_studylp(real colvector eta0, real colvector u, real colvector y, real colvector n,
	real colvector sidx, real matrix sinfo, real scalar t2, string scalar link)
{
	real colvector p
	p = metapreg_invlink(eta0 + u[sidx], link)
	p = rowmin((rowmax((p, J(rows(p), 1, 1e-300))), J(rows(p), 1, 1 - 1e-16)))
	return(panelsum(y:*ln(p) + (n - y):*ln(1 :- p), sinfo) - 0.5:*u:^2/t2)
}

real colvector metapreg_simstudy(real colvector eta0, real colvector y, real colvector n,
	real colvector sidx, real matrix sinfo, real colvector ustart, real scalar tau2, string scalar link)
{
	K = rows(sinfo)
	t2 = max((tau2, 1e-10))
	u = ustart
	h = 1e-5
	for (it = 1; it <= 100; it++) {
		eta = eta0 + u[sidx]
		p = metapreg_invlink(eta, link)
		p = rowmin((rowmax((p, J(rows(p), 1, 1e-12))), J(rows(p), 1, 1 - 1e-12)))
		dp = (metapreg_invlink(eta :+ h, link) - metapreg_invlink(eta :- h, link)) / (2*h)
		d1 = (y:/p - (n - y):/(1 :- p)) :* dp
		d2 = -n :* dp:^2 :/ (p:*(1 :- p))
		g = panelsum(d1, sinfo) - u/t2
		H = panelsum(d2, sinfo) :- 1/t2
		step = -g:/H
		step = step :* rowmin((J(K, 1, 1), 2:/rowmax((abs(step), J(K, 1, 1e-300)))))  //cap the step at 2
		//step-halving per study until its log posterior does not decrease
		lp0 = metapreg_studylp(eta0, u, y, n, sidx, sinfo, t2, link)
		unew = u + step
		for (hs = 1; hs <= 30; hs++) {
			bad = (metapreg_studylp(eta0, unew, y, n, sidx, sinfo, t2, link) :< lp0 :- 1e-10)
			if (!any(bad)) break
			step = step :* (1 :- 0.5:*bad)
			unew = u + step
		}
		u = unew
		if (max(abs(step)) < 1e-8) break
	}
	eta = eta0 + u[sidx]
	p = metapreg_invlink(eta, link)
	p = rowmin((rowmax((p, J(rows(p), 1, 1e-12))), J(rows(p), 1, 1 - 1e-12)))
	dp = (metapreg_invlink(eta :+ h, link) - metapreg_invlink(eta :- h, link)) / (2*h)
	H = panelsum(-n :* dp:^2 :/ (p:*(1 :- p)), sinfo) :- 1/t2
	//Draw from the exact conditional posterior of u_j (not its normal approximation, which is too wide on the
	//far side for zero-event or all-event studies): independence Metropolis-Hastings, proposal N(mode, (1.5 sd)^2)
	sd = 1.5:*sqrt(-1:/H)
	uc = u
	lpc = metapreg_studylp(eta0, uc, y, n, sidx, sinfo, t2, link)
	lqc = -0.5:*((uc - u):/sd):^2
	for (it = 1; it <= 20; it++) {
		up = u + sd:*rnormal(K, 1, 0, 1)
		lpp = metapreg_studylp(eta0, up, y, n, sidx, sinfo, t2, link)
		lqp = -0.5:*((up - u):/sd):^2
		acc = (ln(runiform(K, 1)) :< (lpp - lqp) - (lpc - lqc))
		uc = acc:*up + (1 :- acc):*uc
		lpc = acc:*lpp + (1 :- acc):*lpc
		lqc = acc:*lqp + (1 :- acc):*lqc
	}
	return(uc)
}

//simulated proportions averaged (weighted by Total) within cells (study x categorical covariates); P is ns x cells
void metapreg_cellsim(string scalar xvars, string scalar bvars, real scalar ns,
	string scalar reffvar, string scalar tauvar, string scalar tauscale, string scalar eventvar,
	string scalar stidvar, string scalar cellvar, string scalar totalvar, string scalar touse,
	string scalar link, string scalar outname, | string scalar newname, string scalar xatvars)
{
	//xatvars (optional, at()): design for the prediction; the study effects are still drawn given the observed X
	X = st_data(., tokens(xvars), touse)
	doat = (args() == 15)
	if (doat) doat = (strtrim(xatvars) != "")
	if (doat) Xa = st_data(., tokens(xatvars), touse)
	else Xa = X
	B = st_data((1, ns), tokens(bvars))
	cell = st_data(., cellvar, touse)
	stid = st_data(., stidvar, touse)
	n = st_data(., totalvar, touse)
	y = st_data(., eventvar, touse)
	israndom = (strtrim(reffvar) != "")
	if (israndom) {
		re = st_data(., reffvar, touse)
		T = st_data((1, ns), tauvar)
		if (tauscale == "lnsd") T = exp(2:*T)
	}
	
	//cells are nested in studies (cell = group(studyid ...)), so sorting by cell keeps studies together
	o = order((cell, stid), (1, 2))
	X = X[o, .]
	Xa = Xa[o, .]
	cell = cell[o]
	stid = stid[o]
	n = n[o]
	y = y[o]
	info = panelsetup(cell, 1)
	C = rows(info)
	cw = panelsum(n, info)
	if (israndom) {
		re = re[o]
		sinfo = panelsetup(stid, 1)
		ustart = re[sinfo[., 1]]
	}
	
	P = J(ns, C, .)
	//new study (prediction): one new study effect u_new ~ N(0, tau2_s) per draw, same fixed part as each cell
	donew = (israndom & args() >= 14)
	if (donew) donew = (newname != "")
	if (donew) Pnew = J(ns, C, .)
	for (s = 1; s <= ns; s++) {
		eta = X*B[s, .]'
		etaa = Xa*B[s, .]'
		if (donew) {
			unew = sqrt(max((T[s], 0)))*rnormal(1, 1, 0, 1)
			pn = metapreg_invlink(etaa :+ unew, link)
			Pnew[s, .] = (panelsum(pn:*n, info):/cw)'
		}
		if (israndom) {
			u = metapreg_simstudy(eta, y, n, stid, sinfo, ustart, T[s], link)
			etaa = etaa + u[stid]
		}
		p = metapreg_invlink(etaa, link)
		P[s, .] = (panelsum(p:*n, info):/cw)'
	}
	st_matrix(outname, P)
	if (donew) st_matrix(newname, Pnew)
}

//smooth: median over the draws of each row's simulated proportion, stored in outvar
void metapreg_rowmedian(string scalar xvars, string scalar bvars, real scalar ns,
	string scalar reffvar, string scalar tauvar, string scalar tauscale, string scalar eventvar,
	string scalar stidvar, string scalar totalvar, string scalar touse, string scalar link,
	string scalar outvar)
{
	X = st_data(., tokens(xvars), touse)
	B = st_data((1, ns), tokens(bvars))
	stid = st_data(., stidvar, touse)
	n = st_data(., totalvar, touse)
	y = st_data(., eventvar, touse)
	N = rows(X)
	israndom = (strtrim(reffvar) != "")
	if (israndom) {
		re = st_data(., reffvar, touse)
		T = st_data((1, ns), tauvar)
		if (tauscale == "lnsd") T = exp(2:*T)
	}
	
	o = order(stid, 1)
	X = X[o, .]
	stid = stid[o]
	n = n[o]
	y = y[o]
	if (israndom) {
		re = re[o]
		sinfo = panelsetup(stid, 1)
		ustart = re[sinfo[., 1]]
	}
	
	P = J(ns, N, .)
	for (s = 1; s <= ns; s++) {
		eta = X*B[s, .]'
		if (israndom) {
			u = metapreg_simstudy(eta, y, n, stid, sinfo, ustart, T[s], link)
			eta = eta + u[stid]
		}
		P[s, .] = metapreg_invlink(eta, link)'
	}
	med = J(N, 1, .)
	for (j = 1; j <= N; j++) {
		v = sort(P[., j], 1)
		med[j] = (ns/2 == floor(ns/2)) ? (v[ns/2] + v[ns/2 + 1])/2 : v[ceil(ns/2)]
	}
	//back to the data order
	out = J(N, 1, .)
	out[o] = med
	st_store(., outvar, touse, out)
}

//Paired designs: simulated proportion per row (ns x N, rows in rid order)
//Study effects u_k (q = 1 or 2: slope on arm 2 and/or intercept) drawn per draw from their approximate posterior
//given the study's rows and (beta_s, Sigma_s): Fisher scoring to the mode, covariance = inverse of minus the curvature
//Frequentist degenerate-fit check on the fixed effects (first equation of e(b)): |b| > 10 or SE missing/zero
real scalar metapreg_degenerate()
{
	real rowvector b, v
	string matrix cs
	real scalar j, eq1
	b = st_matrix("e(b)")
	v = diagonal(st_matrix("e(V)"))'
	cs = st_matrixcolstripe("e(b)")
	for (j = 1; j <= cols(b); j++) {
		if (cs[j, 1] != cs[1, 1]) continue
		if (strpos(cs[j, 2], "b.") | strpos(cs[j, 2], "o.") == 1 | regexm(cs[j, 2], "^[0-9]+o")) continue
		if (b[j] == 0 & v[j] == 0) continue  //constrained/omitted (e.g. _cons with noconstant)
		//standard error missing/zero, or so large (> 10 on the link scale) that the estimate is not identified. A large
		//b with a finite se is not flagged on its own: e.g. the coefficient of a study proportion (0-1 scale) or a
		//covariate in small units is naturally large
		if (v[j] >= . | v[j] <= 0) return(1)
		if (sqrt(v[j]) > 10) return(1)
	}
	return(0)
}

//log posterior of the study effects u for one study (binomial likelihood + N(0, Sigma) prior)
real scalar metapreg_pairlp(real colvector e0, real matrix Zk, real colvector u, real colvector yk,
	real colvector nk, real matrix Sinv, string scalar link)
{
	real colvector p
	p = metapreg_invlink(e0 + Zk*u, link)
	p = rowmin((rowmax((p, J(rows(p), 1, 1e-300))), J(rows(p), 1, 1 - 1e-16)))
	return(sum(yk:*ln(p) + (nk - yk):*ln(1 :- p)) - 0.5*u'*Sinv*u)
}

void metapreg_pairsim(string scalar xvars, string scalar bvars, real scalar ns, string scalar zvars,
	string scalar sigvars, string scalar sigtype, string scalar sigscale, string scalar eventvar,
	string scalar totalvar, string scalar gidvar, string scalar ridvar, string scalar touse,
	string scalar link, string scalar outname, | string scalar cellvar, string scalar xatvars, string scalar zatvars,
	string scalar newname)
{
	//newname (optional, random effects): prediction - per draw one new study's effects u_new ~ N(0, Sigma_s), the
	//  same for all its rows/arms; outputs as for outname (one matrix per scenario x cell variable).
	//cellvar (optional): output = Total-weighted mean of the rows' proportions per cell (cells nested in gid),
	//  instead of one column per row. Several cell variables may be given (one output per cell variable).
	//xatvars (optional): design(s) for the prediction; the study effects are drawn given the observed X.
	//  Several scenarios separated by "|" (e.g. treat set to each arm: the standardized margins per study);
	//  zatvars: the matching random-effects designs ("|"-separated; default the observed Z).
	//Outputs: one matrix per scenario x cell variable; names from outname (scenario-major), or
	//  outname_<scenario>_<cellvar> when outname has a single name and there are several outputs.
	//zvars == "": no random effects (fixed-effects model).
	docell = (args() >= 15)
	if (docell) docell = (strtrim(cellvar) != "")
	X = st_data(., tokens(xvars), touse)
	sx = J(1, 0, "")
	if (args() >= 16) {
		if (strtrim(xatvars) != "") {
			t = tokens(xatvars, "|")
			sx = select(t, t :!= "|")
		}
	}
	sz = J(1, 0, "")
	if (args() >= 17) {
		if (strtrim(zatvars) != "") {
			t = tokens(zatvars, "|")
			sz = select(t, t :!= "|")
		}
	}
	nsc = max((1, cols(sx)))
	B = st_data((1, ns), tokens(bvars))
	q = 0
	if (strtrim(zvars) != "") {
		Z = st_data(., tokens(zvars), touse)
		S = st_data((1, ns), tokens(sigvars))
		q = cols(Z)
	}
	y = st_data(., eventvar, touse)
	n = st_data(., totalvar, touse)
	gid = st_data(., gidvar, touse)
	rid = st_data(., ridvar, touse)
	N = rows(X)
	
	o = order((gid, rid), (1, 2))
	X = X[o, .]
	if (q > 0) Z = Z[o, .]
	y = y[o]
	n = n[o]
	gid = gid[o]
	rid = rid[o]
	pXa = J(1, nsc, NULL)
	pZa = J(1, nsc, NULL)
	for (j = 1; j <= nsc; j++) {
		if (cols(sx) >= j) {
			Xa = st_data(., tokens(sx[j]), touse)
			pXa[j] = &(Xa[o, .])
		}
		else pXa[j] = &X
		if (q > 0) {
			if (cols(sz) >= j) {
				Za = st_data(., tokens(sz[j]), touse)
				pZa[j] = &(Za[o, .])
			}
			else pZa[j] = &Z
		}
	}
	sinfo = panelsetup(gid, 1)
	K = rows(sinfo)
	sidx = J(N, 1, .)
	for (k = 1; k <= K; k++) sidx[|sinfo[k, 1] \ sinfo[k, 2]|] = J(sinfo[k, 2] - sinfo[k, 1] + 1, 1, k)
	h = 1e-5
	
	//cells
	if (docell) cv = tokens(cellvar)
	else cv = ("")
	ncv = cols(cv)
	pock = J(1, ncv, NULL)
	pcinfo = J(1, ncv, NULL)
	pncell = J(1, ncv, NULL)
	nout = nsc*ncv
	pP = J(1, nout, NULL)
	donew = (args() >= 18)
	if (donew) donew = (strtrim(newname) != "") & (q > 0)
	pPn = J(1, nout, NULL)
	for (c = 1; c <= ncv; c++) {
		if (docell) {
			cl = st_data(., cv[c], touse)
			cl = cl[o]
			oc = order(cl, 1)
			ci = panelsetup(cl[oc], 1)
			pock[c] = &(oc[., 1])
			pcinfo[c] = &(ci[., .])
			pncell[c] = &(panelsum(n[oc], ci))
			for (j = 1; j <= nsc; j++) {
				pP[(j - 1)*ncv + c] = &(J(ns, rows(ci), .))
				if (donew) pPn[(j - 1)*ncv + c] = &(J(ns, rows(ci), .))
			}
		}
		else {
			for (j = 1; j <= nsc; j++) {
				pP[(j - 1)*ncv + c] = &(J(ns, N, .))
				if (donew) pPn[(j - 1)*ncv + c] = &(J(ns, N, .))
			}
		}
	}
	
	for (s = 1; s <= ns; s++) {
		U = J(K, max((q, 1)), 0)
		if (q > 0) {
			//Sigma_s
			if (sigtype == "diag") {
				v = S[s, .]
				if (sigscale == "lnsd") v = exp(2:*v)
				Sig = diag(rowmax((v', J(q, 1, 1e-10))))
			}
			else {
				if (sigscale == "lnsd") {
					v1 = exp(2*S[s, 1])
					v2 = exp(2*S[s, 2])
					r = tanh(S[s, 3])
				}
				else {
					v1 = max((S[s, 1], 1e-10))
					v2 = max((S[s, 2], 1e-10))
					r = S[s, 3]/sqrt(v1*v2)
				}
				r = max((min((r, 0.999)), -0.999))
				Sig = (v1, r*sqrt(v1*v2) \ r*sqrt(v1*v2), v2)
			}
			Sinv = invsym(Sig)
			if (donew) {
				Ls = cholesky(Sig)
				if (hasmissing(Ls)) Ls = diag(sqrt(rowmax((diagonal(Sig), J(q, 1, 0)))))
				unewst = (Ls*rnormal(q, 1, 0, 1))'
			}
			eta0 = X*B[s, .]'
			for (k = 1; k <= K; k++) {
				a = sinfo[k, 1]
				b = sinfo[k, 2]
				Zk = Z[|a, 1 \ b, q|]
				e0 = eta0[|a \ b|]
				yk = y[|a \ b|]
				nk = n[|a \ b|]
				u = J(q, 1, 0)
				for (it = 1; it <= 100; it++) {
					ek = e0 + Zk*u
					p = metapreg_invlink(ek, link)
					p = rowmin((rowmax((p, J(rows(p), 1, 1e-12))), J(rows(p), 1, 1 - 1e-12)))
					dp = (metapreg_invlink(ek :+ h, link) - metapreg_invlink(ek :- h, link)) / (2*h)
					d1 = (yk:/p - (nk - yk):/(1 :- p)) :* dp
					d2 = -nk :* dp:^2 :/ (p:*(1 :- p))
					g = Zk'*d1 - Sinv*u
					H = Zk'*(Zk:*d2) - Sinv
					step = -lusolve(H, g)
					if (hasmissing(step)) break
					//damped Newton: cap the step, then halve until the log posterior does not decrease
					ms = max(abs(step))
					if (ms > 2) step = step*(2/ms)
					lp0 = metapreg_pairlp(e0, Zk, u, yk, nk, Sinv, link)
					for (hs = 1; hs <= 30; hs++) {
						unew = u + step
						if (metapreg_pairlp(e0, Zk, unew, yk, nk, Sinv, link) >= lp0 - 1e-10) break
						step = step/2
					}
					u = unew
					if (max(abs(step)) < 1e-8) break
				}
				ek = e0 + Zk*u
				p = metapreg_invlink(ek, link)
				p = rowmin((rowmax((p, J(rows(p), 1, 1e-12))), J(rows(p), 1, 1 - 1e-12)))
				dp = (metapreg_invlink(ek :+ h, link) - metapreg_invlink(ek :- h, link)) / (2*h)
				H = Zk'*(Zk:*(-nk :* dp:^2 :/ (p:*(1 :- p)))) - Sinv
				V = invsym(-H)
				L = cholesky(V)
				if (hasmissing(L)) L = diag(sqrt(rowmax((diagonal(V), J(q, 1, 0)))))
				//Exact conditional posterior of the study effects: independence Metropolis-Hastings,
				//proposal N(mode, 1.5^2 V) (the normal approximation alone is too wide on the far side for zero-event arms)
				L = 1.5*L
				uc = u
				lpc = metapreg_pairlp(e0, Zk, uc, yk, nk, Sinv, link)
				lqc = 0
				for (it = 1; it <= 20; it++) {
					zz = rnormal(q, 1, 0, 1)
					up = u + L*zz
					lpp = metapreg_pairlp(e0, Zk, up, yk, nk, Sinv, link)
					lqp = -0.5*zz'*zz
					if (ln(runiform(1, 1)) < (lpp - lqp) - (lpc - lqc)) {
						uc = up
						lpc = lpp
						lqc = lqp
					}
				}
				U[k, .] = uc'
			}
		}
		//predictions per scenario (same study effects for all scenarios)
		for (j = 1; j <= nsc; j++) {
			eta = (*pXa[j])*B[s, .]'
			if (q > 0) eta = eta + rowsum((*pZa[j]) :* U[sidx, .])
			pj = metapreg_invlink(eta, link)
			if (donew) pjn = metapreg_invlink((*pXa[j])*B[s, .]' + (*pZa[j])*unewst', link)
			for (c = 1; c <= ncv; c++) {
				if (docell) {
					oc = *pock[c]
					(*pP[(j - 1)*ncv + c])[s, .] = (panelsum((pj:*n)[oc], *pcinfo[c]):/(*pncell[c]))'
					if (donew) (*pPn[(j - 1)*ncv + c])[s, .] = (panelsum((pjn:*n)[oc], *pcinfo[c]):/(*pncell[c]))'
				}
				else {
					(*pP[(j - 1)*ncv + c])[s, .] = pj'
					if (donew) (*pPn[(j - 1)*ncv + c])[s, .] = pjn'
				}
			}
		}
	}
	
	//store
	for (w = 1; w <= 1 + donew; w++) {
		if (w == 1) on = tokens(outname)
		else on = tokens(newname)
		for (j = 1; j <= nsc; j++) {
			for (c = 1; c <= ncv; c++) {
				m = (j - 1)*ncv + c
				if (cols(on) == nout) nm = on[m]
				else if (nout == 1) nm = on[1]
				else nm = on[1] + "_" + strofreal(j) + "_" + strofreal(c)
				if (w == 1) PM = *pP[m]
				else PM = *pPn[m]
				if (docell) st_matrix(nm, PM)
				else {
					//back to rid order (columns j = rid)
					out = J(ns, N, .)
					out[., rid] = PM
					st_matrix(nm, out)
				}
			}
		}
	}
	if (st_global("metapreg_debug") != "" & !docell) {
		out = J(ns, N, .)
		out[., rid] = *pP[1]
		yn = J(N, 4, .)
		yn[rid, .] = (y, n, gid, rid)
		st_matrix("metapreg_dbgP", (mean(out)' , yn))
	}
}

/* 25.11.2026 version (study effect = EB + se(EB)*z): //postsim_frequentist, general design: simulated proportions averaged (weighted by Total) within cells
//Fixed effects drawn from N(b, V) (drawnorm); study effect = EB effect + se(EB effect)*z, one z per study and draw
void metapreg_cellsim(string scalar xvars, string scalar bvars, real scalar ns,
	string scalar reffvar, string scalar sreffvar, string scalar stidvar, string scalar cellvar,
	string scalar totalvar, string scalar touse, string scalar link, string scalar outname)
{
	X = st_data(., tokens(xvars), touse)
	B = st_data((1, ns), tokens(bvars))
	cell = st_data(., cellvar, touse)
	stid = st_data(., stidvar, touse)
	w = st_data(., totalvar, touse)
	israndom = (strtrim(reffvar) != "")
	if (israndom) {
		re = st_data(., reffvar, touse)
		se = st_data(., sreffvar, touse)
	}
	
	o = order(cell, 1)
	X = X[o, .]
	cell = cell[o]
	stid = stid[o]
	w = w[o]
	if (israndom) {
		re = re[o]
		se = se[o]
	}
	info = panelsetup(cell, 1)
	C = rows(info)
	cw = panelsum(w, info)
	K = max(stid)
	
	P = J(ns, C, .)
	for (s = 1; s <= ns; s++) {
		eta = X*B[s, .]'
		if (israndom) {
			z = rnormal(K, 1, 0, 1)
			eta = eta + re + se:*z[stid]
		}
		if (link == "cloglog") p = invcloglog(eta)
		else if (link == "loglog") p = 1 :- invcloglog(eta)
		else if (link == "log") p = exp(eta)
		else p = invlogit(eta)
		P[s, .] = (panelsum(p:*w, info):/cw)'
	}
	st_matrix(outname, P)
}
//postsim_frequentist, smooth: median over the draws of each row's simulated proportion, stored in modelp
void metapreg_rowmedian(string scalar xvars, string scalar bvars, real scalar ns,
	string scalar reffvar, string scalar sreffvar, string scalar stidvar,
	string scalar touse, string scalar link, string scalar outvar)
{
	X = st_data(., tokens(xvars), touse)
	B = st_data((1, ns), tokens(bvars))
	stid = st_data(., stidvar, touse)
	n = rows(X)
	israndom = (strtrim(reffvar) != "")
	if (israndom) {
		re = st_data(., reffvar, touse)
		se = st_data(., sreffvar, touse)
	}
	K = max(stid)
	P = J(ns, n, .)
	for (s = 1; s <= ns; s++) {
		eta = X*B[s, .]'
		if (israndom) {
			z = rnormal(K, 1, 0, 1)
			eta = eta + re + se:*z[stid]
		}
		if (link == "cloglog") p = invcloglog(eta)
		else if (link == "loglog") p = 1 :- invcloglog(eta)
		else if (link == "log") p = exp(eta)
		else p = invlogit(eta)
		P[s, .] = p'
	}
	med = J(n, 1, .)
	for (j = 1; j <= n; j++) {
		v = sort(P[., j], 1)
		med[j] = (ns/2 == floor(ns/2)) ? (v[ns/2] + v[ns/2 + 1])/2 : v[ceil(ns/2)]
	}
	st_store(., outvar, touse, med)
}
*/

//Results state for display and replay (metapreg_show): the caller's locals (names in lnames), the globals
//metapreg_*, and the matrices whose tempnames are in the caller's locals named in mroles. Binary Mata file.
void metapreg_statesave(string scalar fn, string scalar lnames, string scalar mroles)
{
	real scalar fh, i
	string rowvector names, vals, roles, g, gv
	string scalar tn
	real matrix M
	
	//09.12.2026: never stop metapreg here - a file that cannot be removed or opened (locked, read-only) is
	//reported in the local mpsaverc (0 = saved) and the caller tries another file name
	st_local("mpsaverc", "1")
	if (fileexists(fn)) {
		if (_unlink(fn) != 0) return
	}
	fh = _fopen(fn, "w")
	if (fh < 0) return
	names = tokens(lnames)
	vals = J(1, cols(names), "")
	for (i = 1; i <= cols(names); i++) vals[i] = st_local(names[i])
	fputmatrix(fh, names)
	fputmatrix(fh, vals)
	g = st_dir("global", "macro", "metapreg_*")'
	gv = J(1, cols(g), "")
	for (i = 1; i <= cols(g); i++) gv[i] = st_global(g[i])
	fputmatrix(fh, g)
	fputmatrix(fh, gv)
	roles = tokens(mroles)
	fputmatrix(fh, roles)
	for (i = 1; i <= cols(roles); i++) {
		tn = st_local(roles[i])
		M = J(0, 0, .)
		if (tn != "") M = st_matrix(tn)
		fputmatrix(fh, M)
		if (rows(M) > 0) {
			fputmatrix(fh, st_matrixrowstripe(tn))
			fputmatrix(fh, st_matrixcolstripe(tn))
		}
		else {
			fputmatrix(fh, J(0, 2, ""))
			fputmatrix(fh, J(0, 2, ""))
		}
	}
	fclose(fh)
	st_local("mpsaverc", "0")
}

//Load a state saved by metapreg_statesave into the caller's locals (except the names in skip), the globals, and
//matrices under new tempnames (the role locals are set to them). Temporary variable names (__xxxxxx) in the values
//are mapped to _mpv__xxxxxx (the loaded data's temporary variables are renamed so, to avoid clashes with new ones).
void metapreg_stateload(string scalar fn, string scalar skip)
{
	real scalar fh, i
	string rowvector names, vals, roles, g, gv, sk
	string matrix rs, cs
	string scalar tn
	real matrix M
	
	pointer() rowvector pM, pR, pC
	
	//09.12.2026: read everything and close the file before touching Stata objects, so that an error while
	//setting a matrix cannot leave the file open (Windows then locks it and every later run fails to save)
	fh = fopen(fn, "r")
	sk = tokens(skip)
	names = fgetmatrix(fh)
	vals = fgetmatrix(fh)
	g = fgetmatrix(fh)
	gv = fgetmatrix(fh)
	roles = fgetmatrix(fh)
	pM = J(1, cols(roles), NULL)
	pR = J(1, cols(roles), NULL)
	pC = J(1, cols(roles), NULL)
	for (i = 1; i <= cols(roles); i++) {
		pM[i] = &(fgetmatrix(fh))
		pR[i] = &(fgetmatrix(fh))
		pC[i] = &(fgetmatrix(fh))
	}
	fclose(fh)
	
	for (i = 1; i <= cols(names); i++) {
		if (anyof(sk, names[i])) continue
		st_local(names[i], ustrregexra(vals[i], "(?<![A-Za-z0-9_])(__[0-9A-Za-z]{6})(?![A-Za-z0-9_])", "_mpv$1"))
	}
	for (i = 1; i <= cols(g); i++) st_global(g[i], ustrregexra(gv[i], "(?<![A-Za-z0-9_])(__[0-9A-Za-z]{6})(?![A-Za-z0-9_])", "_mpv$1"))
	for (i = 1; i <= cols(roles); i++) {
		M = *pM[i]
		rs = *pR[i]
		cs = *pC[i]
		tn = st_tempname()
		st_local(roles[i], tn)
		if (rows(M) > 0) {
			st_matrix(tn, M)
			st_matrixrowstripe(tn, rs)
			st_matrixcolstripe(tn, cs)
		}
	}
}

//at() contrasts (general design): Overall draws per at() value, kept in the external matrix metapreg_atD
//(column c = value c; rows = draws, the same parameter draws for every value)
void metapreg_atdraws_clear()
{
	rmexternal("metapreg_atD")
}

void metapreg_atdraws_keep(string scalar var, real scalar c)
{
	pointer() scalar p
	real colvector x
	
	x = st_data(., var)
	if ((p = findexternal("metapreg_atD")) == NULL) {
		p = crexternal("metapreg_atD")
		*p = J(rows(x), 0, .)
	}
	if (rows(x) < rows(*p)) x = x \ J(rows(*p) - rows(x), 1, .)
	if (rows(*p) < rows(x)) *p = *p \ J(rows(x) - rows(*p), cols(*p), .)
	if (cols(*p) < c) *p = *p, J(rows(*p), c - cols(*p), .)
	(*p)[., c] = x
}

//RR, RD, lnRR, OR, lnOR of each at() value against the first, per draw; summaries (Mean SE Median Lower Upper
//Sample_size, prediction columns missing) into the Stata matrices named in names (order: rr rd lrr or lor)
void metapreg_atcontrast(real scalar n, real scalar level, string scalar names)
{
	pointer() scalar p
	real matrix D, M
	real colvector p1, pc, x, ok
	string rowvector nm
	real scalar c, m, a
	
	if ((p = findexternal("metapreg_atD")) == NULL) _error(3498, "at(): no simulated draws kept")
	D = *p
	if (cols(D) < n) _error(3498, "at(): simulated draws incomplete")
	nm = tokens(names)
	a = (100 - level)/2
	for (m = 1; m <= 5; m++) {
		M = J(n, 11, .)
		if (m == 1 | m == 4) M[1, 1..5] = (1, 0, 1, 1, 1)
		else M[1, 1..5] = (0, 0, 0, 0, 0)
		for (c = 2; c <= n; c++) {
			ok = (D[., 1] :< .) :& (D[., c] :< .)
			p1 = select(D[., 1], ok)
			pc = select(D[., c], ok)
			if (m == 1) x = pc :/ p1
			else if (m == 2) x = pc - p1
			else if (m == 3) x = ln(pc :/ p1)
			else if (m == 4) x = (pc :/ (1 :- pc)) :/ (p1 :/ (1 :- p1))
			else x = ln(pc :/ (1 :- pc)) - ln(p1 :/ (1 :- p1))
			x = select(x, x :< .)
			if (rows(x) == 0) continue
			M[c, 1] = mean(x)
			M[c, 2] = (rows(x) > 1 ? sqrt(variance(x)) : .)
			M[c, 3] = metapreg_centile(x, 50)
			M[c, 4] = metapreg_centile(x, a)
			M[c, 5] = metapreg_centile(x, 100 - a)
			M[c, 6] = rows(x)
		}
		st_matrix(nm[m], M)
	}
}

//one standardized row: per draw, mean over the studies (columns) of A (level) and B (base); statistic m; written
//into matrix M at the row with equation v and name lab (unchanged if not found)
void metapreg_stdrow(string scalar an, string scalar bn, string scalar m, real scalar lo, real scalar hi,
	string scalar mn, string scalar v, string scalar lab)
{
	real colvector a, b, x
	real matrix M
	string matrix rs
	real scalar r, i, n
	a = rowsum(st_matrix(an)) :/ cols(st_matrix(an))
	b = rowsum(st_matrix(bn)) :/ cols(st_matrix(bn))
	if (m == "p") x = a
	else if (m == "rr") x = a :/ b
	else if (m == "rd") x = a - b
	else if (m == "lrr") x = ln(a :/ b)
	else if (m == "or") x = (a :/ (1 :- a)) :/ (b :/ (1 :- b))
	else x = ln((a :/ (1 :- a)) :/ (b :/ (1 :- b)))
	x = select(x, x :< .)
	n = rows(x)
	if (n < 2) return
	M = st_matrix(mn)
	rs = st_matrixrowstripe(mn)
	r = 0
	for (i = 1; i <= rows(rs); i++) if (rs[i, 1] == v & rs[i, 2] == lab) r = i
	if (r == 0) return
		M[r, 1] = mean(x)
	M[r, 2] = sqrt(variance(x))
	M[r, 3] = metapreg_centile(x, 50)
	M[r, 4] = metapreg_centile(x, lo)
	M[r, 5] = metapreg_centile(x, hi)
	M[r, 6] = n
	if (cols(M) > 6) M[|r, 7 \ r, cols(M)|] = J(1, cols(M) - 6, .)
	st_replacematrix(mn, M)
}

//************************************************************************ 16.12.2026: exact odds ratio of two arms
//version of the library: metapreg.ado checks it at the start (change both when metapreg.ado needs a new function)
real scalar metapreg_libversion()
{
	return(20261216)
}

//log(a # b): distribution of the sum of two independent counts, on the log scale
real colvector metapreg_logconv(real colvector a0, real colvector b0)
{
	real colvector a, b, R, u, v, m
	real scalar j, na
	if (rows(a0) >= rows(b0)) {
		a = a0
		b = b0
	}
	else {
		a = b0
		b = a0
	}
	na = rows(a)
	R = J(na + rows(b) - 1, 1, -1e300)
	for (j = 1; j <= rows(b); j++) {
		u = R[|j \ j + na - 1|]
		v = a :+ b[j]
		m = u :* (u :> v) + v :* (u :<= v)
		R[|j \ j + na - 1|] = m + ln(exp(u - m) + exp(v - m))
	}
	return(R :- max(R))
}

//probabilities of the counts k at log odds ratio b
real colvector metapreg_exactp(real colvector L, real colvector k, real scalar b)
{
	real colvector w
	w = L + k :* b
	w = exp(w :- max(w))
	return(w :/ sum(w))
}

//log odds ratio at which: type 0 E(T) = target; type 1 P(T >= t) = target; type 2 P(T <= t) = target (bisection)
real scalar metapreg_exactroot(real colvector L, real colvector k, real scalar t, real scalar type, real scalar target)
{
	real scalar lo, hi, mid, f, i
	real colvector p
	lo = -50
	hi = 50
	for (i = 1; i <= 80; i++) {
		mid = (lo + hi)/2
		p = metapreg_exactp(L, k, mid)
		if (type == 0) f = sum(p :* k) - target
		else if (type == 1) f = sum(p :* (k :>= t)) - target
		else f = target - sum(p :* (k :<= t))
		if (f > 0) hi = mid
		else lo = mid
	}
	return((lo + hi)/2)
}

//Exact (conditional) odds ratio of the higher against the lower value of xv. Given the events per study the number of
//events in one arm is hypergeometric; the sum over the studies is their convolution. gv: conditioned on this group
//(study); "": all rows pooled into one 2x2 table. Same estimates and limits as exlogistic (conditional ML; median
//unbiased estimate if all events are in one arm; limits: twice the one-sided tail); on the log scale, so no overflow.
//Output 1x4: estimate, SE, lower, upper: orn = odds ratio, lorn = log odds ratio. No information: missing.
void metapreg_exactor(string scalar yv, string scalar nv, string scalar xv, string scalar gv, string scalar tv,
	real scalar level, string scalar orn, string scalar lorn)
{
	real matrix D, s
	real colvector G, gs, ok, L, l, r, k, p, h
	real scalar i, xhi, a, n1, n0, m, lo, hi, t, k0, kmax, b, se, ll, ul, al
	
	st_matrix(orn, J(1, 4, .))
	st_matrix(lorn, J(1, 4, .))
	D = st_data(., (yv, nv, xv), tv)
	if (rows(D) == 0) return
	if (gv == "") G = J(rows(D), 1, 1)
	else G = st_data(., gv, tv)
	ok = (rowmissing(D) :== 0)
	if (sum(ok) == 0) return
	D = select(D, ok)
	G = select(G, ok)
	xhi = max(D[., 3])
	if (min(D[., 3]) == xhi) return
	gs = uniqrows(G)
	L = J(1, 1, 0)
	t = 0
	k0 = 0
	for (i = 1; i <= rows(gs); i++) {
		s = select(D, G :== gs[i])
		h = (s[., 3] :== xhi)
		a = sum(s[., 1] :* h)
		n1 = sum(s[., 2] :* h)
		m = sum(s[., 1])
		n0 = sum(s[., 2]) - n1
		lo = max((0, m - n0))
		hi = min((m, n1))
		t = t + a
		k0 = k0 + lo
		if (hi <= lo) continue
		r = lo :+ (0::(hi - lo))
		l = -lnfactorial(r) - lnfactorial(n1 :- r) - lnfactorial(m :- r) - lnfactorial((n0 - m) :+ r)
		L = metapreg_logconv(L, l :- max(l))
	}
	if (rows(L) == 1) return
	k = k0 :+ (0::(rows(L) - 1))
	kmax = k[rows(k)]
	al = (100 - level)/200
	se = .
	if (t == k0) b = metapreg_exactroot(L, k, t, 2, .5)
	else if (t == kmax) b = metapreg_exactroot(L, k, t, 1, .5)
	else {
		b = metapreg_exactroot(L, k, t, 0, t)
		p = metapreg_exactp(L, k, b)
		se = 1/sqrt(sum(p :* (k :- t):^2))
	}
	ll = .
	ul = .
	if (t > k0) ll = metapreg_exactroot(L, k, t, 1, al)
	if (t < kmax) ul = metapreg_exactroot(L, k, t, 2, al)
	st_matrix(lorn, (b, se, ll, ul))
	st_matrix(orn, (exp(b), exp(b)*se, (ll == . ? 0 : exp(ll)), exp(ul)))
}

	mata mlib add lmetapreg *()
	mata mlib index
end
