{smcl}
{* *! version 5.0.0 10Dec2026}{...}
{viewerdialog metapreg "dialog metapreg"}{...}
{vieweralsosee "[ME] meqrlogit" "help meqrlogit"}{...}
{vieweralsosee "[ME] meqrlogit" "mansection ME meqrlogit"}{...}
{vieweralsosee "" "--"}{...}
{vieweralsosee "[ME] melogit" "help melogit"}{...}
{vieweralsosee "[ME] melogit" "mansection ME melogit"}{...}
{vieweralsosee "" "--"}{...}
{vieweralsosee "[ME] mecloglog" "help mecloglog"}{...}
{vieweralsosee "[ME] mecloglog" "mansection ME mecloglog"}{...}
{vieweralsosee "" "--"}{...}
{vieweralsosee "[R] binreg" "help binreg"}{...}
{vieweralsosee "[R] binreg" "mansection R binreg"}{...}
{vieweralsosee "" "--"}{...}
{vieweralsosee "[R] bayesmh" "help bayesmh"}{...}
{vieweralsosee "[R] bayesmh" "mansection R bayesmh"}{...}
{vieweralsosee "" "--"}{...}
{vieweralsosee "armcentre" "help armcentre"}{...}
{viewerjumpto "Syntax" "metapreg##syntax"}{...}
{viewerjumpto "Menu" "metapreg##menu"}{...}
{viewerjumpto "Description" "metapreg##description"}{...}
{viewerjumpto "Options" "metapreg##options"}{...}
{viewerjumpto "Remarks" "metapreg##remarks"}{...}
{viewerjumpto "Examples" "metapreg##examples"}{...}
{viewerjumpto "Stored results" "metapreg##results"}{...}

{title:Title}
{p2colset 5 18 25 2}{...}
{p2col :{opt metapreg} {hline 2}} Meta-analysis, meta-regression and network meta-analysis of proportions from binomial data using generalized linear models in the frequentist and Bayesian approach.{p_end}
{p2colreset}{...}

{marker syntax}{...}
{title:Syntax}

{p 8 16 2}
[{help by} {varlist}{cmd::}] 
{opt metapreg  {depvars}} 
[{indepvars}] 
{ifin}
{cmd:,} 
{opt st:udyid}({it:{help varname:studyid}}) 
[{it:{help metapreg##options_table:options}}]

{p 8 8 2}
{it:{depvars}} has the form {cmd: n N} in a {cmd: general/comparative/abnetwork} meta-analyses, {cmd: a b c d} in matched({cmd:mpair/mcbnetwork}) studies, and {cmd: ab ac N} in {cmd:pcbnetwork} studies.{p_end}

{p 8 8 2}
{it:{depvars}} is a single 0/1 outcome with {opt ipd} (one row per individual); see {help metapreg##ipd:IPD}.{p_end}

{p 8 8 2}
{it:studyid} is a variable identifying each study. The identifiers should be {cmd:unique} in a {cmd:general} meta-analysis.{p_end}
	
{p 8 8 2}
Without a prefix, {it:{indepvars}} that are {cmd:labeled numeric} or {cmd:string} are categorical and other {cmd:numeric} variables continuous; the prefixes {cmd:i.} and {cmd:c.} override this (see factor-variable notation below). Depending on the design of the analysis, 
there are {cmd:required} and {cmd:optional} covariates. The {cmd:required} covariates are as follows;

{p 12 12 2}
The first covariate must be a binary variable in {cmd: comparative} analysis, and a multi-category variable (with at least 2 levels) in {cmd: abnetwork} meta-analysis. 
In {cmd:mcbnetwork} or {cmd:pcbnetwork} studies, the first two covariates must be; {it: index} variable (multi-category; with at least 2 levels) and the {it:comparator} variable.

{p 8 8 2}
{it:indepvars} may use factor-variable notation: {cmd:i.}{it:var} declares a categorical covariate (an unlabelled 
numeric variable is given a value label with its values), {cmd:c.}{it:var} a continuous one whatever its value label, 
and {cmd:ib}{it:#}{cmd:.}{it:var}, {cmd:ib(first).}{it:var} or {cmd:ib(last).}{it:var} sets the base level of a 
categorical covariate (the level the RR, OR and RD are against; also the comparator of {cmd:design(comparative)}). 
Interactions are requested with {opt interaction}, not with {cmd:#}. A NOTE flags an unlabelled numeric covariate 
with few integer values, which may be meant as categorical.{p_end}

{p 8 8 2}
{cmd:metapreg, replay} [{cmd:using(}{it:filename}{cmd:)}] [{it:display options}] shows the tables and plots of an 
earlier run again without refitting; see {help metapreg##replay:Replay}.{p_end}

{p 8 8 2}
{cmd:The variable names and the category names should not contain underscores}.{p_end}

{marker description}{...}
{title:Description}

{pstd}
{cmd:metapreg} is a routine for meta-analysis of proportions 
from binomial data in the frequentist and bayesian framework. 
The binomial distribution is used to model the within-study variability ({help metapreg##Hamza2008:Hamza et al. 2008}). 
The weighting is implicit and proportional to the study size and within-study variance. 

{pstd}
The study weights in the tables and forest plots are retrieved from the fitted logistic regression model ({help metapreg##NA2024:Nyaga and Arbyn 2024}). The weight of study {it:j} is proportional to {it:N_j*p_j*(1 - p_j)}, the inverse of the pseudo-variance in the normal approximation to the binomial log-likelihood of the study ({help metapreg##GCSDVR2013:Gelman et al. 2013}, pp. 410-411), evaluated at the model-based proportion (in a random-effects model, the shrunken study-specific proportion). It measures the information the study carries about its own proportion. For a comparison of two arms (odds ratio, risk ratio or risk difference), the pseudo-variances of the arms add, and the weight of the study is {it:1/(1/w_0j + 1/w_1j)}, rescaled to sum to 100; it is limited by the less informative arm. The between-study variance is not added to the within-study variance: in the hierarchical model it enters as prior information, not as extra variability of the observed data. The weights therefore differ from the inverse-variance random-effects weights {it:1/(v_j + tau2)} of two-stage meta-analysis, and a large study keeps a large weight even when heterogeneity is substantial. The weights are descriptive: the estimates are obtained by maximizing the binomial likelihood, not by weighted averaging.

{pstd}
The program fits a fixed, random-effects, or a mixed-effects model 
assuming binomial, common-rho beta-binomial or binomial-normal distribution with a logit, loglog or the cloglog link to the data.

{pstd}
A random- or mixed-effects model accounts for and allows the quantification of heterogeneity between 
(and within) studies while a fixed-effects model assumes homogeneity between the studies. 
By default, the exact binomial distribution is used when there are less than {cmd:3} studies. 

{pstd}
When there are no covariates, heterogeneity is quantified using the I-squared measure({help metapreg##ZD2014:Zhou and Dendukuri 2014}). 

{pstd}
The command requires {cmd:Stata 14.1} or later versions. {cmd:Stata 16.1} or later versions is required to perform the bayesian analysis.

{marker options_table}{...}
{synoptset 30 tabbed}{...}
{synopthdr}
{synoptline}
{syntab:Model}
{synoptline}

{synopt :{opth des:ign(metapreg##designtype:type[, designopts])}}specifies the type of the studies or design of meta-analysis; 
default is {cmd:design(general)}. {help metapreg##design_options:designopts} are relevant in abnetwork and comparative meta-analysis.{p_end}

{synopt :{opth m:odel(metapreg##modeltype:type[, modelopts])}}specifies the type of model to fit; default is {cmd:model(random)}. {help metapreg##optimization_options:modelopts} control the control the optimization process{p_end}

{synopt :{opt infe:rence(frequentist|bayesian)}}specificies the inferential approach; the default is {cmd:inference(frequentist)}.

{synopt :{opt bwd(pathdir)}} specificies the working directory to save the bayesian MCMC estimates{p_end}

{synopt :{opt nohc:entre}}bayesian: no hierarchical centring of continuous study-level covariates. By default such a covariate (constant within each study, e.g. latitude) is moved from the likelihood into the prior mean of the study intercepts, intercept_k ~ N(mu + b*x_k, tau2). This is the same model, but the chains mix far better (bcg with latitude: Gelman-Rubin Rc 1.69 without, 1.01 with), at the cost of sampling the study intercepts one at a time (slower with many studies). Not applied with {opt interaction}, {opt at()} or {opt prediction}; a NOTE then asks to check Rc.{p_end}

{synopt :{opt taup:rior(dist [#])}}bayesian: prior on the between-study standard deviation(s) tau (and sigma). {it:dist} is {cmd:halfnormal} (tau ~ half-normal with standard deviation #), {cmd:halfcauchy} (tau ~ half-Cauchy with scale #) or {cmd:igamma} (tau2 ~ igamma(0.01, 0.01) on the variance); # defaults to 1 (log-odds scale). Default: {cmd:halfnormal 1} when bayesmh offers priors on the square root of a parameter (sqrthalfnormal(0, #^2), sqrthalfcauchy(0, #): Stata 19 with StataNow; metapreg checks this with a dry run), {cmd:igamma} otherwise; {cmd:halfnormal} and {cmd:halfcauchy} are an error where these priors are not available. Weakly informative priors on tau are preferred to igamma(0.01, 0.01) when there are few studies (Gelman 2006; R{c o:}ver et al. 2021). The prior is shown in the model description. Not with cov(unstructured) (inverse-Wishart prior on the covariance matrix). Note: the halfnormal and halfcauchy fits were checked for availability and error handling only, not run, as no StataNow installation was available during testing.{p_end}

{synopt :{opth li:nk(metapreg##linkfunction:function)}} specifies the function to transform the probabilities to a continuous scale that is unbounded. By default, the {cmd:logit} link is employed.{p_end}

{synopt :{opt mc}}informs the program to perform {cmd:m}odel {cmd:c}omparison with likelihood-ratio tests comparison for the specified model with other simpler models{p_end}

{synopt :{opth by:(varname:byvar)}} specifies that the summary estimates be stratified/grouped according to the variable declared. 
This is useful in meta-regression with more than one covariate and the {cmd:byvar} is not one of the covariates or 
when there are interactions and the first covariate is not an ideal grouping variable. 
By default, results are grouped according to the levels of the first categorical variable in the regression equation.
This option is not the same as the Stata {help by} prefix which repeates the analysis for each group of observation for 
which the values of the prefixed variable are the same.

{synopt :{opt str:atify}}requests for a stratified sub-analyses by the {opth by:(varname:byvar)} variable. The results are 
presented in one table and one forest plot {p_end}

{synopt : {opt int:eraction}}directs the model to include interaction terms between the first covariate and each of the remaining covariates{p_end}

{synopt :{opt a:lphasort}}directs the program to sort the categorical variables alphabetically {p_end}

{synopt :{opt prog:ress}} directs the program show the {cmd:progress} of the model estimation process{p_end}

{synopt :{opt at(var = (numlist) ...)}}summaries at given values of continuous covariates, with contrasts against the 
first value; see {help metapreg##at:at()}{p_end}

{synopt :{opt pred:iction}}adds the prediction interval for a new study (random-effects models); see 
{help metapreg##prediction:prediction}{p_end}

{synopt :{opt sav:ing(filename)}}saves the results of the run for a later {cmd:replay}; see {help metapreg##replay:Replay}{p_end}

{syntab:Individual participant data}
{synoptline}
{synopt :{opt ipd}}declares individual participant data (one row per individual, a 0/1 outcome); see {help metapreg##ipd:IPD}{p_end}

{synopt :{opt nospl:it}}keeps individual-level covariates undivided instead of splitting them into within- and between-study parts{p_end}
{synopt :{opt split(varlist)}}splits only the listed individual-level covariates; the others are entered undivided{p_end}

{synopt :{opt between:pct(#)}}between-study odds ratio of a categorical covariate per # percentage points of study proportion; default {cmd:betweenpct(10)}{p_end}

{synopt :{opt stand:ardize}}population-averaged rows of categorical covariates standardized (every individual set to the level) instead of by observed level{p_end}

{synopt :{opt nocol:lapse}}fits the individual rows without collapsing them to covariate patterns{p_end}

{syntab:General}
{synoptline}
{synopt :{opth dp:(int:#)}}sets decimal points to display in the table and graph; default is {cmd:dp(2)}{p_end}

{synopt :{opt nsims(#)}}number of simulation draws for the frequentist smoothed study estimates, the summary of the included studies and the prediction; default {cmd:nsims(800)}. The draws are held in Stata matrices, so {it:#} cannot exceed the largest matrix dimension of the edition (BE/IC 800; SE 11,000; MP 11,000 in Stata 14-15 and 65,534 from Stata 16); a larger value is reduced with a NOTE. Bayesian summaries use the MCMC sample size instead{p_end}

{synopt :{opth l:evel(level)}}sets confidence level for confidence/credible intervals; default is {cmd: level(95)}

{synopt :{opth pow:er(int:#)}}sets the exponentiating power with base 10 i.e. the power of ten with which to multiply the estimates. 
The default is {cmd: power(0)}. Any real value is allowed. Usage example, {cmd: power(2)} would report percentages.
The x-axis labels should be adjusted accordingly when power(#) is specified.

{synopt :{opt sums:tat(label)}}specifies the label(name) for proportions/relative ratios in the forest plot and/or corresponding table{p_end}

{synopt :{opt stat(mean|median)}}specifies the summary statistic. The default is the median.
The mean can be easily influenced by a small number of extreme values, hence may not be the most approapriate summary statistic of a skewed distribution; 
the median may be more appropriate.{p_end}
	
{synopt :{opth sor:tby(varlist)}}requests to sort the data by variables in {it:varlist}{p_end}

{synopt :{opth ci:method(metapreg##icitype:icitype, scitype)}}specifies how the confidence intervals 
for the individuals studies i.e {it:icitype} and/or the confidence/credible intervals of the summaries i.e. {help metapreg##scitype:scitype}) are computed. 

{synopt :{opt noove:rall}}suppresses the overall estimate; by default the overall estimate is displayed{p_end}

{synopt :{opt nosub:group}}prevents the display of within-group summary estimates. By default both within-group and overall summaries are displayed{p_end}

{synopt : {opt nowt:}}suppresses the display of the weights from the tables and forest plots.{p_end}

{synopt :{opt summary:only}} requests to only show the summary estimates. Useful when there are many studies within the groups.

{synopt :{opt down:load(pathdir)}}specify the location where a copy of data used to plot the forest plot should be stored {p_end}

{synopt :{opt sm:ooth}}requests the display of study-specific model-based (smoothed) estimates; 
see {help metapreg##studyrows:Study rows}. In the plot the thick line is the observed and the thin line the model-based confidence 
interval, as shown in the legend; intervals beyond the x-axis end in an arrow.{p_end}

{synoptline}
{syntab:Tables}
{synoptline}
{synopt :{opt noita:ble}}suppresses the table with the study-specific estimates{p_end}

{synopt :{opt nohea:der}}suppresses the model description (model, base levels, number of observations and groups, excluded observations) above the tables. Notes and warnings about the fit are still shown{p_end}

{synopt :{opt nohet}}suppresses the test of heterogeneity and the latent-scale variance partition; with {cmd:sumtable(none)} also the table of within- and between-study effects ({opt ipd}){p_end}

{synopt :{opt gof}} requests for the display the goodfness of fit statistics; Akaike information, Bayesian information criterion, or the Deviance information criterion in the bayeisan framework.{p_end}
{pmore}

{synopt :{opth sumt:able(metapreg##sumtable:metric)}}specifies which metric tables to display. The {it:metric} table(s) to display is one or more of the following; {cmd:none}, {cmd:logit}, {cmd:abs}, {cmd:rd}, {cmd:rr}, {cmd:lrr}, {cmd:or}, {cmd:lor}, {cmd:all}. 
With the prefix {cmd:con} ({cmd:conabs}, {cmd:conrd}, {cmd:conrr}, {cmd:conlrr}, {cmd:conor}, {cmd:conlor}) only the conditional summary is displayed, 
with the prefix {cmd:pop} ({cmd:popabs}, {cmd:poprd}, {cmd:poprr}, {cmd:poplrr}, {cmd:popor}, {cmd:poplor}) only the population-averaged summary. 
By default the tables of {cmd:all} are displayed{p_end}

{synoptline}
{syntab:Forest|Catterpillar plot}
{synoptline}

{synopt :{opth outp:lot(metapreg##outplot:plotmetric)}} specifies which metrics to plot. The {it:plotmetric} is one or more of the following; 
{cmd:abs}, {cmd:rd}, {cmd:rr}, {cmd:lrr}, {cmd:or} and {cmd:lor}.

{synopt :{opth label:([namevar=varname], [yearvar=varname])}} specifies that date be labelled by its name and/or year. Either or both variables 
need not be specified. For the table display, the overall length of the
label is restricted to 20 characters. The {cmd:lcols()} option will override this when specified.

{synopt :{opt nogr:aph}} suppresses the forest and catterpillar plots; by default the forest plot is displayed{p_end}

{synopt :{opt nofp:lot}} suppresses the forest plot; by default the forestplot is displayed{p_end}

{synopt :{opt catp:plot}} requests for the catterpillar plot; by default the catterpillar plot is not displayed{p_end}

{synopt :{opt noov:line}} suppresses the overall line; by default the overall line is displayed{p_end}

{synopt :{opt sub:line}}displays the group line; by default the group lines is not displayed{p_end}

{synopt :{opt nob:ox}}suppresses the display of weight boxes; by default the boxes are displayed{p_end}

{synopt :{opt xla:bel(list)}}defines x-axis labels. No checks are made as to whether these points are sensible. 
So the user may define anything if the {cmd:force} option is used. The points in the list {cmd:must} be comma separated.{p_end}

{synopt :{opt xt:ick(list)}}adds the listed tick marks to the x-axis. The points in the list {cmd:must}
be comma separated.{p_end}

{synopt :{opt nost:ats}}suppresses the display of empirical and model-based statistics {p_end}

{synopt :{opt tex:ts(#)}} increases or decreases the text size of the
texts by specifying {it:#} to be more or less than unity. The default is
usually satisfactory but may need to be adjusted.

{synopt :{opth lc:ols(varlist)}} define columns of additional data to 
the left of the plot. The columns are labelled with the variable label, or the variable name 
if this is not defined.

{synopt :{opth rc:ols(varlist)}}specifies additional columns to the right of the plot. The columns are labelled with the variable label, or the variable name 
if this is not defined.{p_end}

{synopt :}In the comparative design, a variable in {opt lcols()} or {opt rcols()} that differs between the arms is shown in 
two columns under a two-row heading: the variable (e.g. Total), centred over the two arms (e.g. No and Yes). The heading is the 
variable label, or the variable name if there is no label or it is wider than the two columns.{p_end}

{synopt :}With {opt ipd}, {opt lcols()}, {opt rcols()} and {opt sortby()} also take computed columns 
{it:newname}{cmd:=}{it:fn}{cmd:(}{it:varname}{cmd:)}, e.g. {cmd:lcols(n=count(dvt) events=total(dvt) age=mean(age))}; 
see {help metapreg##ipdcols:IPD columns}.{p_end}

{synopt :{opt as:text(percentage)}} specifies the percentage of the graph to be taken up by text; 
default is {cmd:astext(50)}. The percentage must be in the range 10-90.

{synopt :{opt double:}} allows variables specified in {cmd:lcols(varlist)} and {cmd:rcols(varlist)} to 
run over two lines in the plot. This may be of use if long strings are to be used.

{synopt :{opth diam:opts(scatter##connect_options:connect_options)}} controls the appearance of the diamonds. 
See {help scatter##connect_options:connect_options} for the relevant options. e.g {cmd: diamopt(lcolor(red))}
displays {cmd:red} red diamond(s).

{synopt :{opth box:opts(scatter##marker_options:marker_options)}} controls the weight boxes for the study estimates. 
See {help scatter##marker_options:marker_options} for the relevant options. e.g {cmd: boxopt(mcolor(green))}

{synopt :{opth point:opts(scatter##marker_options:marker_options)}} controls the points for the study estimates. 
See {help scatter##marker_options:marker_options} for the relevant options. e.g {cmd: pointopt(msymbol(x) msize(0))}

{synopt :{opth cio:pts(scatter##connect_options:connect_options)}}controls the appearance of confidence intervals for studies. 
See {help scatter##connect_options:connect_options} for the relevant options.

{synopt :{opth arr:owopts(scatter##marker_options:marker_options)}} controls the arrow heads of the confidence intervals that 
extend beyond the x-axis or lie entirely outside it, e.g. {cmd:arrowopts(mcolor(red))}. Line and connect options are not allowed.

{synopt :{opth ol:ineopts(scatter##connect_options:connect_options)}} controls the overall estimates line. 
See {help scatter##connect_options:connect_options} for the relevant options.

{synopt :{opt log:scale}} requests the plot to be in the (natural)log scale{p_end}

{synopt :{help twoway_options}} specifies overall graph options that would appear at the end of a
when all the different plots are combined together. This allows the addition of titles, subtitles, captions,
etc., control of margins, plot regions, graph size, aspect ratio, and the use of schemes.

{synoptline}
{p2colreset}{...}

{marker options}{...}
{title:Options}

{marker design_type}{...}
{dlgtab:Design}
{synoptline}

{pmore}
{cmd:design(general)} notifies the program to perform a general/typical meta-analysis. 
The data are from independent studies; where each row contains data from a different observation. 
The program expects atleast {cmd: n N} to be specified {p_end}

{pmore}
{cmd:design(comparative)} notifies the program that the data is from comparative studies i.e. 
there are two rows of data per each {cmd: studyid}. The first row has the index/treatment data and the second row has the control data.
The required {it:{vars}} has the form {cmd: n N bicat} 
where {it:bicat} is the first covariate which should be a string or labelled numeric variable with two levels. 

{pmore}
{cmd:design(mpair)} notifies the program that the data is from paired-matched studies. 
The program expects atleast {cmd: a b c d} to be is supplied. 
In the dataset, each row contains data from each seperate cross-tabulation between the index and the control group. 

{pmore}
{cmd:design(mcbnetwork)} notifies the program that the data is from matched studies and instructs to perform contrast-based network meta-analysis. 
In the dataset, each row contains data from each seperate cross-tabulation between the index and the control group. 
There can be more than one row of data per each {cmd: studyid}. The required {it:{vars}} has the form {cmd: a b c d index comparator}. 
{cmd: index comparator} are the first two covariates and both should be string or labelled numeric variables. {cmd:index} should have atleast two levels.
When there are matched observations from each study, the proportions are correlated. The confidence intervals for the individual studies are computed accounting for this correlation. 

{pmore}
{cmd:design(pcbnetwork)} indicates that the data is from paired studies and instructs to perform contrast-based network meta-analysis. There can be more than one row of data per each {cmd: studyid}. The required {it:{vars}} has the form {cmd: ab ac N index comparator}.
{cmd: index comparator} are the first two covariates and both should be string or labelled numeric variables. {cmd:index} should have atleast two levels.
{cmd: pcbnetwork} data is actually aggregated {cmd: matched} data where {cmd: ab = a + b}, {cmd: ac = a + c} and 
{cmd: n = a + b + c + d}. Because the {cmd: a b c d} is not available, there is unfortunately no way to account 
for the correlation when computing the confidence intervals for the individual studies.

{pmore}
{cmd:design(abnetwork)} instructs the program to perform arm-based network meta-analysis. 
The rquired {it:{vars}} has the form {cmd: n N cat} where {it:cat} is the 
first covariate which should be a string or labelled numeric variable with atleast two levels. 
There should be atleast two rows of data per {cmd:studyid}. In this design we view the treatments assigned in a study as nested factors within a study. 
The fitted models assumes exchangeability of the treatments effects and that the missing treatments are missing at random (MAR). 

{marker design_options}{...}
{pmore2}
{it: designopts}: {cmd:baselevel(string)}, {cmd:cov(covtype)}, {cmd:coding(centred|indicator)}. These options are relevant in comparative and abnetwork model. 

{pmore2}
{cmd: baselevel(string)} Speficies the label of the reference level of the covariate of interest. 
The default is the first category in the dataset. Usage example {cmd:design(abnetwork, baselevel(label))}.

{pmore2}
{cmd: cov(covtype)} specifies the parameterization of the variance-covariance structure of the random-effects. {it:covtype} is one of the following;
{cmd:independent}, {cmd:unstructured}, {cmd:commonint}, {cmd:commonslope} and {cmd:freeint}. 

{pmore3}
{com:cov(independent)} is the default and  
assumes that event probabilities in the control group and treatment effects are independently normally distributed.

{pmore3}
{com:cov(unstructured)} assumes that event probabilities in the control groups and treatment effects are dependently normally distributed

{pmore3}
{com:cov(commonint)} assumes that event probabilities in the control groups are homogeneous and treatment effects are normally distributed

{pmore3}
{com:cov(commonslope)} assumes that event probabilities in the control groups are normally distributed and the treatment effect is homogeneous.

{pmore3}
{com:cov(freeint)} assumption-free control group event probabilities and normally distributed treatment effects. 
The study intercepts are fixed (stratified), so there is no typical study: of the conditional estimates only the 
contrast on the scale of the link is shown, the odds ratio with {cmd:link(logit)} and the risk ratio with {cmd:link(log)}, 
which do not depend on the intercepts. The summaries of the included studies (proportions, RD, RR, OR) are shown as usual.

{pmore2}
{cmd: coding(centred|indicator)} (comparative and mpair designs) specifies how the arm enters the study-specific (random) 
treatment effect. {cmd:coding(centred)}, the default, codes the arm -0.5/+0.5 (Riley et al. 2020), so that the random 
treatment effect adds the same variance to both arms. {cmd:coding(indicator)} codes the arm 0/1, so that the control arm 
carries no random treatment-effect variance and the treatment arm all of it; this is the coding of earlier versions and 
reproduces earlier results. The fixed part keeps 0/1 coding in both cases: the baseline (control) logit, the summary 
treatment effect and all summaries keep their meaning. With {cmd:coding(centred)} the variance of the study intercepts 
(tau2) is the variance of the arm-average study effect. The option changes the model for {cmd:cov(independent)} and 
{cmd:cov(freeint)}; {cmd:cov(unstructured)} is the same model under both codings (only the 
variance components are reparameterized), and {cmd:cov(commonslope)} has no random treatment effect. 
{cmd:cov(commonint)} always uses {cmd:coding(indicator)}: without study intercepts, a centred random treatment effect 
would also move the control arm, so every study's control risk would vary through the treatment effect, which is not a 
sensible model; the control risk is common to all studies, as the covariance structure states. 
Usage example {cmd:design(comparative, cov(independent) coding(indicator))}.

{marker Inference}{...}
{dlgtab:Inferential Approch}
{synoptline}
{pmore}
{cmd: inference(frequentist)} Frequentist statistics represent the frequency of outcomes under long sequences of hypothetical trials.
In this approach, maximum likelihood estimation is used to obtain the model parameters. 
{helpb melogit} is used for the random-effects model and {helpb binreg} for the fixed-effects model. 
When {cmd:melogit} cannot fit the model with its default integration method, the Laplace approximation is used instead. 
After fitting a random-effects, the posterior distributions are simulated 
to propagate uncertainity about the estimates({help metapreg##GH2007:Gelman and Hill 2006}). 

{pmore}
{bf:Simulation (frequentist).} In each of {opt nsims()} draws (default 800) the fixed effects and the variance
parameters are drawn from their estimated sampling distribution, and every study's random effect(s) are drawn from their
exact conditional posterior given the study's data and the drawn parameters. Each draw thus gives a proportion (and
RR, RD, OR) for every study. The smoothed study rows ({opt smooth}) are the medians and centiles of these draws per study;
the summary of the included studies is, per draw, the average over the studies, each study with equal weight
(with {opt ipd}: first the average over the individuals of a study, then over the studies), and its row gives the
median or mean ({opt stat()}) and the centiles over the draws. A new study for {opt prediction} draws its effect from the
estimated between-study distribution. The table notes call this the posterior distribution: it is the posterior of the
study effects given the estimates (empirical Bayes), not a full Bayesian posterior.{p_end}

{pmore}
{bf:Degenerate fits.} With sparse or zero-event data a frequentist fit can converge to a boundary: some fixed effects
run off to plus or minus infinity on the link scale, with a missing or very large standard error. {cmd:metapreg} then
prints {it:NOTE: The frequentist fit looks degenerate} (a standard error missing, zero or larger than 10 on the link
scale); the estimates and intervals of that fit are unreliable. Consider {cmd:inference(bayesian)} or
{cmd:model(hexact)}, or simplify the model. Large coefficients on their own (for example of a covariate measured as a
proportion) do not trigger the note.{p_end}

{pmore}
{bf:Heterogeneity.} The table {it:Test of heterogeneity} gives the between-study variance of the baseline (tau2) and,
in comparative and paired designs, of the treatment effect (sigma2), with their correlation rho for cov(unstructured).
{it:tau2share} and {it:sigma2share} split the between-study variance into these two parts; the within-study
variance is not included, so they are not I2. The table {it:Latent-scale variance partition} below it relates them to
the variation between individuals. On the link scale the latent variance of an individual's outcome in an arm with
treatment code z is tau2 + z^2*sigma2 + 2z*cov + L, where L is the individual-level variance of the latent-variable
form of the model (logit: pi^2/3 = 3.29; probit: 1; cloglog, loglog: pi^2/6) and z = -0.5/+0.5 with the centred
coding or 0/1 with {cmd:coding(indicator)}. The table gives, per arm, the shares of the baseline, the treatment-effect
and the individual parts; the sum of the first two is the intraclass correlation (ICC) of that arm. In the general
design it gives tau2/(tau2 + L). The individual part is usually by far the largest: most variation in risk is between
individuals, not between studies.{p_end}

{pmore}
{cmd: inference(bayesian)} Bayesian statistics offer both practical utility and arguably greater interpretability.

{pmore}
The Bayesian approach is particularly advantageous when handling small study sizes, zero-event studies, 
and between-study heterogeneity across few studies. The Bayesian framework enhances estimation by incorporating weakly informative prior distributions based on plausible assumptions 
and yielding full posterior distributions for model parameters.

{pmore}
When a correlation between random effects is modeled, the inverse Wishart prior is applied, 
otherwise, an inverse-gamma prior (shape and scale = 0.01) is used for variance parameters. 
The inverse-gamma prior is conditionally conjugate for the variance components. 
Conjugacy enhances computational efficiency and numerical stability.

{pmore}
The default priors for the mean components are normal distributions with mean 0 and variance 10 i.e. N(0,10).
This corresponds to an OR centered at 1, reflecting an assumption of no treatment effect, or proportion centered at 0.5, 
reflecting an assumption of equal probability of success of event and no-event.

{pmore}
{helpb bayesmh} is used.

{marker modeltype}{...}
{dlgtab:Model}
{synoptline}
{pmore}
{opt model(type, modelopts)} specifies the type of model to fit. {it:type} is either {cmd:fixed}, {cmd:random}, {cmd:mixed}, {cmd:hexact}, or {cmd:crbetabin}. 

{pmore}
{cmd:model(hexact)} uses the exact binomial distribution. The model assumes no between-study variance. It is only available in the 
{cmd:frequentist} estimation approach. The exact summary proportions are those of the studies pooled together. With a categorical 
covariate the odds ratio comes from exact logistic regression; in a meta-analysis of rare events with few studies it may provide more 
accurate inferences than maximum likelihood. The estimates are those of {help exlogistic}, but computed directly on the log scale, which also works for 
large datasets. {cmd:model(hexact, exlogistic)} uses {cmd:exlogistic} itself, and can be combined with {cmd:pooled} (see below). It suits small 
datasets: with many patients and events {cmd:exlogistic} stops with "frequency counter overflowed" (r(459)), as in the 42 trials of example 3.2, 
and more memory does not help. For other errors its memory can be raised with, for example, {cmd:model(hexact, exlogistic memory(500m))}. If all events are in one arm, the median unbiased estimate is given, without a standard error. In {cmd:design(comparative)} there are two versions of the exact odds ratio:{p_end}

{pmore2}
{cmd:model(hexact)}, the default: {bf:conditioned on the study}. The arms are compared within each study. Every study keeps its own baseline risk 
and all studies share one common odds ratio (the product of one non-central hypergeometric likelihood per study). Studies with no events in both 
arms (double-zero), or with events only, carry no information on this odds ratio and do not contribute.{p_end}

{pmore2}
{cmd:model(hexact, pooled)}: {bf:arms pooled over the studies}. The arms are added up over the studies and compared as if they came from one study, 
which assumes the same baseline risk in every study. Double-zero studies contribute, through their denominators.{p_end}

{pmore}
The two agree when the allocation ratio (treated to controls) is about the same in every study, or when the baseline risk is. When {it:both} differ
between studies, the pooled odds ratio mixes the treatment effect with differences between the studies, and can even point the other way 
(Simpson's paradox). Prefer the default; {help metapreg##example_three_two:example 3.2} shows a meta-analysis in which the choice does not matter 
and one in which it does. In the general design the levels of a covariate are always compared with the studies pooled.{p_end}

{pmore}
The method is exact conditional inference for a common odds ratio. Its limits: it compares two levels at a time (the two arms, or in the general 
design each level with the base level); other covariates in the model are not adjusted for; and it does not estimate between-study heterogeneity, so 
that the interval is too narrow when the odds ratio differs between studies. Use {cmd:model(random)}, with {cmd:inference(bayesian)} for sparse data, 
when covariates or heterogeneity matter.{p_end}

{pmore}
{cmd:model(fixed)} fits a fixed-effects regression model to the data. The model assumes absence of between-study variability.

{pmore}
{cmd:model(random)} fits a random-effects model e.g. the logistic-normal regression model be fitted to the data when logit (default) link is specified.  

{pmore}
{cmd:model(mixed)} is synonymous to {cmd:model(random)}.  

{pmore}
{cmd:model(crbetabin)} fits common-rho beta-binomial distribution to the data. This requires the installation of the {search betabin}
This option is only feasible in the {cmd:frequentist} estimation approach. 
 
{pmore}
{opt modelopts} specifies the options that give the user
more control on the optimization process. The appropriate options 
feed into the {cmd:binreg}(see {it:{help binreg##maximize_options:maximize_options}}) when {cmd:model(fixed)}, 
{cmd:meqrlogit} (see {it:{help meqrlogit##maximize_options:maximize_options}} and 
{it:{help meqrlogit##laplace:integration_options}}) or {cmd:melogit} (see {it:{help melogit##maximize_options:maximize_options}}) for stata version 16 or higher. 
when {cmd:model(mixed)}, {cmd:betabin}(see {it:{help betabin##betabin_maximize}} when {cmd:model(crbetabin)}), or {cmd:bayesmh} (see {it:{help bayesmh##options_table}})
when {cmd:inference(bayesian)}

{pmore}
In the frequentist approach, the fixed-effects model is maximized using Stata's {help ml} command. This implies that
{cmd: irls} is inadmissible option and {cmd: ml} is implicit. Examples, {cmd: model(random, intpoint(9))} to increase the integration points, 
{cmd: model(random, technique(bfgs))} to specify Stata's BFGS maximiztion algorithm.

{marker linkfunction}{...}
{dlgtab:Link functions}
{synoptline}
{pmore}
{cmd:link(link)} specifies the function to transform the probabilities to a continuous scale that is unbounded. {it:link} is one of the following: {cmd:logit}, {cmd:loglog} and {cmd:cloglog}.

{pmore}
{cmd:link(logit)} is the default link function resulting to the logistic regression i.e. {it: p = exp(xb)/(1 + exp(xb))}.

{pmore}
{cmd:link(loglog)} request the use of the log-log link i.e. {it:p = exp(-exp(xb))}.

{pmore}
{cmd:link(cloglog)} request the use of the complementary log-log link i.e. {it:p = 1 - exp(-exp(xb))}.

{pmore} 
The logit link is symmetric because the probabilities approach zero or one at the same rate. 
The log-log  and complementary log-log  links are asymmetric. Complementary log-log link approaches zero slowly and one quickly. Log-log link approaches zero quickly and one slowly. 
Either the log-log or complementary log-log link will tend to fit better than logistic and are frequently used when the probability of an event is small or large. The reason that logit is so prevalent is because logistic parameters can be interpreted as odds ratios.
When the complementary log-log model holds for the probability of a success, the log-log model holds for the probability
of a failure.

{dlgtab:Study specific confidence intervals}
{synoptline}
{phang}
{opt cimethod(icitype[, scitype])} {cmd:icitype} and {cmd:scitype} depends on the metric requested. 
By default, proportions are displayed, {it:icitype} is exact confidence intervals, and {scitype} is t-distribution confidence intervals.
With comparative and matched data, the Koopman score{help metapreg##koopman1984:Koopman (1984)} 
and constrained maximum likelihood(cml){help metapreg##NB2002:Nam, and Blackwelder (2002)} confidence intervals for ratios are respectively computed.

{dlgtab 10 4:abs}
{pmore2}
The {it:icitype} for proportions is one of the following; {cmd:exact}, {cmd:wald}, {cmd:wilson}, {cmd:agresti}, or {cmd:jeffreys}.

{pmore2}
{opt exact} is the default for proportions and requests exact/Clopper-Pearson binomial confidence intervals.
The intervals are based directly on the binomial distribution unlike the Wilson score or Agresti-Coull. Their actual
coverage probability can be more than nomial value. This conservative nature of the interval means that they are widest, especially with 
small sample size and/or extreme probilities.

{pmore2}
{opt wald} requests for the Wald confidence intervals based on the quantiles from a normal distribution. 

{pmore2}
{opt wilson} requests for Wilson confidence intervals. 
Compared to the Wald confidence intervals, Wilson score intervals; 
have the actual coverage probability close to the nominal value
and have good properties even with small sample size and/or extreme probilities.
However, the actual confidence level does not converge to the nominal level as {it:n}
increases.

{pmore2}
{opt agresti} requests the Agresti-Coull({help metapreg##AC1998:Agresti, A., and Coull, B. A. 1998}) confidence intervals
The intervals have better coverage with extreme probabilities
but slightly more conservation than the Wilson score intervals.

{pmore2}
{opt jeffreys} requests for the Jeffreys confidence intervals.

{pmore2}
See {help metapreg##BCD2001:Brown, Cai, and DasGupta (2001)} and {help metapreg##Newcombe1998:Newcombe (1998)} for a discussion and
comparison of the different binomial confidence intervals.

{dlgtab 10 4:rr|lrr}
{pmore}

{tab}{ul:Comparative/pcbnetwork data}

{pmore2}
The {it:icitype} for proportions ratios from independent proprtions is one of the following; 
{cmd:koopman}, {cmd:katz}, {cmd:wilson}, {cmd:adlog}, {cmd:asinh}, {cmd:noether} or {cmd:bailey}.

{pmore2}
{opt koopman} requests for the Koopman asymptotic score confidence intervals; the {cmd:default}. These intervals have better coverage even for small sample size{p_end}

{pmore2}
{opt katz} requests for the Wald/Katz-log confidence intervals. {help metapreg##KATZ1978:Katz et al(1978)} {p_end}

{pmore2}
{opt adlog} requests for CI's computed using the adjusted-log method. {help metapreg##AHO2015:Aho & Bowyer (2015)}{p_end}

{pmore2}
{opt bailey} requests for CI's computed using the Bailey method. {help metapreg##BAI1987:Bailey(1987)}{p_end}

{pmore2}
{opt asinh} requests for CI's computed using the inverse hyperbolic sine transformation. {help metapreg##AHO2015:Aho & Bowyer (2015)}{p_end}

{pmore2}
{opt noether} requests for CI's computed using the the Noether procedure. {help metapreg##AHO2015:Aho & Bowyer (2015)}{p_end}
 
{tab}{ul:mpair/mcbnetwork data}

{pmore2}
The only {it:icitype} for proportions ratios from dependent proprtions is {cmd:cml}.
The confidence intervals are computed using constrained maximum likelihood (cml). 
These intervals have better coverage even for small sample size{p_end}

{dlgtab 10 4:or|lor}

{tab}{ul:Comparative/pcbnetwork data}
{pmore2}
{opt e:xact} computes the exact CI of the study odds ratio by inverting two one-sided Fishers exact tests. These {cmd:default} intervals are overly convservative. {p_end}

{pmore2}
{opt w:oolf} use Woolf approximation to calculate CI of the study odds ratio.{p_end}

{pmore2}
{opt co:rnfield} use Cornfield approximation to calculate CI of the study odds ratio. These intervals have better coverage even for small sample size{p_end}


{tab}{ul:mpair/mcbnetwork data}

{pmore2}
The only {it:icitype} for odds ratios from dependent proprtions is {cmd:mcnemar}, it computes the Mcnemar odds ratios and their confidence interval; the {cmd:default} for matched data{p_end}


{dlgtab 10 4:rd}

{pmore2}
The only {it:icitype} for proportions differences is {cmd:wald}, it computes Wald confidence intervals for the difference in proportions{p_end}

{marker scitype}{...}
{marker studyrows}{...}
{dlgtab:Study rows: observed, conditional and smoothed}

{pmore}
{bf:Observed rows.} With one row of data per study (or per study arm), the study row in the table and the forest plot
is the observed proportion n/N (or the observed RR, OR, RD) with the confidence interval chosen in {opt cimethod()}.{p_end}

{pmore}
{bf:Conditional rows (several rows per study or study arm).} With individual participant data, or aggregate data in
which a study (arm) has several rows because a covariate varies within it, n/N mixes the covariate groups of the study
and is not comparable between studies. The study row is then a {it:conditional} estimate: a fixed-study logistic
regression gives each study its own intercept (and, in the comparative design, its own treatment effect), with the
coefficients of the other covariates shared by all studies; the margin of each study is taken over its own rows,
weighted by their number of individuals, with a delta-method confidence interval. The header of the interval column
then reads {it:conditional CI}. A study (or study x level row) whose fixed-study fit is degenerate, for example with no
events, has no conditional estimate: its label is marked {bf:*} and it shows the observed estimate with the
{opt cimethod()} interval instead, as explained in a NOTE under the table and the plot.
These rows describe each study as it is, adjusted for the covariates; they use no information from the other studies.{p_end}

{pmore}
{bf:Smoothed rows} ({opt smooth}). The model-based study estimates from the random-effects fit: each study effect is
drawn from its posterior distribution given the study's own data and the fitted model (frequentist: the exact
conditional posterior given the estimates; Bayesian: the MCMC draws), and the row gives the median and centiles of
the resulting proportion (or RR, OR, RD). They borrow strength from the other studies, so they are pulled towards the
summary, the more so the smaller the study. Observed or conditional rows show what each study found; smoothed rows show
what the model believes about each study. A study far from its smoothed estimate fits the model poorly.{p_end}

{marker armspecific}{...}
{dlgtab:Arm-specific covariates (comparative designs)}

{pmore}
A covariate can be constant in one arm and vary in the other, for example the cone depth of treated women (0 for every
untreated woman). The arm effect is then the effect at that constant in the other arm (cone depth 0 among the treated),
which may not be a value anyone has, and {opt at()} sets the covariate in both arms. {cmd:metapreg} prints a NOTE when
it finds such a covariate and fits the model as specified. To get the arm effect at the arm's mean, or at another value,
centre the covariate in that arm before fitting with {help armcentre}; the fit is the same (likelihood, slope), only
the meaning of the arm effect changes. With {opt ipd} the within/between split of such a covariate partly compares
the two arms; {opt split()} lets you leave it undivided.{p_end}

{dlgtab:Summaries confidence/credible intervals}
{synoptline}
{tab}{ul:frequentist estimation}
{pmore2}
{opt t} computes confidence intervals using quantiles from t-distribution; the default{p_end}
{pmore2}
{opt wald} computes confidence intervals using quantiles from the normal distribution{p_end}

{tab}{ul:Bayesian estimation}
{pmore2}
{opt eti} extracts the equal-tailed credible intervals; the default{p_end}
{pmore2}
{opt hpd} extracts the highest posterior density credible intervals{p_end}

{dlgtab:Summary Tables}
{synoptline}
{pmore}
Several words can be combined, e.g. {cmd:sumtable(poprr poprd)}. The tables of ratios and differences need a categorical covariate in the model.{p_end}

{pmore}
{opt sumtable(logit)} displays the conditional log-odds summary estimates{p_end}

{pmore}
{opt sumtable(abs)} displays the conditional and the population-averaged ({help metapreg##Pavlou_etal2015: Pavlou et al.(2015)}) summary proportions; {cmd:conabs} only the conditional, {cmd:popabs} only the population-averaged.{p_end}

{pmore}
{opt sumtable(rd)} displays the conditional and the population-averaged ({help metapreg##Pavlou_etal2015: Pavlou et al.(2015)}) summary proportion differences; {cmd:conrd} only the conditional, {cmd:poprd} only the population-averaged.{p_end}

{pmore}
{opt sumtable(rr)} displays the conditional and the population-averaged ({help metapreg##Pavlou_etal2015: Pavlou et al.(2015)}) summary proportion ratios; {cmd:conrr} only the conditional, {cmd:poprr} only the population-averaged.{p_end}

{pmore}
{opt sumtable(lrr)} displays the conditional and the population-averaged ({help metapreg##Pavlou_etal2015: Pavlou et al.(2015)}) summary log proportion ratios; {cmd:conlrr} only the conditional, {cmd:poplrr} only the population-averaged.{p_end}

{pmore}
{opt sumtable(or)} displays the conditional and the population-averaged ({help metapreg##Pavlou_etal2015: Pavlou et al.(2015)}) summary odds ratios; {cmd:conor} only the conditional, {cmd:popor} only the population-averaged.{p_end}

{pmore}
{opt sumtable(lor)} displays the conditional and the population-averaged ({help metapreg##Pavlou_etal2015: Pavlou et al.(2015)}) summary log odds ratios; {cmd:conlor} only the conditional, {cmd:poplor} only the population-averaged.{p_end}

{pmore}
The conditional log ratios are those behind the ratios: the SE, the test and the p-value are the same as in the {cmd:rr} and {cmd:or} tables.
With {cmd:inference(bayesian)} the conditional log ratios are given as the posterior median with equal-tailed limits.{p_end}

{pmore}
{opt sumtable(none)} requests the suppression of the summary tables{p_end}

{pmore}
{bf:Conditional and population-averaged summaries.} The two tables answer different questions.
The {bf:conditional summary} is the estimate for a {it:typical study}, that is, a study whose random effect is set to 0
and whose covariates are set to their means (averaged over the observed levels of the categorical covariates):
the linear predictor mu + b*xbar is back-transformed once, for example invlogit(mu + b*xbar).
The {bf:summary of the included studies} (population-averaged) is the average over the included studies:
in every simulated draw each study keeps its own random effect and its own covariate values, its proportion is
back-transformed, and the proportions are averaged over the studies (the RR, RD and OR are formed from these averages),
for example the mean over k of invlogit(mu + b*x_k + u_k).{p_end}

{pmore}
Because the back-transformation is not linear, the average of the back-transformed values is not the back-transform
of the average. With small proportions and a large between-study variance the high-risk studies pull the average up;
heterogeneity in the treatment effect moves the population-averaged ratio towards 1. In the bcg data with latitude
the conditional RR is 0.49 and the population-averaged RR 0.55; with a common treatment effect (no slope variance)
they are 0.62 and 0.63. Use the conditional summary for the effect in a typical study (comparable with a two-stage
meta-analysis) and the summary of the included studies for the risk or effect averaged over their populations.
A large gap between the two reflects heterogeneity, not an error.{p_end}

{pmore}
{opt sumtable(all)} displays the tables of {cmd:logit}, {cmd:abs}, {cmd:rd}, {cmd:rr} and {cmd:or}; add {cmd:lrr} or {cmd:lor} for the log ratios, e.g. {cmd:sumtable(all lor)}{p_end}

{dlgtab:Plotted Metric}
{synoptline}
{pmore}
{opt outplot(abs)} requests the display of the study-specific and summary proportions, 
the default and only option when design({cmd:general}).

{pmore}
{opt outplot(rr)} requests the display of the study-specific and summary proportion ratios. 
This is default when ({cmd:comparative}), design({cmd:abnetwork}), 
design({cmd:mpair}), design({cmd:pcbnetwork}), or design({cmd:mcbnetwork}).{p_end}

{pmore}
{opt outplot(rd)} requests the display of the study-specific and summary proportion differences. 
This option is relevant when in design({cmd:comparative}), design({cmd:abnetwork}), 
design({cmd:mpair}), design({cmd:pcbnetwork}), or design({cmd:mcbnetwork}).{p_end}

{pmore}
{opt outplot(lrr)} requests the display of the study-specific and summary log proportion ratios. 
This option is relevant when in design({cmd:comparative}), design({cmd:abnetwork}), 
design({cmd:mpair}), design({cmd:pcbnetwork}), or design({cmd:mcbnetwork}).{p_end}

{pmore}
{opt outplot(or)} requests the display of the study-specific and summary odds ratios. 
This option is relevant when in design({cmd:comparative}), design({cmd:abnetwork}), 
design({cmd:mpair}), design({cmd:pcbnetwork}), or design({cmd:mcbnetwork}).{p_end}

{pmore}
{opt outplot(lor)} requests the display of the study-specific and summary log odds ratios. 
This option is relevant when in design({cmd:comparative}), design({cmd:abnetwork}), 
design({cmd:mpair}), design({cmd:pcbnetwork}), or design({cmd:mcbnetwork}).{p_end}


{marker at}{...}

{dlgtab:at()}



{pmore}

{opt at(var = (numlist) [var2 = (numlist) ...])} reports the summaries at the given values of continuous covariates, 

for example {cmd:at(lat = (20(10)50))}. The conditional rows give the estimate at each value with the other covariates 

at their means (averaged over the observed levels of the categorical covariates). The population-averaged rows set 

every study (or individual) to the value, the other covariates as observed, and average over the included studies. 

The first value is the reference: the RD, RR and OR of every other value are against it, computed draw by draw 

(population-averaged) or by the delta method (conditional). With individual participant data and a split covariate, 

the value moves the within-study part; see {help metapreg##ipd:IPD}. In the comparative designs only the conditional rows are given (frequentist), with a NOTE; the Bayesian fit ignores {opt at()} there.{p_end}



{marker prediction}{...}

{dlgtab:Prediction}



{pmore}

{opt prediction} adds, under every summary, the distribution of the proportion (or RR, OR, RD) in a new study from 

the same population: its median, the 50% interval and the {opt level()}% prediction interval. It is shown as a row 

"Prediction (new study)" in the tables and the forest plot (a line over the limits, a hollow diamond at the median). 

Frequentist: in every simulation draw the new study's effect is drawn from the estimated between-study distribution. 

Bayesian: a copy of the data with a new study identifier and no events enters the model, so its posterior is the 

predictive distribution. The summaries describe the included studies; the prediction describes a study not yet seen, 

and is wider when the between-study variance is large. Requires a random-effects model.{p_end}



{marker replay}{...}

{dlgtab:Replay}



{pmore}

Every run saves its results (data, estimates and settings), by default to a temporary file of the Stata session, 

or to {it:filename}{cmd:.dta} and {it:filename}{cmd:.mpr} with {opt saving(filename)}. {cmd:metapreg, replay} shows the 

tables and plots of the last run again; {cmd:metapreg, replay using(}{it:filename}{cmd:)} those of a saved run. Display 

options can be changed in a replay without refitting: {opt outplot()}, {opt sumtable()}, {opt smooth}, 

{opt prediction} (Bayesian: only if the run had it), {opt lcols()}, {opt rcols()}, {opt sortby()}, {opt xlabel()}, 

{opt nowt}, {opt nobox}, {opt nohet}, {opt betweenpct()}, the graph options. Options that change the model (covariates, 

{opt model()}, {opt design()}, {opt by()}, {opt stratify}, {opt inference()}, {opt link()}, {opt level()}, {opt nsims()}) 

need a new run.{p_end}



{marker ipd}{...}
{dlgtab:Individual participant data}
{synoptline}
{pmore}
{opt ipd} declares individual participant data: one row per individual, {it:depvars} is a single 0/1 outcome and 
{it:studyid} identifies the study of each individual. The model is the same one-stage random-effects logistic model 
as for aggregate data; individuals with the same covariate pattern within a study are collapsed to counts before fitting, 
which gives the same likelihood in far less time.{p_end}

{pmore}
{opt nosplit} keeps individual-level covariates undivided. By default, a continuous covariate {it:x} that varies within studies 
is split into two covariates:{p_end}

{p 12 12 2}
{it:x}{cmd:within} = {it:x} minus the study mean of {it:x}{break}
{it:x}{cmd:between} = study mean of {it:x} minus the overall mean of {it:x}{p_end}

{pmore}
{bf:Why split.} A covariate measured on individuals carries two different associations. The {it:within-study} association 
compares individuals {it:in the same study}: how does the risk of an individual change with {it:x}? The {it:between-study} 
association compares {it:studies}: are studies whose participants have a higher average {it:x} studies with a higher 
risk? The two need not agree, and they can have opposite signs. Studies differ in many ways besides the average of {it:x} 
(setting, period, population, standard of care, outcome definition), and all of these differences are carried by the 
between-study association. It is therefore open to confounding at the study level: the ecological (aggregation) bias 
that limits meta-regression of aggregate data. An undivided covariate assumes the two associations are equal and 
estimates a single coefficient that is a weighted mixture of both; when they differ, that coefficient answers 
neither question and can be pulled towards zero or even change sign 
({help metapreg##BP2003:Begg and Parides 2003}; {help metapreg##NK1998:Neuhaus and Kalbfleisch 1998}).{p_end}

{pmore}
{bf:Which coefficient to read.} Interpret the {cmd:within} coefficient: it is estimated from comparisons inside each 
study, so it is free of study-level confounding, and it is the association for an individual 
({help metapreg##Riley2020:Riley et al. 2020} recommend basing participant-level associations and interactions on 
within-study information only). Treat the {cmd:between} coefficient as a check, not as an effect: it rests on as many 
data points as there are studies. A between coefficient that differs clearly from the within coefficient is a sign of 
study-level confounding and is exactly the case where an undivided covariate misleads. Covariates that are constant 
within each study (year of publication, country, a study-wide mean) have no within part: they are entered as they are 
and their coefficients are between-study (ecological) associations.{p_end}

{pmore}
{bf:Categorical covariates.} A categorical covariate that varies within studies (smoking status, treated or not) is split 
in the same spirit, in the form of {help metapreg##Mundlak1978:Mundlak (1978)}. The level indicators stay in the model 
as they are, and for every level {it:j} except the base, the proportion of the study's individuals at that level is added, 
centred on the overall proportion:{p_end}

{p 12 12 2}
{it:var}{it:j}{cmd:between} = proportion of the study's individuals with {it:var} = {it:j} minus the overall proportion{p_end}

{pmore}
With the study proportions in the model, the coefficient of each level indicator is a within-study contrast: this level 
against the base for individuals of the same study. The level rows, the RR, OR and RD against the base, and the Wald test 
of the covariate therefore keep their usual form and are now within-study quantities. The coefficient of a proportion is 
the {it:contextual} effect, the between-study association minus the within-study one. The comparison of 
{cmd:design(comparative)} and the {opt by()} variable are not split, nor are covariates that are constant within every study.{p_end}

{pmore}
{bf:Choosing which covariates to split: split(varlist).} By default every covariate that can be split is split; 
{opt nosplit} splits none. {opt split(varlist)} splits only the covariates listed and enters the others undivided, e.g. 
{cmd:split(smoke ageband)} with {cmd:i.smoke c.conedepth i.ageband}. This is useful when a covariate has a study-level 
part that cannot be estimated: a dose given only to treated individuals (0 for every control) has study means that 
follow the proportion treated, so its between part is nearly collinear with the comparison and its coefficient 
degenerates. Factor-variable prefixes may be given ({cmd:split(i.smoke)}). A listed covariate that cannot be split 
(constant within studies, the {opt by()} variable, the comparison of {cmd:design(comparative)}) is an error, as is 
{opt split()} together with {opt nosplit}.{p_end}

{pmore}
{bf:The within- and between-study table.} After the summaries, a table gives for every split covariate (and every 
non-base level of a split categorical covariate) the within-study odds ratio, the between-study odds ratio, the range 
of the study means or study proportions, and the p-value of the test that the two are equal. The test is the test that 
the contextual effect is zero, the Mundlak form of the Hausman test of random against fixed study effects 
({help metapreg##Mundlak1978:Mundlak 1978}; {help metapreg##Hausman1978:Hausman 1978}; 
{help metapreg##BJ2015:Bell and Jones 2015}); for individual participant data meta-analysis see 
{help metapreg##Hua2017:Hua et al. (2017)}. A small p-value says that the between-study association cannot be read as 
the individual-level one, which is the case where an aggregate analysis or an undivided covariate misleads.{p_end}

{pmore}
{bf:Units of the between-study odds ratio: betweenpct(#).} For a continuous covariate the between-study odds ratio is 
per unit of the study mean, the same unit as the within-study odds ratio. For a level of a categorical covariate the 
natural unit, a study in which everybody is at the level against a study in which nobody is, lies far outside the data: 
no two real studies differ by 100 percentage points. The table therefore reports the between-study odds ratio per 
{opt betweenpct(#)} percentage points of study proportion, by default 10, a difference of the size seen between 
studies. Read the reported range of study proportions first and choose # to match it: if the proportions of a level run 
from 0% to 5%, {cmd:betweenpct(5)} describes the largest difference in the data, and an odds ratio per 10 points 
already extrapolates. The same caution holds for continuous covariates: a between-study odds ratio per unit of the 
study mean says little when the study means span a few tenths of a unit. {opt betweenpct()} changes the display only, 
so it can be changed in {cmd:replay} without refitting.{p_end}

{pmore}
{bf:An illustration.} In the preterm delivery data ({cmd:ptd i.smoke c.aged}, 10 studies), smoking against not 
smoking has a within-study odds ratio of 1.31 (1.28 to 1.34) and a between-study odds ratio of 0.93 (0.69 to 1.25) 
per 10 points of study proportion of smokers: individual smokers are at higher risk, but studies with more smokers 
are not. The test of equality does not reject (p = 0.51) because the between-study estimate is imprecise, which is 
typical: the between part rests on 10 study proportions. Past smokers show the opposite pattern: 1.16 within against 
1.67 between (p = 0.001). Past smokers were recorded in only a few studies (study proportions 0% to 26%), and studies 
that recorded them differ in risk for other reasons, so the between-study association cannot be read as an effect of past smoking. 
For "unknown" smoking status the study proportions run from 0% to 10%, so {cmd:betweenpct(5)} matches the data and 
the default 10 points already sits at the edge of the range. For age, within and between agree (p = 0.78; the study mean 
ages span 28.5 to 34.9 years).{p_end}

{pmore}
{bf:Population-averaged rows of categorical covariates.} The summary of the included studies for a level is the summary of the individuals who have that level, as they are: their smoothed risks (study effects drawn from their posterior given the study's data, as {opt smooth}) averaged within each study and then over the studies, each study with equal weight. These rows describe the individuals; they are not adjusted. A contrast between two levels therefore also reflects whatever else differs between the individuals who have them: their other covariates and the studies they come from. In the preterm delivery data, for example, the odds ratio of treated against untreated women was 1.04 conditional on cone depth but 1.51 by observed level: treated women carry their cone depth. The adjusted comparison is in the conditional rows.{p_end}

{pmore}
{opt standardize} replaces these rows by standardized (counterfactual) ones: in every simulation draw every individual is set to the level (and then to the base), with the other covariates as observed, and the predictions are averaged within each study and then over the studies. Contrasts between levels then reflect the levels only, averaged over the included individuals rather than for an average individual (for the odds ratio this differs from the conditional odds ratio even without confounding). Available for {cmd:design(general)} without {opt by()}, {opt at()} or {opt interaction}.{p_end}

{pmore}
With {opt at()}, the values given move the {cmd:within} part of the covariate (the comparison of individuals 
within the same studies); the {cmd:between} part stays as observed. Contrasts against the first {opt at()} value 
(RD, RR and OR in the summary tables) are therefore within-study contrasts. See {help metapreg##example_three_one:example 3.1}.{p_end}

{pmore}
{opt nocollapse} fits the individual rows without collapsing them to covariate patterns (same results, slower).{p_end}

{marker ipdcols}{...}
{pmore}
{bf:Columns in the table and plot.} With aggregate data the counts are variables and are shown with {opt lcols()} 
or {opt rcols()}. With {opt ipd} the study rows are made from the individuals, so these options also take computed 
columns {it:newname}{cmd:=}{it:fn}{cmd:(}{it:varname}[{cmd:,} {it:options}]{cmd:)}, where {it:fn} is an {help egen} 
function of one variable ({cmd:count}, {cmd:total}, {cmd:mean}, {cmd:median}, {cmd:sd}, {cmd:min}, {cmd:max}, 
{cmd:iqr}, {cmd:pctile(}{it:varname}{cmd:, p(}{it:#}{cmd:))}, ...). It is computed over the individuals of each row: 
a study (and level of the first categorical covariate) in the general design, a study arm in the comparative design, 
in the estimation sample. {it:newname} heads the column; {cmd:count} and {cmd:total} are shown as integers, the 
others with {opt dp()}. Variables and computed columns can be mixed, and a computed name can be used in 
{opt sortby()}:{p_end}

{pmore2}
{cmd:. metapreg dvt i.ddimdich, studyid(study) ipd design(comparative) lcols(n=count(dvt) events=total(dvt)) sortby(n)}{p_end}

{pmore}
A variable listed as such must be constant within each row (e.g. a study characteristic); a patient-level 
variable is shown through a summary of it. On {help metapreg##replay:replay}, use the names of the computed columns.{p_end}


{marker examples}{...}
{title:Examples}

{marker example_one_one}{...}
{cmd : 1. Intercept-only model}
{synoptline}

{pmore}
{cmd : 1.1 Summary by triage group}

{pmore}
The dataset used in examples 1.1-1.2 was used previously to produce Figure 1 
in {help metapreg##MA_etal2009:Marc Arbyn et al.(2009)}.

{pmore}
Fit a single model to all data and report summary estimates grouped by triage group. 

{pmore2}
{stata "use http://fmwww.bc.edu/repec/bocode/a/arbyn2009jcellmolmedfig1.dta":. use http://fmwww.bc.edu/repec/bocode/a/arbyn2009jcellmolmedfig1.dta}
{p_end}

{pmore2}
{cmd :. #delimit ;}
{p_end}

{pmore2}
{cmd :. metapreg num denom, }
{p_end}
{pmore3}
{cmd : studyid(study) }
{p_end}
{pmore3}
{cmd :by(tgroup) }
{p_end}
{pmore3}
{cmd :cimethod(exact) }
{p_end}
{pmore3}
{cmd :label(namevar=author, yearvar=year) catpplot }
{p_end}
{pmore3}
{cmd :xlab(.25, 0.5, .75, 1) }
{p_end}
{pmore3}
{cmd :subti(Atypical cervical cytology, size(4)) }
{p_end}
{pmore3}
{cmd :texts(1.5)  smooth gof;}	
{p_end}

{pmore2}
{cmd:. #delimit cr}
{p_end}

{pmore}
{it:({stata "metapreg_examples metapreg_example_one_one":click to run})}

{synoptline}

{pmore}
{cmd: 1.2 Different models by triage group}

{pmore}
With the {cmd: by(tgroup)} option in {help metapreg##example_one_one:Example1.1} the conditional estimates in each group are identical. 
To fit different models and obtain seperate tables and graphs for each group, use instead the {help by} prefix instead i.e {cmd: bysort tgroup:} 
or {cmd: by tgroup:} if {cmd:tgroup} is already sorted. The option {cmd:rc0} ensures that the program runs in all groups even when there could
be errors encountered in one of the sub-group analysis. Without the option, the program stops running when the 
first error occurs in one of the groups.

{pmore}
Fit a logistic regression for each category in triage group with specified x-axis label, Wilson confidence intervals for the studies, e.t.c.

{pmore2}
{stata "use http://fmwww.bc.edu/repec/bocode/a/arbyn2009jcellmolmedfig1.dta":. use http://fmwww.bc.edu/repec/bocode/a/arbyn2009jcellmolmedfig1.dta}
{p_end}

{pmore2}
{cmd:. #delimit ;}
{p_end}

{pmore2}
{cmd:. bys tgroup, rc0: metapreg num denom, }
{p_end}
{pmore3}
{cmd:studyid(study) }
{p_end}
{pmore3}
{cmd:cimethod(wilson) }
{p_end}
{pmore3}
{cmd:label(namevar=author, yearvar=year) catpplot }
{p_end}
{pmore3}
{cmd:xlab(.25, 0.5, .75, 1) }
{p_end}
{pmore3}
{cmd:subti(Atypical cervical cytology, size(4)) }
{p_end}
{pmore3}
{cmd:texts(1.5)  smooth;}
{p_end}
{pmore3}

{pmore2}
{cmd:. #delimit cr}
{p_end}

{pmore2}
{it:({stata "metapreg_examples metapreg_example_one_two":click to run})}


{synoptline}
{pmore}
{cmd : 1.3 Proportions near 0}

{pmore}
Logistic regression correctly handles the extreme cases appropriately without need for transformation or continuity correction. 

{pmore}
The dataset used in this example produced the top-left graph in figure two in
{help metapreg##Ioanna_etal2009:Ioanna Tsoumpou et al. (2009)}.

{pmore2}
{stata "use http://fmwww.bc.edu/repec/bocode/t/tsoumpou2009cancertreatrevfig2WNL.dta":. use http://fmwww.bc.edu/repec/bocode/t/tsoumpou2009cancertreatrevfig2WNL.dta}
{p_end}

{pmore2}
{cmd:.	metapreg p16p p16tot, ///}
{p_end}
{pmore3}
{cmd: studyid(study) ///}
{p_end}
{pmore3}
{cmd: label(namevar=author, yearvar=year) catpplot ///}
{p_end}
{pmore3}
{cmd: sortby(year author) ///}
{p_end}
{pmore3}
{cmd: xlab(0, .1, .2, 0.3, 0.4, 0.5) ///}
{p_end}
{pmore3}
{cmd: xline(0, lcolor(black)) ///}
{p_end}
{pmore3}
{cmd: ti(Positivity of p16 immunostaining, size(4) color(blue)) ///}
{p_end}
{pmore3}
{cmd: subti("Cytology = WNL", size(4) color(blue)) ///}
{p_end}
{pmore3}
{cmd: pointopt(msymbol(X) msize(2)) ///}
{p_end}
{pmore3}
{cmd: texts(1.5) smooth gof}
{p_end}
{pmore}
{it:({stata "metapreg_examples metapreg_example_one_three":click to run})}

{synoptline}

{pmore}
{cmd : 1.4 Proportions near 0 - loglog link}

{pmore}
The loglog regression is an extension of the logistic regression model and is particularly useful when the probability of an event is very small. 

{pmore2}
{stata "use http://fmwww.bc.edu/repec/bocode/t/tsoumpou2009cancertreatrevfig2WNL.dta":. use http://fmwww.bc.edu/repec/bocode/t/tsoumpou2009cancertreatrevfig2WNL.dta}
{p_end}

{pmore2}
{cmd:.	metapreg p16p p16tot, link(loglog) ///}
{p_end}
{pmore3}
{cmd: studyid(study) ///}
{p_end}
{pmore3}
{cmd: label(namevar=author, yearvar=year) catpplot ///}
{p_end}
{pmore3}
{cmd: sortby(year author) ///}
{p_end}
{pmore3}
{cmd: xlab(0, .1, .2, 0.3, 0.4, 0.5) ///}
{p_end}
{pmore3}
{cmd: xline(0, lcolor(black)) ///}
{p_end}
{pmore3}
{cmd: ti(Positivity of p16 immunostaining, size(4) color(blue)) ///}
{p_end}
{pmore3}
{cmd: subti("Cytology = WNL", size(4) color(blue)) ///}
{p_end}
{pmore3}
{cmd: pointopt(msymbol(X) msize(2)) ///}
{p_end}
{pmore3}
{cmd: texts(1.5) smooth gof}
{p_end}
{pmore}
{it:({stata "metapreg_examples metapreg_example_one_four":click to run})}

{synoptline}

{cmd: 2. Meta-regression}
{synoptline}
{pmore}
{cmd: 2.1 Independent studies}

{pmore}
 The use of {cmd: by(tgroup)} in {help metapreg##example_one_one:Example 1.2} only allows informal testing of differences between the sub-groups.
 The formal testing is perfomed by fitting a logistic regression with triage used as a categorical covariate. 
 
{pmore2}
{stata "use http://fmwww.bc.edu/repec/bocode/a/arbyn2009jcellmolmedfig1.dta":. use http://fmwww.bc.edu/repec/bocode/a/arbyn2009jcellmolmedfig1.dta}
{p_end}

{pmore2}
{cmd:. metapreg num denom tgroup, ///}
{p_end}
{pmore3}
{cmd:studyid(study) ///}
{p_end}
{pmore3}
{cmd:sumtable(all) ///}
{p_end}
{pmore3}
{cmd:cimethod(exact) ///}
{p_end}
{pmore3}
{cmd:label(namevar=author, yearvar=year)  ///}
{p_end}
{pmore3}
{cmd:xlab(.25, 0.5, .75) ///}
{p_end}
{pmore3}
{cmd:subti(Atypical cervical cytology, size(4)) ///}
{p_end}
{pmore3}
{cmd:texts(1.5)  summaryonly }
{p_end}

{pmore2}		
{it:({stata "metapreg_examples metapreg_example_two_one":click to run})}

{synoptline}
{pmore}
{cmd : 2.2 Comparative studies}

{synoptline}

{pmore}
{cmd: Incorporating weakly informative prior distributions based on plausible assumptions;}

{pmore2}
{cmd : 2.2.1 To overcome non-convergence issues - proportions near 0}

{pmore2}
{help metapreg##HEMKENS2016:Hemkens et al. (2016)} investigated the risk of fatal stroke after long-term colchicine use. 
Three out of four studies contained double-zero events.

{pmore2}
Fit a mixed-effects logistic regression model assuming event probabilities (logit scale) in the control groups and 
treatment effects (log ORs) are independently normally distributed i.e.  {cmd :design(comparative, cov(independent))}

{pmore2}
{stata "use https://github.com/VNyaga/Metapreg/blob/master/Build/hemkens2016analysis110.dta?raw=1":. use https://github.com/VNyaga/Metapreg/blob/master/Build/hemkens2016analysis110.dta?raw=1}
{p_end}

{pmore2}
{cmd :. gsort study -treatment}	
{p_end}

{pmore2}
{cmd :. #delimit ;}
{p_end}

{pmore2}
{cmd :. metapreg event total treatment,} 
{p_end}
{pmore3}
{cmd :studyid(study)} 
{p_end}
{pmore3}
{cmd :{ul:design(comparative, cov(independent))}} 
{p_end}
{pmore3}
{cmd :smooth gof  catpplot nofplot} 
{p_end}
{pmore3}
{cmd :outplot(rr)  xline(1) sumstat(Risk Ratio)} 
{p_end}
{pmore3}
{cmd :xlab(0, 1, 30) logscale} 
{p_end}
{pmore3}
{cmd :texts(2.35)  astext(80);} 
{p_end}

{pmore2}
{cmd:. #delimit cr}
{p_end}

{pmore}
{it:({stata "metapreg_examples metapreg_example_two_two_one":click to run})}

{pmore2}
The model does not converge, the point estimates and standard errors 
are {cmd:excessively large} or {cmd:undefined}. This occurs because 
the event probabilities are/close to zero and therefore, 
the likelihood function is almost flat, indicating limited information from the 
data about the parameters of interest. Consequently, 
the maximum likelihood algorithms struggled to converge, 
as gradient values near a flat surface were close to zero. 

{pmore2}
To switch to Bayesian estimation, add the options {cmd:inference(bayesian)} and {cmd:bwd(path)} 
where {it:path} is a directory path specifying the location where the simulation results containing 
MCMC samples should be saved. 

{pmore2}
{cmd :. global wdir "C:\DATA\WIV\Projects\Stata\Metapreg\mcmcresults"}	
{p_end}

{pmore2}
{cmd :. #delimit ;}
{p_end}

{pmore2}
{cmd :. metapreg event total treatment,} 
{p_end}
{pmore3}
{cmd :studyid(study)} 
{p_end}
{pmore3}
{cmd :design(comparative, cov(independent))}
{p_end}
{pmore3}
{cmd:{ul :inference(bayesian) bwd($wdir)}}
{p_end}
{pmore3}
{cmd :smooth gof  catpplot nofplot} 
{p_end}
{pmore3}
{cmd :outplot(rr)  xline(1) sumstat(Risk Ratio)} 
{p_end}
{pmore3}
{cmd :xlab(0, 1, 30) logscale} 
{p_end}
{pmore3}
{cmd :texts(2.35)  astext(80);} 
{p_end} 

{pmore2}
{cmd:. #delimit cr}
{p_end}

{pmore2}
The Bayesian estimate of the between-study variance components 
are {cmd:0.81} (variance of control group event probabilities in the logit scale) 
and {cmd:1.17} (treatment-effects in log OR scale). 
The population-averaged summary RR is {cmd:2.52 [0.09, 482.71]}. 

{synoptline}
{pmore2}
{cmd : 2.2.2 To enhance estimation of the between-study variance - three studies }

{pmore2}
{help metapreg##BENDER2018:Bender et al. (2018)} conducted a meta-analysis of three studies evaluating the risk of fever following sipuleucel-T therapy 
in asymptomatic or minimally symptomatic metastatic castrate-resistant prostate cancer. 

{pmore2}
Fit a mixed-effects logistic regression model assuming event probabilities (logit scale) in the control groups and 
treatment effects (log ORs) are independently normally distributed i.e.  {cmd :design(comparative, cov(independent))}

{pmore2}
{stata "use https://github.com/VNyaga/Metapreg/blob/master/Build/bender2018fig2.dta?raw=1":. use https://github.com/VNyaga/Metapreg/blob/master/Build/bender2018fig2.dta?raw=1}
{p_end}

{pmore2}
{cmd :. #delimit ;}
{p_end}

{pmore2}
{cmd :. metapreg event total treatment,} 
{p_end}
{pmore3}
{cmd :studyid(study) {ul:design(comparative, cov(independent))}} 
{p_end}
{pmore3}
{cmd :smooth gof  catpplot nofplot cimethod(,wald)} 
{p_end}
{pmore3}
{cmd :outplot(rr) xline(1) sumstat(Risk Ratio) } 
{p_end}
{pmore3}
{cmd :xlab(1, 5, 30) logscale} 
{p_end}
{pmore3}
{cmd :texts(2) astext(70);} 
{p_end}

{pmore2}
{cmd:. #delimit cr}
{p_end}

{pmore}
{it:({stata "metapreg_examples metapreg_example_two_two_two":click to run})}

{pmore2}
The frequentist estimates for the between-study variance components are both very close to zero 
reducing the model to fixed-effects logistic regression. The population-averaged summary RR is {cmd:2.63 [1.83, 3.71]}. 

{pmore2}
Switch to Bayesian estimation by add the options {cmd:inference(bayesian)} and {cmd:bwd(path)} 
where {it:path} is a directory path specifying the location where the simulation results containing 
MCMC samples should be saved. 

{pmore2}
{cmd :. global wdir "C:\DATA\WIV\Projects\Stata\Metapreg\mcmcresults"}	
{p_end}

{pmore2}
{cmd :. #delimit ;}
{p_end}

{pmore2}
{cmd :. metapreg event total treatment,} 
{p_end}
{pmore3}
{cmd :studyid(study) design(comparative, cov(independent))} 
{p_end}
{pmore3}
{cmd:{ul :inference(bayesian) bwd($wdir)}}
{p_end}
{pmore3}
{cmd :smooth gof  catpplot nofplot} 
{p_end}
{pmore3}
{cmd :outplot(rr) xline(1) sumstat(Risk Ratio) } 
{p_end}
{pmore3}
{cmd :xlab(1, 5, 30) logscale} 
{p_end}
{pmore3}
{cmd :texts(2) astext(70);} 
{p_end}

{pmore2}
{cmd:. #delimit cr}
{p_end}

{pmore2}
The Bayesian estimate of the between-study variance components 
are {cmd:0.05} (variance of control group event probabilities in the logit scale) and {cmd:0.06} (treatment-effects in log OR scale). 
The population-averaged summary RR is {cmd:2.75 [1.90, 4.35]}. 

{synoptline}
{pmore2}
{cmd : 2.2.3 To enhance estimation of the between-study variance - meta-regression of sparse studies}

{pmore2}
{help metapreg##HEMKENS2016:Hemkens et al. (2016)} investigated the risk of cardiovascular mortality after long-term colchicine use. 
The meta-analysis included seven studies, two with double-zero events and three with single-zero events. 

{pmore2}
Fit a mixed-effects logistic regression model assuming event probabilities (logit scale) in the control groups are homogeneous and 
treatment effects (log ORs) are normally distributed i.e.  {cmd :design(comparative, cov(commonint))}

{pmore2}
{stata "use https://github.com/VNyaga/Metapreg/blob/master/Build/hemkens2016analysis18.dta?raw=1":. use https://github.com/VNyaga/Metapreg/blob/master/Build/hemkens2016analysis18.dta?raw=1}
{p_end}

{pmore2}
{cmd :. gsort study -treatment}	
{p_end}

{pmore2}
{cmd :. #delimit ;}
{p_end}

{pmore2}
{cmd :. metapreg event total treatment,} 
{p_end}
{pmore3}
{cmd :studyid(study)} 
{p_end}
{pmore3}
{cmd :{ul:design(comparative, cov(commonint))}}
{p_end}
{pmore3}
{cmd :smooth gof catpplot nofplot}  
{p_end}
{pmore3}
{cmd :outplot(rr) xline(1)  sumstat(Risk Ratio)}
{p_end}
{pmore3}
{cmd :xlab(0.01, 1, 100) logscale}
{p_end}
{pmore3}
{cmd :texts(1.75) astext(60);}
{p_end}

{pmore2}
{cmd:. #delimit cr}
{p_end}

{pmore}
{it:({stata "metapreg_examples metapreg_example_two_two_three":click to run})}

{pmore2}
The frequentist estimate of the treatment effect between-study variance is very close zero ({cmd:4.69e-33}) 
reducing the model to fixed-effects logistic regression. The population-averaged summary RR is {cmd:0.20 [0.06, 0.63]}. 

{pmore2}
To switch to Bayesian estimation, add the options {cmd:inference(bayesian)} and {cmd:bwd(path)} 
where {it:path} is a directory path specifying the location where the simulation results containing 
MCMC samples should be saved. 

{pmore2}
{cmd :. global wdir "C:\DATA\WIV\Projects\Stata\Metapreg\mcmcresults"}	
{p_end}

{pmore2}
{cmd :. #delimit ;}
{p_end}

{pmore2}
{cmd :. metapreg event total treatment,} 
{p_end}
{pmore3}
{cmd :studyid(study)} 
{p_end}
{pmore3}
{cmd :design(comparative, cov(commonint))}
{p_end}
{pmore3}
{cmd:{ul :inference(bayesian) bwd($wdir)}}
{p_end}
{pmore3}
{cmd :smooth gof catpplot nofplot}  
{p_end}
{pmore3}
{cmd :outplot(rr)  sumstat(Risk Ratio)}
{p_end}
{pmore3}
{cmd :xlab(0.01, 1, 100) logscale}
{p_end}
{pmore3}
{cmd :xline(1) texts(1.75) astext(60);}
{p_end}

{pmore2}
{cmd:. #delimit cr}
{p_end}

{pmore2}
The Bayesian estimate of the treatment effect between-study variance is {cmd:0.15}. 
The population-averaged summary RR was {cmd:0.22 [0.05, 0.71]}. 

{synoptline}

{pmore2}
{cmd : 2.2.4 BCG Vaccination - categorical covariate}

{pmore2}
The data used in examples 3.1-3.3 are as presented in table IV of {help metapreg##Berkey_etal1995:Berkey et al. (1995)}
By supplying the risk-ratios and their variability, {help metapreg##Sharp1998:Sharp (1998)} Sharp demonstrates meta-analysis of odds-ratios with the {help meta} command. 
He fitted a random and a fixed effects model to the data. 

{pmore2}
The logistic regression model appropriately accounts for both within- and between-study heterogeneity, with vaccination arm as a covariate. 
The options {cmd:comparative} indicates that the data is comparative. The first covariate {cmd:bcg}, identifies the first and the second observations of the pair. 
The risk-ratios are requested with the option {cmd:outplot(rr)}. 
   
{pmore2}
{stata `"use "http://fmwww.bc.edu/repec/bocode/b/bcg.dta""':. use "http://fmwww.bc.edu/repec/bocode/b/bcg.dta"}
{p_end}

{pmore2}
{cmd: .metapreg cases_tb population bcg,  /// }
{p_end}
{pmore3}
{cmd: studyid(study) model(mixed, intmethod(mv)) ///}
{p_end}
{pmore3}
{cmd: design(comparative, cov(commonslope))	///}
{p_end}
{pmore3}
{cmd: outplot(rr) ///}
{p_end}
{pmore3}
{cmd: sumstat(Risk ratio) ///}
{p_end}
{pmore3}
{cmd: xlab(0, 1, 2) /// }
{p_end}
{pmore3}
{cmd: xtick(0, 1, 2)  /// }
{p_end}
{pmore3}
{cmd: logscale smooth  gof ///} 
{p_end}
{pmore3}
{cmd: rcols(cases_tb population) /// }
{p_end}
{pmore3}
{cmd: astext(80) /// }
{p_end}
{pmore3}
{cmd: texts(1.5)}  
{p_end}

{pmore2} 
{it:({stata "metapreg_examples metapreg_example_two_two_four":click to run})}

{synoptline}

{pmore2}
{cmd : 2.2.5  BCG Vaccination - Continous covariate}

{pmore2}
We investigate whether altitude has an effect on the vaccination by including {cmd:alt} as a continous covariate.

{pmore2}
{stata `"use "http://fmwww.bc.edu/repec/bocode/b/bcg.dta""':. use "http://fmwww.bc.edu/repec/bocode/b/bcg.dta"}
{p_end}

{pmore2}
{cmd: .metapreg cases_tb population lat,  /// }
{p_end}
{pmore3}
{cmd: studyid(study) model(mixed, intmethod(mv)) ///}
{p_end}
{pmore3}
{cmd: sortby(lat) by(bcg)  ///}
{p_end}
{pmore3}
{cmd: sumstat(Proportion) ///}
{p_end}
{pmore3}
{cmd: xlab(0, 0.05, 0.15) /// }
{p_end}
{pmore3}
{cmd: xtick(0, 0.05, 0.15)  /// }
{p_end}
{pmore3}
{cmd: rcols(cases_tb population) /// }
{p_end}
{pmore3}
{cmd: astext(80) /// }
{p_end}
{pmore3}
{cmd: texts(1.5) smooth gof}
{p_end}

{pmore2} 
{it:({stata "metapreg_examples metapreg_example_two_two_five":click to run})}

{synoptline}
{pmore2}
{cmd :2.2.6 BCG Vaccination - Interaction between covariates}

{pmore2}
With {help metareg}, {help metapreg##Sharp1998:Sharp (1998)} investigaged the effect of latitude on BCG vaccination. 
The analysis suggested that BCG vaccination was more effective at higher absolute latitude.

{pmore2}
We now fit a logistic regression model with {cmd:bcg}, a categorical variable for the arm and {cmd:lat}, a continous variable with absolute latitude. 

{pmore2}
Activated by the option {cmd:interaction}, an interaction term allows to assess whether the log OR for arm vary by absolute latitude. 

{pmore2}
The interaction term from {cmd:metapreg} and the coefficient for lat using {cmd:metareg} as was done by {help metapreg##Sharp1998:Sharp (1998)} are equivalent. 

{pmore2}
{stata `"use "http://fmwww.bc.edu/repec/bocode/b/bcg.dta""':. use "http://fmwww.bc.edu/repec/bocode/b/bcg.dta"}
{p_end}

{pmore2}
{cmd:. metapreg cases_tb population bcg lat,  /// }
{p_end}
{pmore3}
{cmd:studyid(study) model(mixed, intmethod(mv)) ///}
{p_end}
{pmore3}
{cmd:sortby(lat) ///}
{p_end}
{pmore3}
{cmd:design(comparative, cov(commonslope))  ///}
{p_end}
{pmore3}
{cmd:outplot(rr) ///}
{p_end}
{pmore3}
{cmd:interaction ///}
{p_end}
{pmore3}
{cmd:xlab(0, 1, 2) ///} 
{p_end}
{pmore3}
{cmd:xtick(0, 1, 2)  /// }
{p_end}
{pmore3}
{cmd:rcols(cases_tb population) ///} 
{p_end}
{pmore3}
{cmd:astext(80) ///} 
{p_end}
{pmore3}
{cmd:texts(1.5) logscale smooth gof }  
{p_end}

{pmore2}
{it:({stata "metapreg_examples metapreg_example_two_two_six":click to run})}

{synoptline}

{pmore2}
{cmd : 2.2.7 Sparse data -  interaction between covariates}

{pmore2}
Using {help metan}, {help metapreg##Chaimani_etal2014:Chaimani et al. (2014)} informaly assessed the difference in treatment effect of haloperidol compared to placebo in treating schizophrenia.
{p_end}

{pmore2}
The analysis is more appropriately perfomed using {cmd:metapreg} by including {cmd:arm} and {cmd:missingdata} as covariates. 
{p_end}

{pmore2}
The {cmd:interaction} term allows to test whether the risk-ratios for arm differ between the group with and without missing data.
{p_end}

{pmore2}
{stata `"use "http://fmwww.bc.edu/repec/bocode/s/schizo.dta""':. use "http://fmwww.bc.edu/repec/bocode/s/schizo.dta"}
{p_end}

{pmore2}
{cmd:. sort firstauthor arm }
{p_end}

{pmore2}
{cmd:. metapreg response total arm missingdata,  ///}
{p_end}
{pmore3}
{cmd:studyid(firstauthor) ///}
{p_end}
{pmore3}
{cmd:sortby(year) ///}
{p_end}
{pmore3}
{cmd:design(comparative, cov(commonslope))  ///}
{p_end}
{pmore3}
{cmd:interaction ///}
{p_end}
{pmore3}
{cmd:xlab(0, 5, 15) ///}
{p_end}
{pmore3}
{cmd:xtick(0, 5, 15)  /// }
{p_end}
{pmore3}
{cmd:sumstat(Rel Ratio) ///}
{p_end}
{pmore3}
{cmd:lcols(response total year) /// }
{p_end}
{pmore3}
{cmd:astext(70) /// }
{p_end}
{pmore3}
{cmd:texts(1.5) logscale smooth gof}

{pmore2}		
{it:({stata "metapreg_examples metapreg_example_two_two_seven":click to run})}

{synoptline}
{pmore2}
{cmd : 2.3 matched Studies }

{synoptline}

{pmore2}
{cmd : 2.3.1 Comparison of two tests in reproducibility studies}

{pmore2}
We demonstrate the use of {cmd:mpair} option using data from reproducibility studies containing paired hrHPV test 
results in self-samples and clinician-collected samples.
The data in each study should be a from a 2x2 table as displayed below;

{p 24} {c |} Clinician sample {p_end}
{pmore2} 
Self sample {c |} Positive{space 5}Negative {c |} Total
{p_end}
{pmore2}
{c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -}{c -} {c -} {c -} {c -} {c -}
{p_end}
{p 16} 
Positive{c |} {space 3} pp {space 7}	pn {space 5 } {c |} pp + pn
{p_end}
{p 16} 
Negative{c |} {space 3} np {space 7}	nn {space 5} {c |}  np + nn
{p_end}
{pmore2}
{c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -}{c -} {c -} {c -} {c -} {c -}
{p_end}
{p 18}
Total {c |} pp + np {space 5} pn + nn  {space 4}{c |} pp + pn + np + nn
{p_end}

{pmore2}
The options {cmd:stratify by(type)} facilitate the estimation of the test positivity ratio for each {cmd:type}, but presented all results presented in a single plot.

{pmore2}
{stata `"use "https://github.com/VNyaga/Metapreg/blob/master/Build/repro.dta?raw=1""':. use "https://github.com/VNyaga/Metapreg/blob/master/Build/repro.dta?raw=1"}
{p_end}

{pmore2}
{cmd:. metapreg pp pn np nn,  ///}
{p_end}
{pmore3}
{cmd:{ul:design(mpair, cov(commonslope))}  ///}
{p_end}
{pmore3}
{cmd:studyid(paper) ///}
{p_end}
{pmore3}
{cmd:stratify by(type) ///}
{p_end}
{pmore3}
{cmd:xlab(0.5, 1, 2) ///}
{p_end}
{pmore3}
{cmd:sumstat(Positivity Ratio) ///}
{p_end}
{pmore3}
{cmd:lcols(test) ///}
{p_end}
{pmore3}
{cmd:boxopts(msize(0.1) mcolor(black)) pointopt(msymbol(none))///}
{p_end}
{pmore3}
{cmd:astext(50)  logscale  xline(1) smooth }
{p_end}

{pmore2}		
{it:({stata "metapreg_examples metapreg_example_two_three_one":click to run})}

{synoptline}

{pmore2}
{cmd : 2.3.2 Contrast-based network meta-analysis}

{pmore2}
We demonstrate the use of {cmd:mcbnetwork} option when matched data is available. The data should be a from a 2x2 table as displayed below;

{p 18} 
{c |} comparator
{p_end}
{pmore2} 
index {c |} Positive{space 5}Negative {c |} Total
{p_end}
{pmore2}
{c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -}
{p_end}
{p 10} 
Positive{c |} {space 3} a {space 7}	b {space 5 } {c |} a + b
{p_end}
{p 10} 
Negative{c |} {space 3} c {space 7}	d {space 5} {c |}  c + d
{p_end}
{pmore2}
{c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -} {c -}
{p_end}
{pmore2}
Total {c |} a + c {space 5} b + d  {space 4}{c |} a + b + c + d
{p_end}

{pmore2}
{stata `"use "http://fmwww.bc.edu/repec/bocode/m/matched.dta""':. use "http://fmwww.bc.edu/repec/bocode/m/matched.dta"}
{p_end}

{pmore2}
{cmd:. metapreg a b c d index comparator,  ///}
{p_end}
{pmore3}
{cmd:studyid(study) ///}
{p_end}
{pmore3}
{cmd:model(fixed)  ///}
{p_end}
{pmore3}
{cmd:design(mcbnetwork)  ///}
{p_end}
{pmore3}
{cmd:by(comparator) ///}
{p_end}
{pmore3}
{cmd:xlab(0.9, 1, 1.1) xtick(0.9, 1, 1.1) ///}
{p_end}
{pmore3}
{cmd:sumstat(Ratio) ///}
{p_end}
{pmore3}
{cmd:lcols(comparator index) ///}
{p_end}
{pmore3}
{cmd:astext(80) texts(1.2) logscale smooth }
{p_end}

{pmore2}		
{it:({stata "metapreg_examples metapreg_example_two_three_two":click to run})}


{marker example_three_one}{...}
{cmd : 3. New in version 5}
{synoptline}

{pmore}
{cmd : 3.1 Within- and between-study associations: the ecological fallacy}

{pmore}
The data are simulated, so the truth is known: 10 studies of 300 women, with study mean ages from 24 to 35 years 
and little spread of age within each study (SD 2 years). Within every study, the risk of preterm delivery 
{it:increases} with age: log odds +0.10 per year, an odds ratio of 1.65 per 5 years. But the studies of older women 
come from settings with a lower baseline risk: across studies, the log odds {it:decrease} by 0.20 per year of 
study mean age (odds ratio 0.37 per 5 years). The example fits three analyses of the same data and reports 
the odds ratio at ages 30 and 35 against age 25.{p_end}

{pmore2}
{cmd:. set seed 2026}{p_end}
{pmore2}
{cmd:. set obs 10}{p_end}
{pmore2}
{cmd:. gen study = "Study " + string(_n, "%02.0f")}{p_end}
{pmore2}
{cmd:. gen meanage = 24 + 1.2*(_n - 1)}{p_end}
{pmore2}
{cmd:. gen double base = -2.2 - 0.20*(meanage - 29) + rnormal(0, 0.25)}{p_end}
{pmore2}
{cmd:. expand 300}{p_end}
{pmore2}
{cmd:. gen age = round(meanage + rnormal(0, 2))}{p_end}
{pmore2}
{cmd:. gen ptd = runiform() < invlogit(base + 0.10*(age - meanage))}{p_end}

{pmore}
(a) {bf:Aggregate data}: only the number of events, the number of women and the mean age of each study. 
The meta-regression can only see the between-study association and concludes that older women are at 
{it:lower} risk: odds ratio 0.37 at age 30 and 0.14 at age 35 against age 25, the between-study truth, 
opposite to what happens to an individual woman:{p_end}

{pmore2}
{cmd:. preserve}{p_end}
{pmore2}
{cmd:. collapse (sum) ptd (count) n = ptd (mean) age, by(study)}{p_end}
{pmore2}
{cmd:. metapreg ptd n age, studyid(study) at(age = (25 30 35)) sumtable(or) nograph}{p_end}
{pmore2}
{cmd:. restore}{p_end}

{pmore}
(b) {bf:Individual data, age not split} ({opt nosplit}): one coefficient for age, a mixture of the within- and 
between-study associations. Its odds ratio is pulled down from the within-study value (1.63 at age 30; 1.84 
when split), and the between-study pattern it cannot explain is absorbed into the heterogeneity: the 
between-study variance is 1.09, against 0.07 when age is split. With a stronger between-study association, 
or fewer women per study, the undivided coefficient can be pulled to zero or change sign:{p_end}

{pmore2}
{cmd:. metapreg ptd age, studyid(study) ipd nosplit at(age = (25 30 35)) sumtable(or) nograph}{p_end}

{pmore}
(c) {bf:Individual data, age split} (the default): {cmd:agewithin} = 0.12 per year (odds ratio 1.84 at age 30 
against 25, 95% CI 1.39-2.43; truth 1.65) recovers the within-study association, and {cmd:agebetween} = -0.20 
per year (truth -0.20) shows the opposite between-study association. The difference between the two 
coefficients is the warning that an aggregate analysis, or an undivided covariate, would have misled:{p_end}

{pmore2}
{cmd:. metapreg ptd age, studyid(study) ipd at(age = (25 30 35)) sumtable(or) nograph progress}{p_end}

{pmore}
The split fit also prints the table {bf:Within- and between-study effects}, which puts the two associations side
by side as odds ratios per unit of the covariate (here per year), with the observed range of the study means and
a test of within = between:{p_end}

{pmore2}
{res:age: Within 1.13 (1.07-1.19) | Between 0.82 (0.77-0.87) per 1 unit, study range 23.91-34.72 | p < 0.001}{p_end}

{pmore}
Per 5 years these are 1.84 within (truth 1.65) and 0.37 between (truth 0.37). The p-value tests the contextual
effect, agebetween - agewithin = 0 ({help metapreg##Mundlak1978:Mundlak 1978}): here the two associations clearly
differ, so the aggregate analysis (a) and the undivided coefficient (b) answer a different question from the one
about an individual woman. Read the {bf:Between} column against the {bf:Study range}: it compares study populations
within that range of mean ages (11 years here) and is ecological, open to confounding by anything else that differs
between studies. A small p (within and between differ) is the signal to report the {bf:Within} estimate; a large p
does not prove that the two are equal, but it does not argue against the undivided analysis either.{p_end}

{pmore}
{it:({stata "metapreg_examples metapreg_example_three_one":click to run})}


{marker example_three_two}{...}
{synoptline}
{pmore}
{cmd : 3.2 Exact odds ratio: conditioned on the study or pooled}

{pmore}
{bf:(a) The choice does not matter.} In the three studies of {help metapreg##BENDER2018:Bender et al. (2018)} the risk in the control group goes 
from 4% to 14%, but every study has about two treated patients per control (1.8, 2.1 and 2.0). Each study therefore has the same weight in both
pooled arms, and adding up the arms does not distort the comparison.{p_end}

{pmore2}
{stata "use https://github.com/VNyaga/Metapreg/blob/master/Build/bender2018fig2.dta?raw=1, clear":. use https://github.com/VNyaga/Metapreg/blob/master/Build/bender2018fig2.dta?raw=1, clear}
{p_end}
{pmore2}
{cmd:. metapreg event total treatment, studyid(study) design(comparative) model(hexact) sumtable(or) nograph noitable}{p_end}
{pmore2}
{cmd:. metapreg event total treatment, studyid(study) design(comparative) model(hexact, pooled) sumtable(or) nograph noitable}{p_end}

{pmore2}
{res:Conditioned on the study: OR 3.31 (2.11-5.34)    Pooled: OR 3.32 (2.12-5.35)}{p_end}

{pmore}
{bf:(b) The choice matters.} {help metapreg##NW2007:Nissen and Wolski (2007)} compared the risk of myocardial infarction with rosiglitazone and with
control treatments in 42 trials. Both the risk and the allocation differ between the trials:{p_end}

{p2colset 13 34 36 2}{...}
{p2col:Trials}Rosiglitazone{space 12}Control{p_end}
{p2col:ADOPT}27/1456  (1.85%){space 9}41/2895 (1.42%){p_end}
{p2col:DREAM}15/2635  (0.57%){space 9} 9/2634 (0.34%){p_end}
{p2col:Other 40 trials}44/11465 (0.38%){space 9}22/6748 (0.33%){p_end}
{p2col:All, added up}86/15556 (0.55%){space 9}72/12277 (0.59%){p_end}
{p2colreset}{...}

{pmore2}
{stata "use https://github.com/VNyaga/Metapreg/blob/master/Build/nissen2007.dta?raw=1, clear":. use https://github.com/VNyaga/Metapreg/blob/master/Build/nissen2007.dta?raw=1, clear}
{p_end}
{pmore2}
{cmd:. metapreg event total treatment, studyid(study) design(comparative) model(hexact) sumtable(or) nograph noitable}{p_end}
{pmore2}
{cmd:. metapreg event total treatment, studyid(study) design(comparative) model(hexact, pooled) sumtable(or) nograph noitable}{p_end}

{pmore2}
{res:Conditioned on the study: OR 1.43 (1.02-2.01)    Pooled: OR 0.94 (0.68-1.31)}{p_end}

{pmore}
In each of the three rows the risk is higher with rosiglitazone, but in the total it is lower. ADOPT has by far the highest risk and two 
controls per treated patient, while most other trials have more treated patients than controls. ADOPT thus supplies 24% of all controls but 
only 9% of all patients on rosiglitazone, and raises the risk of the pooled control arm. This is Simpson's paradox, described for these data by 
{help metapreg##RS2008:Rucker and Schumacher (2008)}. Conditioning on the study compares the patients within each trial, and avoids it. 
Both versions assume one common odds ratio; the example illustrates the method and is not an assessment of the drug.{p_end}

{pmore}
{it:({stata "metapreg_examples metapreg_example_three_two":click to run})}


{marker results}{...}
{title:Stored results}

{pstd}
{cmd:metapreg} stores the following in {cmd:e()}:

{synoptset 24 tabbed}{...}
{p2col 5 15 19 2: Matrices}{p_end}
{synopt:{cmd:e(rawest)}}raw conditional summary estimates in the log-odds/log-log/complementary log-log scale depending on the link specified{p_end}
{synopt:{cmd:e(absout)}}conditional summary proportions{p_end}
{synopt:{cmd:e(exactabsout)}}Exact summary proportions{p_end}
{synopt:{cmd:e(rrout)}}conditional summary relative ratios when there categorical covariates{p_end}
{synopt:{cmd:e(rdout)}}conditional summary proportion differences when there categorical covariates{p_end}
{synopt:{cmd:e(orout)}}conditional summary odds ratios when there categorical covariates{p_end}
{synopt:{cmd:e(popabsout)}}population-averaged summary proportions{p_end}
{synopt:{cmd:e(poprrout)}}population-averaged summary relative ratios when there categorical covariates{p_end}
{synopt:{cmd:e(poplrrout)}}population-averaged summary log relative ratios when there categorical covariates{p_end}
{synopt:{cmd:e(poporout)}}population-averaged summary odds ratios when there categorical covariates{p_end}
{synopt:{cmd:e(poplorout)}}population-averaged summary log odds ratios when there categorical covariates{p_end}
{synopt:{cmd:e(poprdout)}}population-averaged summary proportion difference(s) when there categorical covariates{p_end}
{synopt:{cmd:e(covmat)}}Estimates of between-study variance components after a fitting a random-effects model{p_end}
{synopt:{cmd:e(hetout)}}between-study heterogeneity statistics after a fitting a random-effects model{p_end}
{synopt:{cmd:e(mctest)}}model compariston statistics after meta-regression{p_end}
{synopt:{cmd:e(nltest)}}hypothesis test statistics for equality of  relative ratio{p_end}
{synopt:{cmd:e(gof)}}goodness of fit information{p_end}
{synopt:{cmd:e(ic)}}information criteria: frequentist N (data rows), ll0, ll, df, AIC, BIC ({cmd:estat ic}); Bayesian DIC, log(ML), log(BF) ({cmd:bayesstats ic}){p_end}
{p2colreset}{...}

{pstd}
Available model {cmd:estimates}:

{synoptset 24 tabbed}{...}
{synopt:{cmd:metapreg_modest}}estimates from the fitted model{p_end}

{title:Author}
{pmore}
Victoria N. Nyaga ({it:Victoria.NyawiraNyaga@sciensano.be}) {p_end}
{pmore}
Belgian Cancer Center/Unit of Cancer Epidemiology, {p_end}
{pmore}
Sciensano,{p_end}
{pmore} 
Juliette Wytsmanstraat 14, {p_end}
{pmore}
B1050 Brussels, {p_end}
{pmore}
Belgium.{p_end}


{title:References}

{marker AC1998}{...}
{phang}
Agresti, A., and Coull, B. A. 1998. Approximate is better than 'exact'
for interval estimation of binomial proportions. {it:The American Statistician.}
52:119-126. 

{marker GH2007}{...}
{phang}
Gelman A., and Hill J. 2006. Simulation of probability models and statistical inferences. In: Data analysis using regression and multilevel/hierachical models.
Cambridge university press.


{marker GCSDVR2013}{...}
{phang}
Gelman A., Carlin J. B., Stern H. S., Dunson D. B., Vehtari A., and Rubin D. B. 2013. Generalized linear models. In: {it:Bayesian Data Analysis}, 3rd ed. Chapman and Hall/CRC.

{marker NA2024}{...}
{phang}
Nyaga V. N., and Arbyn M. 2024. Methods for meta-analysis and meta-regression of binomial data: concepts and tutorial with Stata command metapreg. {it:Archives of Public Health}. doi:10.1186/s13690-023-01215-y

{marker ZD2014}{...}
{phang}
Zhou, Y., and Dendukuri, N. 2014. Statistics for quantifying heterogeneity in univariate 
and bivariate meta-analyses of binary data: The case of meta-analyses of diagnostic accuracy.
{it:Statistics in Medicine} 33(16):2701-2717.

{marker BCD2001}{...}
{phang}
Brown, L. D., T. T. Cai, and A. DasGupta. 2001.  
Interval estimation for a binomial proportion. 
{it:Statistical Science} 16: 101-133.

{marker CP1934}{...}
{phang}
Clopper, C. J., and E. S. Pearson. 1934.  The
use of confidence or fiducial limits illustrated in the case of the binomial.  
{it:Biometrika} 26: 404-413.

{marker Hamza2008}{...}
{phang}
Hamza et al. 2008. The binomial distribution of meta-analysis was preferred to model within-study variability. 
{it:Journal of Clinical Epidemiology} 61: 41-51.

{marker HT2001}{...}
{phang}
Higgins, J. P. T., and S. G. Thompson.  2001. Presenting random-effects
meta-analyses: Where we are going wrong?  {it:9th International Cochrane
Colloquium, Lyon, France}.

{marker DL1986}{...}
{phang}
DerSimonian, R. and Laird, N. 1986. Meta-analysis in clinical trials. {it:Controlled Clinical Trials} 7(3):177-188. 

{marker Newcombe1998}{...}
{phang}
Newcombe, R. G. 1998. Two-sided confidence intervals for 
the single proportion: comparison of seven models. 
{it:Statistics in Medicine} 17: 857-872.

{marker Pavlou_etal2015}{...}
{phang}
Pavlou M. et. al. 2015.
A note on obtaining correct marginal predictions from a random intercepts model for binary outcomes.
{it:BMC Medical Research modelology} 15(1):1-6

{marker MA_etal2009}{...}
{phang}
Arbyn, M., et al. 2009. Triage of women with equivocal
or low-grade cervical cytology results.  A meta-analysis
of the HPV test positivity rate.
{it:Journal for Cellular and Molecular Medicine} 13(4):648-59.

{marker Ioanna_etal2009}{...}
{phang}
Tsoumpou, I., et al. 2009. p16INK4a immunostaining in 
cytological and histological specimens from the uterine 
cervix: a systematic review and meta-analysis. 
{it:Cancer Treatment Reviews} 35: 210-20.

{marker Sharp1998}{...}
{phang}
Stephen Sharp. 1998. sbe23. Meta-analysis regression. 
{it:Stata Technical Bulletin} 16-22.

{marker Berkey_etal1995}{...}
{phang}
Berkey, C., et al. 1995. A random-effects regression model for meta-analysis. 
{it:Statistics in Medicine} 14:395-411.

{marker Chaimani_etal2014}{...}
{phang}
Chaimani, A., Mavridis, D., & Salanti G. 2014. A hands-on practical tutorial on perfoming meta-analysis with Stata. 
{it:Evidence Based Mental Health} 17(4):111-116.

{marker koopman1984}{...}
{phang}
Koopman, P. 1984. Confidence Intervals for the Ratio of Two Binomial Proportions. 
{it:Biometrics} 40(2):513.

{marker NB2002}{...}
{phang}
Nam, J. & Blackwelder, W. 2002. Analysis of the ratio of marginal probabilities in a matched-pair setting. 
{it:Statistics in Medicine} 21(5):689-699.

{marker AHO2015}{...}
{phang}
Aho, K., & Bowyer, T. 2015. Confidence intervals for ratios of proportions: implications for selection ratios. {it:Methods in Ecology and Evolution} 6: 121-132.

{marker BAI1987}{...}
{phang}
Bailey, B.J.R. (1987) Confidence limits to the risk ratio. {it:Biometrics} 43(1): 201-205.

{marker KATZ1978}{...}
{phang}
Katz, D., Baptista, J., Azen, S. P., & Pike, M. C. (1978) Obtaining confidence intervals for the risk ratio in cohort studies. {it:Biometrics} 34: 469-474

{marker BENDER2018}{...}
{phang}
Bender, R., et al. (2018) Methods for evidence synthesis in the case of very few studies. {it:Res Syn Meth} 9:382-392

{marker HEMKENS2016}{...}
{phang}
Hemkens, L.G, et al. (2016) Colchicine for prevention of cardiovascular events. {it:Cochrane Database of Systematic Reviews} Issue 1. Art. No.: CD011047

{marker NW2007}{...}
{phang}
Nissen, S. E., and K. Wolski. 2007. Effect of rosiglitazone on the risk of myocardial infarction and death from cardiovascular causes. 
{it:New England Journal of Medicine} 356: 2457-2471.

{marker RS2008}{...}
{phang}
Rucker, G., and M. Schumacher. 2008. Simpson's paradox visualized: The example of the rosiglitazone meta-analysis. 
{it:BMC Medical Research Methodology} 8: 34.

{marker BP2003}{...}
{phang}
Begg, M. D., and M. K. Parides. 2003. Separation of individual-level and cluster-level covariate effects in 
regression analysis of correlated data. {it:Statistics in Medicine} 22: 2591-2602.

{marker Mundlak1978}{...}
{phang}
Mundlak, Y. 1978. On the pooling of time series and cross section data. {it:Econometrica} 46: 69-85.

{marker Hausman1978}{...}
{phang}
Hausman, J. A. 1978. Specification tests in econometrics. {it:Econometrica} 46: 1251-1271.

{marker BJ2015}{...}
{phang}
Bell, A., and K. Jones. 2015. Explaining fixed effects: Random effects modeling of time-series cross-sectional and 
panel data. {it:Political Science Research and Methods} 3: 133-153.

{marker Hua2017}{...}
{phang}
Hua, H., D. L. Burke, M. J. Crowther, J. Ensor, C. Tudur Smith, and R. D. Riley. 2017. One-stage individual participant 
data meta-analysis models: Estimation of treatment-covariate interactions must avoid ecological bias by separating out 
within-trial and across-trial information. {it:Statistics in Medicine} 36: 772-789.

{marker NK1998}{...}
{phang}
Neuhaus, J. M., and J. D. Kalbfleisch. 1998. Between- and within-cluster covariate effects in the analysis 
of clustered data. {it:Biometrics} 54: 638-645.

{marker Riley2020}{...}
{phang}
Riley, R. D., T. P. A. Debray, D. Fisher, M. Hattle, N. Marlin, J. Hoogland, F. Gueyffier, J. A. Staessen, 
J. Wang, K. G. M. Moons, J. B. Reitsma, and J. Ensor. 2020. Individual participant data meta-analysis to examine 
interactions between treatment effect and participant-level covariates: Statistical recommendations for 
conduct and planning. {it:Statistics in Medicine} 39: 2115-2137.
