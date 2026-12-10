{smcl}
{* *! version 1.0.0 09Dec2026}{...}
{vieweralsosee "metapreg" "help metapreg"}{...}
{title:Title}

{p2colset 5 18 20 2}{...}
{p2col :{cmd:armcentre} {hline 2}}Centre an arm-specific covariate within the arm in which it varies{p_end}
{p2colreset}{...}

{title:Syntax}

{p 8 16 2}
{cmd:armcentre} {varname} {ifin}{cmd:,} {opt arm(varname)} {opt gen:erate(newvar)} [{opt at(#)} {opt replace}]{p_end}

{title:Description}

{pstd}
In a two-arm comparison a covariate can be {it:arm-specific}: it takes one value in one arm and varies in the other,
for example the depth of the cone in women treated by conisation (0 for every untreated woman), or the dose in the
treated arm of a dose-ranging trial. If such a covariate enters a model with the arm indicator, the arm effect is the
effect {it:at the constant value} (cone depth 0) in the arm in which the covariate varies, a value that may not exist
there. {cmd:armcentre} centres the covariate in that arm, so that the arm effect becomes the effect at the arm's mean
(or at a chosen value).{p_end}

{pstd}
{cmd:armcentre} finds the arm in which {varname} is constant and the arm in which it varies, and generates{p_end}

{p 12 12 2}
{it:newvar} = {varname} {hline 1} {it:c} in the arm in which {varname} varies{break}
{it:newvar} = 0 in the arm in which {varname} is constant{p_end}

{pstd}
with {it:c} the mean of {varname} in that arm (every row counts once) or {opt at(#)}. Use {it:newvar} in place of
{varname} in the model. The fit is the same (same likelihood, the same slope of the covariate); only the meaning of the
arm effect changes. To report the arm effect at several values, run {cmd:armcentre} with {opt at()} once per value
and refit.{p_end}

{pstd}
{cmd:metapreg} warns when a covariate of a comparative analysis is arm-specific; see {help metapreg}.{p_end}

{title:Options}

{phang}
{opt arm(varname)} the two-level arm variable (numeric, labelled or string). Required.{p_end}

{phang}
{opt generate(newvar)} the centred variable. Required.{p_end}

{phang}
{opt at(#)} centres at {it:#} instead of the mean; a value outside the observed range in that arm gives a NOTE
(extrapolation).{p_end}

{phang}
{opt replace} allows {it:newvar} to exist already.{p_end}

{title:Remarks}

{pstd}
With individual participant data the mean is over individuals; with aggregate data (one row per study arm) it is over
the rows, that is the arms. For data in which the covariate also has missing values, {it:newvar} is missing where
{varname} is missing.{p_end}

{pstd}
With {cmd:metapreg, ipd}, an arm-specific covariate that varies within studies is split into within- and between-study
parts like any other covariate (see {help metapreg##ipd:IPD}); because the constant arm also enters the study means,
the within part then partly compares the two arms. {opt split()} lets you leave the covariate undivided.{p_end}

{pstd}
In {cmd:metapreg}, {opt at(newvar = ...)} sets {it:newvar} in both arms; read the arm effect at the centring value
from the rows of the arm comparison instead.{p_end}

{title:Example}

{phang2}{cmd:. use ptd, clear}{p_end}
{phang2}{cmd:. armcentre conedepth, arm(treat) generate(cdepth)}{p_end}
{phang2}{cmd:. metapreg ptd i.treat c.cdepth, studyid(study) ipd design(comparative, cov(independent)) sumtable(rr)}{p_end}
{phang2}{cmd:. armcentre conedepth, arm(treat) generate(cdepth20) at(20)}{p_end}
{phang2}{cmd:. metapreg ptd i.treat c.cdepth20, studyid(study) ipd design(comparative, cov(independent)) sumtable(rr)}{p_end}

{title:Stored results}

{pstd}
{cmd:armcentre} stores in {cmd:r()}: {cmd:r(at)} the centring value, {cmd:r(mean)}, {cmd:r(min)}, {cmd:r(max)} of
{varname} in the varying arm, {cmd:r(constant)} its value in the other arm, and {cmd:r(arm)}, {cmd:r(varyarm)},
{cmd:r(constarm)}.{p_end}

{title:Author}

{pstd}Victoria N Nyaga, Sciensano{p_end}
