{smcl}
{* *! version 0.3.0 06dec2026}{...}
{vieweralsosee "ewgroup_core" "help ewgroup_core"}{...}
{vieweralsosee "regress" "help regress"}{...}
{viewerjumpto "Syntax" "ewgroup##syntax"}{...}
{viewerjumpto "Description" "ewgroup##description"}{...}
{viewerjumpto "Options" "ewgroup##options"}{...}
{viewerjumpto "Remarks" "ewgroup##remarks"}{...}
{viewerjumpto "Examples" "ewgroup##examples"}{...}
{viewerjumpto "Stored results" "ewgroup##results"}{...}
{viewerjumpto "Reference" "ewgroup##reference"}{...}
{title:Title}

{p2colset 5 16 18 2}{...}
{p2col:{cmd:ewgroup} {hline 2}}Pool noisy cell-level estimates toward similar cells{p_end}
{p2colreset}{...}


{marker syntax}{...}
{title:Syntax}

{pstd}
Estimates with standard errors or covariances, one observation per cell

{p 8 16 2}
{cmd:ewgroup} {it:estvars} {ifin}{cmd:,}
{c -(}{opt se(varname)} | {opt var:iance(varname)} | {opt sig:ma(varlist)}{c )-}
[{it:options}]

{pstd}
Raw data, one regression per cell

{p 8 16 2}
{cmd:ewgroup} {depvar} [{indepvars}] {ifin}{cmd:,}
{opt group(varname)}
[{opt nocon:stant} {it:options}]

{pstd}
Redisplay the last results

{p 8 16 2}
{cmd:ewgroup}

{synoptset 24 tabbed}{...}
{synopthdr}
{synoptline}
{syntab:Input}
{synopt:{opt group(varname)}}variable that defines the cells (raw data){p_end}
{synopt:{opt se(varname)}}standard error of a single estimate per cell{p_end}
{synopt:{opt var:iance(varname)}}variance of a single estimate per cell{p_end}
{synopt:{opt sig:ma(varlist)}}covariance entries for several estimates per cell{p_end}
{synopt:{opt nocon:stant}}omit the constant from the cell regressions{p_end}

{syntab:Tuning}
{synopt:{opt gamma(method|#)}}how to set gamma; default is {cmd:gamma(sure)}{p_end}
{synopt:{opt gammagrid(numlist)}}candidate values when gamma is chosen by SURE{p_end}
{synopt:{opt factor(#)}}multiplier for {cmd:gamma(rule)}; default is 0.2{p_end}
{synopt:{opt sigma2(#)}}scale of the covariances; rarely needed{p_end}

{syntab:Output}
{synopt:{opth gen:erate(newvar)}}store the final estimate (one coefficient){p_end}
{synopt:{opt pref:ix(stub)}}store the final estimates as {it:stub}1, {it:stub}2, ...{p_end}
{synopt:{opt tildep:refix(stub)}}store the pooled estimates before blending{p_end}
{synopt:{opt weightsp:refix(stub)}}store the J x J weights as variables (estimates only){p_end}
{synopt:{opt returnw:eights}}store the weights in {cmd:e(weights)} (estimates only){p_end}
{synopt:{opt nomatr:ices}}do not store cell-level matrices in {cmd:e()}{p_end}
{synopt:{opt replace}}overwrite existing output variables{p_end}
{synoptline}
{p 4 6 2}
Specify {cmd:group()} for raw data, or exactly one of {cmd:se()},
{cmd:variance()} and {cmd:sigma()} for estimates.{p_end}


{marker description}{...}
{title:Description}

{pstd}
Many applied problems produce one noisy estimate for each of many cells:
teachers, schools, regions, or values of a discrete covariate. When some cells
share the same underlying value but you do not know which ones, {cmd:ewgroup}
improves on the cell-by-cell estimates by pooling each cell with the cells
whose estimates look similar. Stein's unbiased risk estimate (SURE) decides how
far to move from the original estimates, so the estimates move only as far as
that is expected to lower the mean squared error.

{pstd}
With {cmd:se()}, {cmd:variance()} or {cmd:sigma()}, each observation is a cell
and {it:estvars} hold that cell's estimates. With {cmd:group()}, {cmd:ewgroup}
first regresses {depvar} on {indepvars} and a constant separately within each
cell, computes heteroskedasticity-robust (HC0) covariance matrices, and then
pools the cell-level coefficients. With no {indepvars} the cell estimates are
cell means.

{pstd}
The method treats the cell estimates as independent across cells and
approximately normal, with the covariance you supply (with {cmd:group()}, the HC0
covariance that {cmd:ewgroup} computes). Estimates that share
data are correlated across cells; examples are fixed effects from one
regression (measured against a common base category or with common controls)
and estimates whose clustered standard errors span cells. Neither the pooling
nor SURE accounts for such correlation.

{pstd}
{cmd:ewgroup} typed without arguments redisplays the last {cmd:ewgroup}
results. Options cannot be given when redisplaying.

{pstd}
{help ewgroup_core} computes the same estimator from cell-level estimates and
leaves its results in {cmd:r()} instead of {cmd:e()}.


{marker options}{...}
{title:Options}

{dlgtab:Input}

{phang}
{opt group(varname)} specifies the cells for raw data. Numeric and string
variables are allowed. Cells are fitted separately, so their estimates are
independent when the observations are independent across cells. Every cell
needs more observations than coefficients, and the regressors must not be
collinear within any cell. A regressor counts as collinear when, with every
regressor scaled to unit length, the part of it not explained by the
regressors before it (the constant first, then {indepvars} in order) is
shorter than 1e-7. The R version uses the same test.

{phang}
{opt se(varname)} and {opt variance(varname)} give the standard error or the
variance of a single estimate per cell.

{phang}
{opt sigma(varlist)} gives the covariance matrix of each cell's estimates when
there are {it:d} > 1 of them. Supply either {it:d} variables holding the
variances (for diagonal matrices) or {it:d}*{it:d} variables holding the full
matrix row by row. For {it:d} = 2, the full matrix is
{cmd:sigma(s11 s12 s21 s22)}. Each matrix must be symmetric and positive
semidefinite.

{pstd}
Observations with a missing estimate, standard error or covariance entry are
excluded; see {cmd:e(sample)}.

{phang}
{opt noconstant} omits the constant from the cell regressions. It is allowed
only with {cmd:group()} and at least one regressor.

{dlgtab:Tuning}

{phang}
{opt gamma(method|#)} sets the tuning parameter gamma, which controls how
local the pooling is: larger values compare cells more strictly, so each cell
is pooled only with cells whose estimates are very close.

{phang2}
{cmd:gamma(sure)}, the default, computes SURE at each value in
{cmd:gammagrid()}, choosing the blending weight alpha anew at each value. Of
the values whose estimated risk is within one standard error of the minimum,
it keeps the smallest, which pools most widely. See
{it:{help ewgroup##choosing:Choosing gamma}} below.

{phang2}
{cmd:gamma(sure_min)} keeps the value with the smallest estimated risk.

{phang2}
{cmd:gamma(rule)} uses the rule of thumb in the paper,
{cmd:factor()}/({it:d} x {it:lambda_max}). Here {it:lambda_max} is the largest
eigenvalue of S_j = V_j/sigma2 over all cells, where V_j is the covariance
matrix of cell {it:j}'s estimates. For estimates with the default
{cmd:sigma2(1)}, S_j is the covariance matrix itself; for raw data, it is the
HC0 covariance matrix divided by sigma2, whose default is {it:J}/{it:N}.

{phang2}
{cmd:gamma(}{it:#}{cmd:)} uses the value given. It must be below
1/{it:lambda_max}.

{phang}
{opt gammagrid(numlist)} lists the values of gamma tried by {cmd:gamma(sure)}
and {cmd:gamma(sure_min)}. The default is 20 values evenly spaced on the log
scale from 0.005/{it:lambda_max} to 0.9/{it:lambda_max}. Each value must be
below 1/{it:lambda_max}; the values are sorted and duplicates dropped.

{phang}
{opt factor(#)} sets the multiplier in {cmd:gamma(rule)}. It must be less
than {it:d}, the number of coefficients per cell. Specifying {cmd:factor()}
without {cmd:gamma()} implies {cmd:gamma(rule)}.

{phang}
{opt sigma2(#)} sets the scale sigma2 in V_j = sigma2 x S_j, where V_j is
the covariance matrix of cell {it:j}'s estimates. With {cmd:sigma()}, S_j is
the supplied matrix. With {cmd:se()}, {cmd:variance()} or raw data, V_j is
the supplied variance or the HC0 covariance matrix, and S_j = V_j/sigma2. The
default is 1 for estimates and
{it:J}/{it:N} for raw data, as in the paper. With {cmd:se()}, {cmd:variance()}
or raw data, the choice changes the results only through a numeric
{cmd:gamma()} or the values in {cmd:gammagrid()}. With {cmd:sigma()}, it
multiplies the supplied matrices and so changes the results; leave it at 1
when they are the covariance matrices themselves.

{dlgtab:Output}

{phang}
{opth generate(newvar)} stores the final estimate when there is one
coefficient per cell. With raw data the value is repeated for every
observation in the cell.

{phang}
{opt prefix(stub)} stores the final estimates as {it:stub}{cmd:1},
{it:stub}{cmd:2}, ..., in the order of {it:estvars}, or in the order of
{indepvars} followed by the constant for raw data.

{phang}
{opt tildeprefix(stub)} stores the pooled estimates before they are blended
with the original estimates.

{phang}
{opt weightsprefix(stub)} stores the pooling weights as {it:J} new variables:
{it:stub}{it:k} in the row for cell {it:j} is the weight cell {it:j} puts on
cell {it:k}. {opt returnweights} stores the same weights in {cmd:e(weights)}.
Both need memory proportional to {it:J}^2 and are available only for
estimates.

{phang}
{opt nomatrices} skips the {it:J}-row matrices in {cmd:e()}, which is useful
when {it:J} is large. It requires {cmd:generate()} or {cmd:prefix()} and
cannot be combined with {cmd:returnweights}.

{phang}
{opt replace} allows existing numeric variables to be overwritten. Values
outside the estimation sample are left unchanged.


{marker remarks}{...}
{title:Remarks}

{pstd}
Remarks are presented under the following headings:

{phang2}{help ewgroup##method:The estimator}{p_end}
{phang2}{help ewgroup##several:Several coefficients per cell}{p_end}
{phang2}{help ewgroup##choosing:Choosing gamma}{p_end}
{phang2}{help ewgroup##output:Reading the output}{p_end}
{phang2}{help ewgroup##large:Large problems}{p_end}

{marker method}{...}
{title:The estimator}

{pstd}
Let b_j be the estimate for cell {it:j}, with covariance V_j = sigma2 x S_j.
The pooled estimate for cell {it:j} is a bias-corrected weighted average of
all cells' estimates. The weight on cell {it:k} is proportional to

{p 12 12 2}
exp{c -(}-(b_j - b_k)' W_k (b_j - b_k) / 2{c )-},
{space 2}W_k = gamma (I - gamma S_k)^(-1) / sigma2,

{pstd}
so cells whose estimates are close to b_j get large weights. A cell whose
noise happens to bring its estimate close to b_j gets extra weight, so the
plain weighted average is biased toward b_j; the pooled estimate removes this
bias (see the paper). The final estimate is

{p 12 12 2}
theta_j = alpha x pooled_j + (1 - alpha) x b_j,

{pstd}
where alpha in [0, 1] minimizes SURE, an unbiased estimate of the total mean
squared error. As gamma goes to zero, every cell is pulled toward the overall
mean.

{marker several}{...}
{title:Several coefficients per cell}

{pstd}
With several coefficients per cell, the distance between two cells adds up
the differences in all coefficients, so the results depend on the units of
the coefficients: rescaling one of them (for example, by measuring a regressor
in different units) changes every final estimate, alpha and the risk
ratio. Put the coefficients on comparable scales, for example by dividing
each regressor by its standard deviation, before pooling.

{marker choosing}{...}
{title:Choosing gamma}

{pstd}
By default, gamma is chosen by SURE with a one-standard-error rule: among the
grid values whose estimated risk is within one standard error of the smallest,
the smallest gamma (the widest pooling) is used. The standard error treats
the cells' contributions to SURE as independent. The rule guards against
picking a value whose estimated risk is low only by chance.
{cmd:gamma(sure_min)} uses the minimizer itself.

{pstd}
In simulations based on the paper's designs (run by the authors and not
reported in the paper; the code is in the R version's source repository),
with 80 or more cells this choice was never worse on average than the
cell-by-cell estimates, close to the rule of thumb where that rule works
well, and much better where it does not, for example with well-separated
groups and few observations per cell. With 40 or fewer cells the choice is
noisy: in designs without groups the final estimates were up to 5 percent
worse than the cell-by-cell estimates, and {cmd:gamma(rule)} was often
better. The output adds a note when there are 40 or fewer cells.

{pstd}
The theory in the paper, however, treats gamma as fixed in advance. Choosing
it from the data is a natural extension, but the formal results do not yet
cover it. If you need the setting covered by the theory, specify
{cmd:gamma(rule)} or a number chosen before looking at the data.

{pstd}
The reported risk ratio is itself an estimate. It is evaluated at the alpha
that minimizes it and, when gamma is chosen by SURE, at a gamma chosen from
the same estimates, so it tends to be optimistic. The gap
is small with {cmd:gamma(rule)} or {cmd:gamma(}{it:#}{cmd:)} unless there are
few cells. It is larger when gamma is chosen by SURE, often by a lot when
there are few cells. Because SURE is noisy, the ratio can even be negative.

{pstd}
{cmd:e(sure_path)} holds, for each grid value, gamma, alpha, the estimated
risk ratio, and the standard error of its difference from the smallest risk
ratio (missing with {cmd:gamma(sure_min)}).

{pstd}
{cmd:ewgroup} does not compute standard errors for the final estimates, and
the standard errors of the original estimates do not apply to them.

{pstd}
Versions before 0.3.0 used {cmd:gamma(rule)} by default; specify it to
reproduce their results.

{marker output}{...}
{title:Reading the output}

{pstd}
The header reports gamma, alpha and the estimated risk ratio. alpha near 0
means pooling is not expected to help; near 1 means the pooled estimates are
trusted almost fully. A large alpha is not by itself evidence of groups: when
the true values are close together relative to the noise, pooling toward the
overall mean helps even without groups. The risk ratio is SURE's estimate of
the mean squared error of the final estimates divided by that of the
cell-by-cell estimates; values below 1 mean pooling is expected to help. The
ratio is itself an estimate; see {help ewgroup##choosing:Choosing gamma}.

{marker large}{...}
{title:Large problems}

{pstd}
Every cell is compared with every other cell, so computing time grows with
the square of the number of cells, and {cmd:gamma(sure)} repeats the
calculation at each grid value (plus up to two more fits). Memory grows only
linearly unless you request the weights. For tens of thousands of cells,
specify {cmd:nomatrices} together with {cmd:generate()} or {cmd:prefix()},
and consider {cmd:gamma(rule)} or a shorter {cmd:gammagrid()}.


{marker examples}{...}
{title:Examples}

{pstd}A complete example that simulates data is in {cmd:ewgroup_example.do}.
Type {cmd:net get ewgroup}, with the {cmd:from()} location you used for
{cmd:net install}, to copy it to the current directory, then
{cmd:do ewgroup_example.do}.{p_end}

{pstd}Estimates with standard errors{p_end}
{phang2}{cmd:. ewgroup beta_hat, se(se_hat) generate(theta)}{p_end}
{phang2}{cmd:. list beta_hat theta}{p_end}

{pstd}Cell means from raw data{p_end}
{phang2}{cmd:. ewgroup score, group(school) generate(theta)}{p_end}

{pstd}A slope and a constant for each school{p_end}
{phang2}{cmd:. ewgroup score treated, group(school) prefix(b_)}{p_end}
{phang2}{cmd:. matrix list e(theta)}{p_end}

{pstd}Two estimates per cell with full covariance matrices{p_end}
{phang2}{cmd:. ewgroup b1 b2, sigma(v11 v12 v21 v22) prefix(theta_)}{p_end}

{pstd}The fixed rule of thumb, and the SURE path{p_end}
{phang2}{cmd:. ewgroup beta_hat, se(se_hat) gamma(rule) generate(theta_rule)}{p_end}
{phang2}{cmd:. ewgroup beta_hat, se(se_hat) generate(theta) replace}{p_end}
{phang2}{cmd:. matrix list e(sure_path)}{p_end}


{marker results}{...}
{title:Stored results}

{pstd}
{cmd:ewgroup} stores the following in {cmd:e()}:

{synoptset 24 tabbed}{...}
{p2col 5 24 28 2: Scalars}{p_end}
{synopt:{cmd:e(N)}}number of observations{p_end}
{synopt:{cmd:e(J)}}number of cells{p_end}
{synopt:{cmd:e(d)}}number of coefficients per cell{p_end}
{synopt:{cmd:e(gamma)}}gamma used{p_end}
{synopt:{cmd:e(alpha)}}weight on the pooled estimates{p_end}
{synopt:{cmd:e(alpha_unconstrained)}}SURE minimizer before restricting it to [0, 1]{p_end}
{synopt:{cmd:e(risk_ratio)}}estimated risk relative to the cell-by-cell estimates{p_end}
{synopt:{cmd:e(sigma2)}}scale parameter{p_end}
{synopt:{cmd:e(factor)}}multiplier, with {cmd:gamma(rule)} only{p_end}
{synopt:{cmd:e(sure_A)}}coefficient A in SURE = alpha^2 A + 2 alpha D + constant{p_end}
{synopt:{cmd:e(sure_D)}}coefficient D in the same expression{p_end}
{synopt:{cmd:e(max_lambda)}}{it:lambda_max}, the largest eigenvalue of S_j = V_j/sigma2 over cells{p_end}

{p2col 5 24 28 2: Macros}{p_end}
{synopt:{cmd:e(cmd)}}{cmd:ewgroup}{p_end}
{synopt:{cmd:e(cmdline)}}command as typed{p_end}
{synopt:{cmd:e(noconstant)}}{cmd:noconstant}, if specified{p_end}
{synopt:{cmd:e(nomatrices)}}{cmd:nomatrices}, if specified{p_end}
{synopt:{cmd:e(mode)}}{cmd:summary} or {cmd:raw}{p_end}
{synopt:{cmd:e(gamma_method)}}{cmd:sure}, {cmd:sure_min}, {cmd:rule} or {cmd:fixed}{p_end}
{synopt:{cmd:e(coefnames)}}names of the coefficients{p_end}
{synopt:{cmd:e(depvar)}}dependent variable (raw data){p_end}
{synopt:{cmd:e(xvars)}}regressors (raw data){p_end}
{synopt:{cmd:e(group)}}cell variable (raw data){p_end}

{p2col 5 24 28 2: Matrices}{p_end}
{synopt:{cmd:e(theta)}}final estimates, one row per cell{p_end}
{synopt:{cmd:e(beta_hat)}}cell-by-cell estimates{p_end}
{synopt:{cmd:e(tilde)}}pooled estimates before blending{p_end}
{synopt:{cmd:e(cells)}}cell identifiers (raw data) or observation numbers{p_end}
{synopt:{cmd:e(ncell)}}observations per cell{p_end}
{synopt:{cmd:e(derivative_trace)}}per-cell terms SURE uses to correct for overfitting{p_end}
{synopt:{cmd:e(sure_path)}}one row per grid value with gamma, alpha, the risk ratio, and se_diff, the standard error of its difference from the smallest risk ratio (missing with {cmd:gamma(sure_min)}); only when gamma is chosen by SURE{p_end}
{synopt:{cmd:e(weights)}}pooling weights, with {cmd:returnweights}{p_end}

{p2col 5 24 28 2: Functions}{p_end}
{synopt:{cmd:e(sample)}}marks estimation sample{p_end}

{pstd}
{cmd:ewgroup} does not post {cmd:e(b)} or {cmd:e(V)}, so commands such as
{cmd:test} and {cmd:lincom} do not apply. The cell-level matrices are not
stored with {cmd:nomatrices}. Rows follow the
order of the observations for estimates and the sorted cell values for raw
data. String cell variables are numbered in sorted order.


{marker reference}{...}
{title:Reference}

{phang}
Chetverikov, D., M. Navjeevan, and A. Voronin. 2026. An adaptive
grouped-heterogeneity estimator for cross-sectional data. Working paper.


{title:Authors}

{pstd}
Manu Navjeevan, Denis Chetverikov, and Andrei Voronin.{p_end}
{pstd}
An R version is available at {browse "https://github.com/mnavjeev/ewgroup"}.{p_end}
