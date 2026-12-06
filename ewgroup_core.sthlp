{smcl}
{* *! version 0.3.0 06dec2026}{...}
{vieweralsosee "ewgroup" "help ewgroup"}{...}
{viewerjumpto "Syntax" "ewgroup_core##syntax"}{...}
{viewerjumpto "Description" "ewgroup_core##description"}{...}
{viewerjumpto "Options" "ewgroup_core##options"}{...}
{viewerjumpto "Examples" "ewgroup_core##examples"}{...}
{viewerjumpto "Stored results" "ewgroup_core##results"}{...}
{title:Title}

{p2colset 5 21 23 2}{...}
{p2col:{cmd:ewgroup_core} {hline 2}}Pool cell-level estimates, with results in r(){p_end}
{p2colreset}{...}


{marker syntax}{...}
{title:Syntax}

{p 8 21 2}
{cmd:ewgroup_core} {it:estvars} {ifin}{cmd:,}
{c -(}{opt se(varname)} | {opt var:iance(varname)} | {opt sig:ma(varlist)}{c )-}
[{it:options}]

{pstd}
The options are those of {help ewgroup} for estimates: {opt gamma()},
{opt gammagrid()}, {opt factor()}, {opt sigma2()}, {opt generate()},
{opt prefix()}, {opt tildeprefix()}, {opt weightsprefix()},
{opt returnweights}, {opt nomatrices} and {opt replace}.


{marker description}{...}
{title:Description}

{pstd}
{cmd:ewgroup_core} computes the same estimator as
{cmd:ewgroup} {it:estvars}{cmd:, se()} (or {cmd:variance()} or {cmd:sigma()}),
but stores its results in {cmd:r()} and does not change {cmd:e()}. It is kept
for programs written for earlier versions of the package; for new work,
{help ewgroup} is usually more convenient. Each observation is a cell.


{marker options}{...}
{title:Options}

{pstd}
See {help ewgroup##options:ewgroup}. As there, {cmd:gamma(sure)} is the
default, and {cmd:sigma2()} defaults to 1. {it:lambda_max}, which
determines {cmd:gamma(rule)}, the default {cmd:gammagrid()} and the bound
1/{it:lambda_max} on {cmd:gamma(}{it:#}{cmd:)}, is the largest eigenvalue of
S_j = V_j/sigma2 over all cells, where V_j is the covariance matrix of cell
{it:j}'s estimates. With the default {cmd:sigma2(1)}, S_j is the covariance
matrix itself.


{marker examples}{...}
{title:Examples}

{phang2}{cmd:. ewgroup_core beta_hat, se(se_hat) generate(theta)}{p_end}
{phang2}{cmd:. display r(alpha)}{p_end}

{phang2}{cmd:. ewgroup_core b1 b2, sigma(v11 v12 v21 v22) gamma(rule) prefix(theta_)}{p_end}

{phang2}{cmd:. ewgroup_core beta_hat, variance(v) returnweights}{p_end}
{phang2}{cmd:. matrix list r(weights)}{p_end}


{marker results}{...}
{title:Stored results}

{pstd}
{cmd:ewgroup_core} stores the following in {cmd:r()}:

{synoptset 24 tabbed}{...}
{p2col 5 24 28 2: Scalars}{p_end}
{synopt:{cmd:r(J)}}number of cells{p_end}
{synopt:{cmd:r(d)}}number of coefficients per cell{p_end}
{synopt:{cmd:r(gamma)}}gamma used{p_end}
{synopt:{cmd:r(alpha)}}weight on the pooled estimates{p_end}
{synopt:{cmd:r(alpha_unconstrained)}}SURE minimizer before restricting it to [0, 1]{p_end}
{synopt:{cmd:r(risk_ratio)}}estimated risk relative to the cell-by-cell estimates{p_end}
{synopt:{cmd:r(sigma2)}}scale parameter{p_end}
{synopt:{cmd:r(factor)}}multiplier, with {cmd:gamma(rule)} only{p_end}
{synopt:{cmd:r(sure_A)}}coefficient A in SURE = alpha^2 A + 2 alpha D + constant{p_end}
{synopt:{cmd:r(sure_D)}}coefficient D in the same expression{p_end}
{synopt:{cmd:r(max_lambda)}}{it:lambda_max}, the largest eigenvalue of S_j = V_j/sigma2 over cells{p_end}

{p2col 5 24 28 2: Macros}{p_end}
{synopt:{cmd:r(gamma_method)}}{cmd:sure}, {cmd:sure_min}, {cmd:rule} or {cmd:fixed}{p_end}
{synopt:{cmd:r(coefnames)}}names of {it:estvars}{p_end}

{p2col 5 24 28 2: Matrices}{p_end}
{synopt:{cmd:r(theta)}}final estimates{p_end}
{synopt:{cmd:r(tilde)}}pooled estimates before blending{p_end}
{synopt:{cmd:r(derivative_trace)}}per-cell terms SURE uses to correct for overfitting{p_end}
{synopt:{cmd:r(sure_path)}}one row per grid value with gamma, alpha, the risk ratio, and se_diff, the standard error of its difference from the smallest risk ratio (missing with {cmd:gamma(sure_min)}); only when gamma is chosen by SURE{p_end}
{synopt:{cmd:r(weights)}}pooling weights, with {cmd:returnweights}{p_end}

{pstd}
{cmd:r(theta)}, {cmd:r(tilde)} and {cmd:r(derivative_trace)} are not stored
with {cmd:nomatrices}.


{title:Authors}

{pstd}
Manu Navjeevan, Denis Chetverikov, and Andrei Voronin.{p_end}
