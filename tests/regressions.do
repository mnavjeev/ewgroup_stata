version 16.0
clear all
set more off
set type double
local testdir "."
capture confirm file "`testdir'/reference_cases.csv"
if (_rc) local testdir "tests"
confirm file "`testdir'/reference_cases.csv"
adopath ++ "`testdir'/.."

// Failed commands must leave the data alone. ewtest_mark records the number of
// variables, their names in order, and a checksum of the data; ewtest_unchanged
// checks all three against the record.
program define ewtest_mark
    version 16.0
    unab vars : _all
    global ewtest_k = c(k)
    global ewtest_vars "`vars'"
    quietly datasignature
    global ewtest_sig "`r(datasignature)'"
end

program define ewtest_unchanged
    version 16.0
    assert c(k) == $ewtest_k
    unab vars : _all
    assert "`vars'" == "$ewtest_vars"
    quietly datasignature
    assert "`r(datasignature)'" == "$ewtest_sig"
end

// Cross-language fixtures: compare scaled errors to allow different units.
// Each case stores the gamma used in R (the rule of thumb where the case sets
// none), and Stata is given that gamma as a number.
import delimited using "`testdir'/reference_cases.csv", clear
levelsof case, local(cases)
foreach case of local cases {
    preserve
    keep if case == "`case'"
    local d = d[1]
    local sig2 = sigma2[1]
    local gam = gamma[1]
    local bvars
    local svars
    forvalues k = 1/`d' {
        local bvars `bvars' b`k'
        forvalues ell = 1/`d' {
            local svars `svars' s`k'`ell'
        }
    }
    quietly ewgroup `bvars', sigma(`svars') sigma2(`sig2') gamma(`gam') ///
        prefix(got_) tildeprefix(pool_)
    assert abs(e(alpha) - alpha) < 1e-8
    assert abs(e(sure_A) - sure_a) <= 1e-8 * max(abs(sure_a), 1e-300)
    assert abs(e(sure_D) - sure_d) <= 1e-8 * max(abs(sure_d), 1e-300)
    forvalues k = 1/`d' {
        quietly summarize b`k', meanonly
        local scale = max(abs(r(min)), abs(r(max)), 1e-300)
        assert abs(got_`k' - theta`k') < 1e-8 * `scale'
        assert abs(pool_`k' - tilde`k') < 1e-8 * `scale'
    }
    matrix tr = e(derivative_trace)
    forvalues j = 1/`=_N' {
        assert abs(tr[`j',1] - derivative_trace[`j']) <= ///
            1e-8 * max(abs(derivative_trace[`j']), 1e-300)
    }
    assert e(sample) == 1
    restore
}

// sigma2() defaults to 1 with sigma(), as it does with se() and variance().
clear
input double(b1 b2 s11 s12 s21 s22)
-1.0  .2 1.0 .1 .1 1.3
 -.8  .1 1.1  0  0  .9
  .6 -.3  .8 .2 .2 1.4
  .7 -.4 1.2 .1 .1 1.0
end
quietly ewgroup b1 b2, sigma(s11 s12 s21 s22) gamma(.05) prefix(default_)
assert e(sigma2) == 1
quietly ewgroup b1 b2, sigma(s11 s12 s21 s22) sigma2(1) gamma(.05) prefix(one_)
assert default_1 == one_1 & default_2 == one_2
quietly ewgroup_core b1 b2, sigma(s11 s12 s21 s22) gamma(.05)
assert r(sigma2) == 1
quietly ewgroup b1 b2, sigma(s11 s12 s21 s22) prefix(sure_)
assert e(sigma2) == 1 & "`e(gamma_method)'" == "sure"

// Summary interface, ewgroup_core compatibility, sample, and nomatrices.
clear
input double(b se)
-1.1 .200
-.95 .235
.20 .212
.27 .245
1.30 .224
end
generate long rowid = _n
generate double original_se = se
quietly ewgroup_core b, se(se) generate(legacy)
scalar original_alpha = r(alpha)
scalar original_risk = r(risk_ratio)
assert "`r(gamma_method)'" == "sure"
assert missing(r(factor))
matrix core_path = r(sure_path)
quietly ewgroup b, se(se) generate(theta) returnweights
assert abs(theta - legacy) < 1e-12
assert abs(e(alpha) - original_alpha) < 1e-12
assert abs(e(risk_ratio) - original_risk) < 1e-12
assert e(N) == 5 & e(J) == 5 & e(d) == 1
assert e(sample) == 1
// gamma(sure) is the default, and e(factor) is stored only with gamma(rule).
assert "`e(gamma_method)'" == "sure"
assert missing(e(factor))
matrix ewgroup_path = e(sure_path)
assert mreldif(ewgroup_path, core_path) < 1e-12
matrix summary_weights = e(weights)
assert rowsof(summary_weights) == 5
quietly ewgroup b, se(se) generate(small) nomatrices
assert abs(theta - small) < 1e-12
// nomatrices drops the matrices with one row per cell. The SURE path has one
// row per grid value and is kept.
local matrices : e(matrices)
assert "`matrices'" == "sure_path"
assert e(sample) == 1
quietly ewgroup b, se(se) gamma(rule) generate(small_rule) nomatrices
local matrices : e(matrices)
assert "`matrices'" == ""
ewtest_mark
capture ewgroup b, se(se) nomatrices
assert _rc == 198
capture ewgroup b, se(se) generate(new) nomatrices returnweights
assert _rc == 198
ewtest_unchanged
capture confirm variable new
assert _rc != 0
generate double variance = se^2
quietly ewgroup b, variance(variance) generate(from_variance)
assert abs(theta - from_variance) < 1e-12

// gammagrid() replaces the default grid: e(sure_path) has one row per distinct
// value, in increasing order, and the chosen gamma is one of them.
foreach method in sure sure_min {
    quietly ewgroup b, se(se) gamma(`method') gammagrid(8 2 .5 2) generate(grid_theta)
    assert "`e(gamma_method)'" == "`method'"
    matrix grid_path = e(sure_path)
    assert rowsof(grid_path) == 3 & colsof(grid_path) == 4
    assert grid_path[1,1] == .5 & grid_path[2,1] == 2 & grid_path[3,1] == 8
    assert inlist(e(gamma), .5, 2, 8)
    drop grid_theta
}
// gammagrid() alone implies gamma(sure).
quietly ewgroup b, se(se) gammagrid(.5 2) generate(grid_theta)
assert "`e(gamma_method)'" == "sure"
assert rowsof(e(sure_path)) == 2
drop grid_theta
quietly ewgroup_core b, se(se) gammagrid(8 2 .5 2)
matrix grid_path = r(sure_path)
assert rowsof(grid_path) == 3 & grid_path[1,1] == .5 & grid_path[3,1] == 8

// factor() alone implies gamma(rule): gamma = factor / (d * max_lambda).
quietly ewgroup b, se(se) factor(.3) generate(factor_theta)
assert "`e(gamma_method)'" == "rule"
assert e(factor) == .3
assert reldif(e(gamma) * e(d) * e(max_lambda), .3) < 1e-12
local matrices : e(matrices)
assert !strpos(" `matrices' ", " sure_path ")
quietly ewgroup b, se(se) gamma(rule) factor(.3) generate(rule_theta)
assert rule_theta == factor_theta
quietly ewgroup b, se(se) gamma(rule) generate(rule_default)
assert e(factor) == .2
quietly ewgroup_core b, se(se) factor(.3)
assert "`r(gamma_method)'" == "rule" & r(factor) == .3
drop factor_theta rule_theta rule_default

// Conflicting or invalid tuning options are errors that leave the data alone.
ewtest_mark
foreach cmd in ewgroup ewgroup_core {
    foreach opts in "gamma(.1) gammagrid(.1 .2)" "gamma(rule) gammagrid(.1 .2)" ///
        "gamma(sure) factor(.3)" "gamma(sure_min) factor(.3)" ///
        "gamma(.1) factor(.3)" "gamma(sure_max)" {
        capture `cmd' b, se(se) `opts' generate(new)
        assert _rc == 198
        ewtest_unchanged
    }
    capture `cmd' b, se(se) gammagrid(0 .1) generate(new)
    assert _rc != 0
    ewtest_unchanged
    // Every gammagrid() value must be below 1/lambda_max (about 16.7 here).
    capture `cmd' b, se(se) gammagrid(.1 1000000) generate(new)
    assert _rc == 198
    ewtest_unchanged
    // factor() must be less than d, the number of coefficients per cell.
    foreach f in 1 1.5 {
        capture `cmd' b, se(se) factor(`f') generate(new)
        assert _rc == 198
        ewtest_unchanged
    }
}

// Never overwrite any original uncertainty input, even with replace.
ewtest_mark
foreach cmd in ewgroup ewgroup_core {
    capture `cmd' b, se(se) generate(se) replace
    assert _rc == 110
    assert se == original_se
    capture `cmd' b, variance(variance) generate(variance) replace
    assert _rc == 110
    assert variance == original_se^2
    capture `cmd' b, se(se) generate(shared1) tildeprefix(shared) replace
    assert _rc == 198
    capture confirm variable shared1
    assert _rc != 0
    foreach opt in gamma sigma2 factor {
        capture `cmd' b, se(se) `opt'(.) generate(new)
        assert _rc == 198
        capture confirm variable new
        assert _rc != 0
    }
    ewtest_unchanged
}

// Failed computation preserves outputs and previous estimation results/sample.
quietly regress b rowid
matrix before_b = e(b)
generate byte before_sample = e(sample)
generate byte existing = 99
ewtest_mark
foreach cmd in ewgroup ewgroup_core {
    capture `cmd' b, se(se) gamma(100) generate(existing) replace
    assert _rc == 198
    ewtest_unchanged
    assert existing == 99
    local oldtype : type existing
    assert "`oldtype'" == "byte"
    assert "`e(cmd)'" == "regress"
    assert e(sample) == before_sample
    matrix after_b = e(b)
    assert mreldif(before_b, after_b) == 0
}

// Promote integer output to double and leave rows outside if/in unchanged.
quietly ewgroup b in 1/3, se(se) generate(existing) replace
local newtype : type existing
assert "`newtype'" == "double"
assert existing == 99 in 4/5
assert e(sample) == (_n <= 3)
matrix partial = e(theta)
forvalues j = 1/3 {
    assert abs(existing[`j'] - partial[`j',1]) < 1e-12
}
assert rowid == _n

// A stale or absent Mata version marker must trigger a safe reload.
capture mata: mata drop _ewgroup_version()
mata:
real scalar _ewgroup_version()
{
    return(100)
}
end
quietly ewgroup b, se(se) generate(reloaded)
mata: assert(_ewgroup_version() == 300)
assert abs(reloaded - theta) < 1e-12
mata: mata drop _ewgroup_version()
quietly ewgroup_core b, se(se)
mata: assert(_ewgroup_version() == 300)

// Missing inputs are excluded; explicit missing options are errors.
replace se = . in 2
quietly ewgroup b if rowid <= 4, se(se) generate(selected)
assert e(sample) == (rowid <= 4 & rowid != 2)
assert missing(selected) if !e(sample)
ewtest_mark
capture ewgroup b, se(se) group(rowid)
assert _rc == 198
ewtest_unchanged
replace se = -1 in 1
ewtest_mark
capture ewgroup b, se(se) generate(invalid)
assert _rc != 0
ewtest_unchanged
capture confirm variable invalid
assert _rc != 0

// Invalid covariance inputs cannot be silently symmetrized or rescaled away.
clear
input double(b1 b2 s11 s12 s21 s22)
-1 .2 1 .6 0 1.3
-.8 .1 1.1 .6 0 .9
.6 -.3 .8 .6 0 1.4
.7 -.4 1.2 .6 0 1
end
ewtest_mark
capture ewgroup b1 b2, sigma(s11 s12 s21 s22) sigma2(.1) prefix(bad_)
assert _rc != 0
ewtest_unchanged
capture confirm variable bad_1
assert _rc != 0
replace s12 = 0
replace s11 = -1
ewtest_mark
capture ewgroup b1 b2, sigma(s11 s12 s21 s22) sigma2(.1)
assert _rc != 0
ewtest_unchanged
foreach v of varlist s11 s12 s21 s22 {
    replace `v' = `v' * 1e-20
}
ewtest_mark
capture ewgroup b1 b2, sigma(s11 s12 s21 s22) sigma2(.1)
assert _rc != 0
ewtest_unchanged

// Finite but extreme changes of units preserve the dimensionless SURE rule,
// both for a fixed gamma rescaled with the units and for the default
// gamma(sure), whose grid is set relative to the covariances.
clear
input double(b s)
-1.2 1.6
.4 1.9
-.3 .6
-.5 1.8
1 .9
-.2 1.2
end
quietly ewgroup b, sigma(s) sigma2(.1) gamma(.1) generate(base)
scalar base_alpha = e(alpha)
quietly ewgroup b, sigma(s) sigma2(.1) generate(base_sure)
scalar base_sure_alpha = e(alpha)
scalar base_sure_c = e(gamma) * e(max_lambda)
foreach unit in 1e-110 1e110 {
    generate double scaled_b = b * `unit'
    generate double scaled_s = s * (`unit'^2)
    local scaled_gamma = .1 / (`unit'^2)
    quietly ewgroup scaled_b, sigma(scaled_s) sigma2(.1) gamma(`scaled_gamma') generate(scaled)
    assert abs(e(alpha) - base_alpha) < 1e-10
    assert abs(scaled / `unit' - base) < 1e-10
    quietly ewgroup scaled_b, sigma(scaled_s) sigma2(.1) generate(scaled_sure)
    assert abs(e(alpha) - base_sure_alpha) < 1e-10
    assert reldif(e(gamma) * e(max_lambda), base_sure_c) < 1e-10
    assert abs(scaled_sure / `unit' - base_sure) < 1e-10
    drop scaled_b scaled_s scaled scaled_sure
}

// Mata reductions must not silently omit arithmetic overflow as missing data.
clear
input double(b s)
-1e200 1
1e200 1
end
generate double untouched = 42
ewtest_mark
capture ewgroup b, sigma(s) sigma2(1) gamma(.1) generate(untouched) replace returnweights
assert _rc != 0
ewtest_unchanged
assert untouched == 42
clear
input double(y group)
-1e200 1
0 1
1e200 1
end
generate double untouched = 42
ewtest_mark
capture ewgroup y, group(group) gamma(.1) generate(untouched) replace
assert _rc != 0
ewtest_unchanged
assert untouched == 42

// Raw regression fixtures check OLS and HC0, computed separately with QR in
// R, and the rule-of-thumb fit.
foreach mode in regression noconstant {
    import delimited using "`testdir'/reference_raw_`mode'.csv", clear
    local nc
    local d 2
    if ("`mode'" == "noconstant") {
        local nc noconstant
        local d 1
    }
    quietly ewgroup y x, group(group) `nc' gamma(rule) prefix(got_) tildeprefix(pool_)
    assert e(sample) == 1
    assert e(N) == _N & e(J) == 4 & e(d) == `d'
    assert "`e(xvars)'" == "x"
    assert abs(e(alpha) - alpha) < 1e-8
    assert abs(e(sigma2) - sigma2) < 1e-12
    matrix bhat = e(beta_hat)
    levelsof group, local(groups)
    local j 0
    foreach g of local groups {
        local ++j
        forvalues k = 1/`d' {
            assert abs(bhat[`j',`k'] - beta`k') < 1e-10 if group == `g'
        }
    }
    forvalues k = 1/`d' {
        assert abs(got_`k' - theta`k') < 1e-8
        assert abs(pool_`k' - tilde`k') < 1e-8
    }
    assert row_id == _n
    generate str12 string_group = "cell_" + string(group)
    quietly ewgroup y x, group(string_group) `nc' gamma(rule) prefix(strings_) nomatrices
    forvalues k = 1/`d' {
        assert abs(strings_`k' - theta`k') < 1e-8
    }
}

// Raw group errors must not damage data or existing estimation results.
clear
set obs 8
generate double y = sin(_n)
generate double x = _n
generate byte group = ceil(_n / 2)
generate double untouched = 12
quietly regress y x
ewtest_mark
capture ewgroup y x, group(group) prefix(untouched) replace
assert _rc != 0
ewtest_unchanged
assert "`e(cmd)'" == "regress"
assert untouched == 12
capture confirm variable untouched1
assert _rc != 0
replace group = ceil(_n / 4)
replace x = 1
generate double untouched1 = 17
ewtest_mark
capture ewgroup y x, group(group) prefix(untouched) replace
assert _rc == 506
ewtest_unchanged
assert untouched == 12
assert untouched1 == 17

// Exactly collinear regressors in a single cell (x2 = 2 * x1 in cell 2) give
// error 506 and leave the data, its sort order, and the previous estimates
// unchanged. Rows are stored in reverse cell order so that a sorted copy would
// show.
clear
set obs 24
generate byte group = 4 - floor((_n - 1) / 6)
generate long row = _n
generate double x1 = mod(_n, 6) - 2.5
generate double x2 = cond(group == 2, 2 * x1, sin(_n))
generate double y = group + x1 - x2 / 2 + cos(_n)
quietly regress y x1
ewtest_mark
capture ewgroup y x1 x2, group(group) prefix(b_)
assert _rc == 506
ewtest_unchanged
assert row == _n
assert "`e(cmd)'" == "regress"
capture ewgroup y x1 x2, group(group) gamma(rule) prefix(b_) nomatrices
assert _rc == 506
ewtest_unchanged
assert row == _n
// A regressor that is constant within one cell (x3 = 5 in cell 3) is collinear
// with the constant there, and one that is zero throughout a cell (x0 in cell
// 3) cannot be estimated. Both give error 506 and change nothing. The messages
// should name x3 and x0, but their text is not checked.
generate double x3 = cond(group == 3, 5, cos(_n))
generate double x0 = cond(group == 3, 0, cos(_n))
ewtest_mark
foreach v in x3 x0 {
    capture ewgroup y x1 `v', group(group) prefix(b_)
    assert _rc == 506
    ewtest_unchanged
    assert row == _n
    assert "`e(cmd)'" == "regress"
}

// With a slope and a constant (d = 2), factor() must be less than 2.
capture ewgroup y x1, group(group) factor(2) prefix(b_)
assert _rc == 198
ewtest_unchanged
assert "`e(cmd)'" == "regress"
quietly ewgroup y x1, group(group) factor(1.5)
assert e(d) == 2 & e(factor) == 1.5
assert reldif(e(gamma) * e(d) * e(max_lambda), 1.5) < 1e-12

// ewgroup typed alone redisplays the last ewgroup results and leaves them in
// place. It is an error when the last estimates are not from ewgroup.
quietly ewgroup y x1, group(group) gamma(rule)
scalar replay_alpha = e(alpha)
ewgroup
assert "`e(cmd)'" == "ewgroup" & e(alpha) == scalar(replay_alpha)
// Options without a varlist are an error, not a silent redisplay.
capture ewgroup, gamma(sure)
assert _rc == 100
assert e(alpha) == scalar(replay_alpha)
quietly regress y x1
capture ewgroup
assert _rc == 301
assert "`e(cmd)'" == "regress"

// String cell identifiers: empty strings are excluded from the sample, and the
// results match those for a numeric copy of the identifier.
clear
set obs 40
generate str8 cell = "c" + string(ceil(_n / 5))
replace cell = "" if inlist(_n, 3, 17, 18, 40)
generate double y = ceil(_n / 5) / 3 + sin(_n)
quietly ewgroup y, group(cell) generate(theta_string)
assert e(sample) == (cell != "")
assert e(N) == 36 & e(J) == 8
assert missing(theta_string) if cell == ""
scalar string_gamma = e(gamma)
generate byte cell_number = real(substr(cell, 2, .))
quietly ewgroup y, group(cell_number) generate(theta_number)
assert e(N) == 36 & e(J) == 8
assert reldif(e(gamma), scalar(string_gamma)) < 1e-12
assert abs(theta_string - theta_number) < 1e-12 if cell != ""
assert missing(theta_number) if cell == ""

// A quadratic in calendar years over 2016-2020 is badly conditioned but not
// collinear, and R's ewgroup_lm() accepts it. It must run, and the cell
// regressions must agree with those on years centered at 2018:
// a + b*t + c*t^2 = (a - 2018*b + 2018^2*c) + (b - 4036*c)*year + c*year^2.
clear
set obs 360
generate byte group = ceil(_n / 60)
generate int year = 2016 + mod(_n - 1, 5)
generate double year2 = year^2
generate double t = year - 2018
generate double t2 = t^2
generate double y = 2 + .1 * group + .3 * t - .05 * t2 + sin(_n)
quietly ewgroup y year year2, group(group)
assert e(N) == 360 & e(J) == 6 & e(d) == 3
assert "`e(xvars)'" == "year year2" & "`e(coefnames)'" == "year year2 _cons"
matrix b_year = e(beta_hat)
quietly ewgroup y t t2, group(group) gamma(rule)
matrix b_t = e(beta_hat)
forvalues j = 1/6 {
    assert reldif(b_year[`j', 2], b_t[`j', 2]) < 1e-6
    assert reldif(b_year[`j', 1], b_t[`j', 1] - 4036 * b_t[`j', 2]) < 1e-6
    assert reldif(b_year[`j', 3], ///
        b_t[`j', 3] - 2018 * b_t[`j', 1] + 2018^2 * b_t[`j', 2]) < 1e-6
}

// Run the displays that add notes for a negative risk ratio and for a single
// cell (the text itself is not checked). These ten estimates are close
// together relative to their standard errors, and their SURE risk ratio is
// about -0.32 (R package 0.3.0).
clear
set obs 10
generate double b = .3 * sin(_n)
generate double se = .3
ewgroup b, se(se)
assert e(risk_ratio) < 0
ewgroup b in 1, se(se)
assert e(J) == 1 & e(alpha) == 0 & e(risk_ratio) == 1

display as result "ewgroup regression checks passed"
