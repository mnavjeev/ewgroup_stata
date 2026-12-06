* Examples for ewgroup. Run with: do ewgroup_example.do
version 16.0
clear all
set more off

* 1. Estimates with standard errors -----------------------------------------
* 200 cells whose true values fall into four groups. Each cell has a noisy
* estimate and a standard error.
set seed 12345
set obs 200
generate double truth = -1.5 + mod(_n, 4)
generate double se_hat = runiform(0.3, 0.6)
generate double beta_hat = truth + se_hat * rnormal()

ewgroup beta_hat, se(se_hat) generate(theta)

* Compare the mean squared errors of the original and final estimates.
generate double err_naive = (beta_hat - truth)^2
generate double err_final = (theta - truth)^2
summarize err_naive err_final

* The fixed rule of thumb from the paper, for comparison.
ewgroup beta_hat, se(se_hat) gamma(rule) generate(theta_rule)

* Estimated risk at each value of gamma that was tried.
ewgroup beta_hat, se(se_hat) generate(theta) replace
matrix list e(sure_path)

* 2. Raw data -----------------------------------------------------------------
* 60 schools with 30 students each. The effect of x differs across three
* groups of schools; the constant is the same everywhere.
clear
set obs 1800
generate int school = ceil(_n / 30)
generate double x = rnormal()
generate double y = 1 + (0.5 + 0.5 * mod(school, 3)) * x + rnormal()

* A slope and a constant for each school. b_1 is the slope, b_2 the constant.
ewgroup y x, group(school) prefix(b_)
matrix list e(theta)

* Cell means only.
ewgroup y, group(school) generate(mean_y)

display "ewgroup example finished"
