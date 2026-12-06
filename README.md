# ewgroup for Stata

`ewgroup` improves noisy estimates computed separately for many cells (teachers,
schools, regions, values of a discrete covariate) by pooling each cell with the
cells whose estimates look similar. It implements the estimator in
Chetverikov, Navjeevan and Voronin (2026), "An Adaptive Grouped-Heterogeneity
Estimator for Cross-Sectional Data."

Stein's unbiased risk estimate (SURE) decides how far to move toward the
pooled values, so the estimates move only as far as that is expected to lower
the mean squared error. When pooling is not expected to help, the estimates
are left nearly unchanged.

## Installation

```stata
net install ewgroup, from("https://raw.githubusercontent.com/mnavjeev/ewgroup_stata/main") replace
```

Run `discard` after updating an installed copy.

`net install` does not copy the example do-file, `ewgroup_example.do`. To copy
it to the current directory as well, add the `all` option to the command above
(or later type `net get ewgroup` with the same `from()`), then type
`do ewgroup_example.do`.

The package needs Stata 16 or later.

## Usage

With one estimate and one standard error per cell (one observation per cell):

```stata
ewgroup beta_hat, se(se_hat) generate(theta)
```

With the underlying data, `ewgroup` runs a regression in each cell first. For
cell means:

```stata
ewgroup score, group(school) generate(theta)
```

For a slope and a constant in each cell:

```stata
ewgroup score treated, group(school) prefix(b_)
matrix list e(theta)
```

With several estimates per cell, give the covariance entries row by row:

```stata
ewgroup b1 b2, sigma(v11 v12 v21 v22) prefix(theta_)
```

The method treats the cell estimates as independent across cells and
approximately normal, with the covariance you supply (with `group()`, the HC0
covariance that `ewgroup` computes). Estimates that share
data are correlated across cells; examples are fixed effects from one
regression (measured against a common base category or with common controls)
and estimates whose clustered standard errors span cells. Neither the pooling
nor SURE accounts for such correlation.

The output reports the tuning parameter gamma, the weight alpha on the pooled
estimates, and the estimated mean squared error relative to the cell-by-cell
estimates. Type `ewgroup` again to redisplay it.

## Choosing gamma

`gamma` controls how local the pooling is. By default it is chosen by SURE
over a grid of values, with a one-standard-error rule that favors wider
pooling; `gamma(sure_min)` uses the minimizer instead. `gamma(rule)` uses the
fixed rule of thumb from the paper, and `gamma(#)` uses a value you supply.

The paper's theory treats gamma as fixed, and its formal results do not yet
cover choosing gamma from the data; use `gamma(rule)` if you need the setting
the theory covers. In simulations based on the paper's designs (run by the
authors and not reported in the paper), with 80 or more cells the default
choice was never worse on average than the cell-by-cell estimates, close to the
rule of thumb where that rule works well, and much better where it does not. With 40 or fewer cells it is noisy, and
`gamma(rule)` was often better.

## Changes in 0.3.0

- By default, gamma is now chosen by SURE, so results differ from version
  0.2.0. To reproduce earlier results, specify `gamma(rule)`.
- `gamma()` also accepts `sure`, `sure_min` and `rule`, and the new option
  `gammagrid()` sets the values tried by SURE.
- `sigma2()` is no longer required with `sigma()`; it defaults to 1.
- New stored results: `e(risk_ratio)`, `e(gamma_method)` and `e(sure_path)`
  (and the same in `r()` for `ewgroup_core`). `e(factor)` is stored only with
  `gamma(rule)`.
- Typing `ewgroup` alone redisplays the last results.
- Collinear regressors in a cell give error 506 with a message that names the
  regressor. The test for collinearity is the same as in the R version.
- With 40 or fewer cells and gamma chosen by SURE, the output suggests
  comparing with `gamma(rule)`.

## Learn more

`help ewgroup` documents every option and stored result. An R version is
available at <https://github.com/mnavjeev/ewgroup>.

The `tests` folder holds checks that compare the Stata results with the R
package; see `tests/README.md`.

## Citation

```
Chetverikov, D., Navjeevan, M. and Voronin, A. (2026). An Adaptive
Grouped-Heterogeneity Estimator for Cross-Sectional Data. Working paper.
```
