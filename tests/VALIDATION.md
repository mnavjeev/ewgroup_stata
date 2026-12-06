# Validation of ewgroup

The mathematical reference is the estimation section of Chetverikov, Navjeevan
and Voronin (2026), "An Adaptive Grouped-Heterogeneity Estimator for
Cross-Sectional Data."

## Version 0.3.0

Validated on 6 December 2026 using macOS 14.6.1 (Intel), R 4.1.3,
Rcpp 1.0.8.2, testthat 3.1.4, StataNow/MP 19.5 and Stata/MP 17.0, each
licensed for 2 cores.

- `python3 tests/run_checks.py` passed with StataNow/MP 19.5: R source
  installation, package build, `R CMD check --no-manual --no-build-vignettes`
  (one warning, from the installed Rcpp's use of the deprecated `sprintf` with
  the local Xcode SDK), 450 R tests (one more is skipped under
  `R CMD check`), the fixtures, and the Stata certification, regression,
  installation and example scripts. The fixtures it regenerated were
  identical, byte for byte, to those in `tests/`.
- The four Stata scripts also passed in Stata/MP 17.0.
- The error messages, the notes in the output and both help files were
  inspected as Stata displays them at its default line width.

The fixtures were generated with version 0.3.0 of the R package, and
`make_reference.R` checked every fixture against `paper_reference.R` to a
relative tolerance of 1e-9. The fixtures that existed before 0.3.0 were
regenerated and differ from the earlier files by at most 2e-14 in relative
terms.

Before Stata could be run, the Mata code was also translated line by line
into R. The translation of the fixed-gamma calculation and of the SURE choice
of gamma reproduced the scalar, vector, raw-data and SURE fixtures to 1e-8.
The translation of the cell regressions (Householder QR with the columns in
R's order, HC0 covariance and collinearity rule) matched `ewgroup_lm()` to
about 1e-13 on well-conditioned designs and on every raw-data fixture. Of 400
nearly collinear designs, it accepted exactly those that R accepted and, for
the others, named the same regressor as R. Like R, it accepted a quadratic in
calendar years over 2016-2020; both match the exact least-squares solution
there to about 1e-8 in relative terms. It rejected exactly collinear
regressors and regressors that are constant or zero within a cell.

To repeat the checks, run the following from `ewgroup_stata/`, with the R
package repository `ewgroup/` beside it:

```sh
python3 tests/run_checks.py --stata /Applications/StataNow/StataMP.app/Contents/MacOS/stata-mp
```

Without `--stata`, the runner looks for Stata on the `PATH` and then in the
default macOS locations. It also runs `ewgroup_example.do` and checks that it
finishes. To run the same Stata checks by hand, start Stata in `ewgroup_stata/`
and type

```stata
do tests/certify.do
do tests/regressions.do
do ewgroup_example.do
```

followed by `stata-mp -b do tests/check_net_install.do` in a fresh batch
session. Each of these do-files ends by printing a success message (for the
example, "ewgroup example finished"); see [README.md](README.md).

### Benchmarks (0.3.0)

The problems and conditions are those of the 0.2.0 benchmarks below: one fit
at `gamma(rule)`, R on one thread, Stata with `nomatrices`, and every Stata
estimate matching R to absolute tolerance 1e-8. Stata was StataNow/MP 19.5.

| Cells | Coefficients | R seconds | Stata seconds | R peak MiB | Stata peak MiB |
|---:|---:|---:|---:|---:|---:|
| 10,000 | 1 | 1.39 | 5.96 | 91.3 | 153.6 |
| 50,000 | 1 | 29.68 | 148.46 | 119.2 | 245.0 |
| 10,000 | 3 | 6.01 | 21.30 | 107.8 | 187.7 |

The default `gamma(sure)` makes 22 such fits: one to find lambda_max, 20 on
the grid, and a refit at the chosen value. R can also use several threads;
with the default of half the cores, the 10,000-cell scalar fit took about 0.4
seconds. The timings are specific to the machine. The raw numbers for both
versions are in [benchmark_results.csv](benchmark_results.csv).

## Version 0.2.0

Validated on 11 September 2026 using macOS 14.6.1 (Intel), R 4.1.3,
Rcpp 1.0.8.2, testthat 3.1.4, and licensed Stata/MP 17.0.

- R source installation, package build, code and documentation checks,
  examples, and all tests passed. `R CMD check --no-manual --no-build-vignettes`
  reported one warning, from the installed Rcpp's use of the deprecated
  `sprintf` with the local Xcode SDK.
- The Stata certification and regression scripts, the isolated local
  `net install`, and the bundled examples passed.
- Fixtures agreed across the compiled R code, a pure-R version, a direct
  implementation of the paper's equations, and Mata.
- Changes of units by factors from 1e-110 to 1e110 left the SURE decision
  unchanged, and distances or squared residuals outside the finite range of
  double precision produced errors rather than silently omitted terms.

### Benchmarks (0.2.0)

Both languages used identical datasets and one fit at the rule-of-thumb gamma,
which was then the default. Every Stata estimate matched R to absolute
tolerance 1e-8. Times exclude reading and writing CSV files; peak resident
memory includes the whole process and its inputs. Stata used `nomatrices`, and
neither language computed the full weights.

| Cells | Coefficients | R seconds | Stata seconds | R peak MiB | Stata peak MiB |
|---:|---:|---:|---:|---:|---:|
| 10,000 | 1 | 4.20 | 7.21 | 94.6 | 139.2 |
| 50,000 | 1 | 100.77 | 172.74 | 135.3 | 229.8 |
| 10,000 | 3 | 6.18 | 45.65 | 107.1 | 167.4 |

## Compatibility

The declared minimum versions are R 4.1 and Stata 16. Version 0.3.0 was
tested with StataNow 19.5 and Stata 17 on macOS; Stata 16, Windows, and Linux
have not been tested. The package needs no other Stata packages and no
compiled plugin.
