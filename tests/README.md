# Checking both packages

Keep the `ewgroup/` (R) and `ewgroup_stata/` repositories beside each other. You
need R with Rcpp, testthat, knitr and rmarkdown, pandoc (for the R vignette),
Python 3, a C++ toolchain, and a licensed Stata 16 or newer. The checks do not install into your normal R library or Stata PLUS
path.

From `ewgroup_stata/`, run:

```sh
python3 tests/run_checks.py
```

The runner copies both repositories into a temporary directory, installs and
checks the R source package, regenerates the reference fixtures, runs Stata's
certification, regression, and installation tests, and runs the example do-file
`ewgroup_example.do`. It prints the location of all logs and keeps them for
inspection. Give the Stata executable with `--stata /path/to/stata-mp` or the
`STATA_BIN` environment variable, and an output directory with
`--work-dir /path/to/check-output`.

To run the Stata tests alone, start Stata in `ewgroup_stata/` and type

```stata
do tests/certify.do
do tests/regressions.do
do ewgroup_example.do
```

Run `tests/check_net_install.do` in a fresh session, for example
`stata-mp -b do tests/check_net_install.do` from `ewgroup_stata/`. In batch mode
Stata exits normally even when a do-file fails, so check that each log ends
with its success message: "ewgroup certification checks passed", "ewgroup
regression checks passed", "ewgroup example finished", or "local net install
check passed".

## What the tests cover

`certify.do` compares Stata with fixtures produced by the R package: the
original scalar, vector, and raw-data examples (with a fixed gamma or
`gamma(rule)`), and three fixtures for `gamma(sure)` and `gamma(sure_min)`
with 40 scalar estimates, 36 pairs of estimates with full covariance matrices,
and raw data with one regressor in 30 cells. For these it checks gamma, alpha,
the risk ratio, the final estimates, `e(gamma_method)`, and every entry of
`e(sure_path)`. In each of the three fixtures the one-standard-error rule picks
a smaller gamma than the SURE minimizer.

`regressions.do` covers the rest of the interface: further cross-language
cases, the defaults (`gamma(sure)`, `sigma2()` of 1), `gammagrid()`,
`factor()`, conflicting options, data preservation on errors (after the
expected failures it checks the variables, their order, and a data signature),
integer output promotion, sample selection, invalid covariance and tuning
inputs (including `factor()` of at least the number of coefficients), changes
of units, overflow, reloading the Mata code, raw-data OLS and HC0 against R,
collinear regressors (including a regressor that is constant or zero within a
cell), a badly conditioned but valid quadratic in calendar years, string cell
identifiers, replaying results, and the display paths for a negative risk ratio
and for a single cell. For errors the tests check the return code, and for the
output they check that the display runs; they do not check the text of messages
or notes. `check_net_install.do` installs the package into a temporary PLUS
directory, keeps the source checkout out of command lookup, checks that the
example do-file is copied by `net get` and by `net install, all` but not by
`net install` alone, and runs a few fits from the installed copy.

## Fixtures

`make_reference.R` writes every `reference_*.csv` file. It needs version 0.3.0
or later of the R package and checks each fixture against `paper_reference.R`,
a short, direct implementation of the paper's equations and of the choice of
gamma by SURE. The R package's own tests also compare its derivatives with
finite differences. To regenerate the fixtures in another directory:

```sh
Rscript tests/make_reference.R --library=/path/to/R/library --output=/tmp/fixtures
```

Without `--output`, the fixtures in `tests/` are overwritten.

## Benchmarks

```sh
python3 tests/run_checks.py --benchmarks
```

This also times 10,000- and 50,000-cell scalar fits and a 10,000-cell fit with
three coefficients and full covariance matrices, all at `gamma(rule)`, so each
is a single fit of the estimator, with R on one thread. The default
`gamma(sure)` fits the estimator once for each of the 20 grid values and takes
roughly 20 times as long. Each Stata fit reads exactly the input used by R and
must match its estimates to absolute tolerance `1e-8`. The reported time
excludes reading and writing the CSV files. Peak resident memory includes
process startup and inputs; it is measured with `getrusage` in a separate
Python process. Results are saved as `benchmarks.csv` in the output directory.

For benchmarks alone using an already installed R build:

```sh
python3 tests/run_checks.py --benchmark-only --library=/path/to/R/library
```

The benchmarks do not request the weights. Computing time grows with the
square of the number of cells, while working memory grows linearly at a fixed
number of coefficients. The full weights for 50,000 cells would need about
20 GB.

See [VALIDATION.md](VALIDATION.md) for what has been run, on which versions,
and what remains to be run.
