get_script_path <- function() {
  # `commandArgs(FALSE)` returns the command-line arguments used to start R. When
  # this script is run with Rscript, one argument starts with "--file=".
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(file_arg) == 0L) {
    # Fallback for interactive runs from the tests directory.
    return(normalizePath("make_reference.R"))
  }

  # Rscript writes each space in the script's path as "~+~".
  path <- gsub("~+~", " ", sub("^--file=", "", file_arg[1L]), fixed = TRUE)
  normalizePath(path)
}

# This file is an R script, so comments use # below.
script_path <- get_script_path()
test_dir <- dirname(script_path)

# --library= selects an isolated installation; --output= selects a fixture directory.
args <- commandArgs(trailingOnly = TRUE)
arg <- function(name, default) {
  hit <- args[startsWith(args, paste0("--", name, "="))]
  if (length(hit)) sub(paste0("^--", name, "="), "", hit[[1L]]) else default
}
lib <- arg("library", "")
if (nzchar(lib)) .libPaths(c(normalizePath(lib), .libPaths()))
if (!requireNamespace("ewgroup", quietly = TRUE)) {
  stop("Install the companion R package first; optionally pass --library=/path/to/library.")
}
if (utils::packageVersion("ewgroup") < "0.3.0") {
  stop("These fixtures need version 0.3.0 or later of the R package.")
}
out_dir <- arg("output", test_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
source(file.path(test_dir, "paper_reference.R"))

agree <- function(actual, expected, what, tolerance = 1e-9) {
  if (!isTRUE(all.equal(as.numeric(actual), as.numeric(expected), tolerance = tolerance))) {
    stop("Fixture disagreement between the R package and paper_reference.R: ", what,
         call. = FALSE)
  }
}

# Fit with the installed package at a fixed gamma (or the rule of thumb) and
# check the result against paper_reference.R, which implements the paper's
# equations directly.
checked_fit <- function(beta_hat, Sigma_hat, sigma2, gamma = "rule",
                        return_weights = FALSE, return_derivative = FALSE) {
  fit <- ewgroup::ewgroup(beta_hat, Sigma_hat, sigma2 = sigma2, gamma = gamma,
                          return_weights = return_weights,
                          return_derivative = return_derivative)
  oracle <- paper_reference(beta_hat, Sigma_hat, sigma2, fit$gamma)
  for (key in c("theta", "tilde", "alpha", "alpha_unconstrained", "sure_A", "sure_D")) {
    agree(fit[[key]], oracle[[key]], key)
  }
  # The risk ratio is undefined when every covariance is zero.
  if (is.finite(oracle$risk_ratio)) agree(fit$risk_ratio, oracle$risk_ratio, "risk_ratio")
  if (return_weights) agree(unname(fit$weights), oracle$weights, "weights", 1e-10)
  if (return_derivative) agree(unlist(fit$derivative), unlist(oracle$derivative), "derivative")
  fit
}

# Check a fit with gamma = "sure" or "sure_min" against paper_sure(), including
# every entry of the SURE path. The fixtures are only useful if the choice of
# gamma is not a near tie, so also require a clear margin in every comparison
# that decides it.
checked_sure <- function(fit, beta_hat, Sigma_hat, sigma2, method, label) {
  oracle <- paper_sure(beta_hat, Sigma_hat, sigma2, method)
  path <- fit$sure_path
  stopifnot(identical(fit$gamma_method, method), nrow(path) == length(oracle$grid))
  agree(path$gamma, oracle$grid, paste(label, "grid"))
  agree(path$alpha, oracle$alpha, paste(label, "path alpha"))
  agree(path$risk_ratio, oracle$risk_ratio, paste(label, "path risk ratio"))
  if (method == "sure") {
    agree(path$se_diff, oracle$se, paste(label, "path standard errors"))
  } else {
    stopifnot(all(is.na(path$se_diff)))
  }
  agree(fit$gamma, oracle$grid[oracle$chosen], paste(label, "gamma"))
  agree(fit$theta, oracle$fit$theta, paste(label, "theta"))
  agree(fit$alpha, oracle$fit$alpha, paste(label, "alpha"))
  agree(fit$risk_ratio, oracle$fit$risk_ratio, paste(label, "risk ratio"))
  gaps <- sort(oracle$risk_ratio)
  if (gaps[2L] - gaps[1L] < 1e-6) stop(label, ": the SURE minimizer is a near tie.")
  if (method == "sure") {
    margin <- oracle$risk_ratio - (oracle$risk_ratio[oracle$best] + oracle$se)
    if (min(abs(margin[-oracle$best])) < 1e-6) {
      stop(label, ": the one-standard-error rule is a near tie.")
    }
  }
  fit
}

write_csv <- function(x, file) {
  # Missing values are written as empty fields, which Stata reads as missing.
  utils::write.csv(x, file = file.path(out_dir, file), row.names = FALSE, na = "")
}

write_scalars <- function(x, file) {
  # Stata reads tabular data most easily, so turn a named numeric vector into two
  # columns: the scalar name and its value.
  out <- data.frame(
    name = names(x),
    value = as.numeric(x),
    stringsAsFactors = FALSE
  )
  write_csv(out, file)
}

# Scalar reference fixture: five cell estimates and one scaled covariance number
# per cell.
beta_hat <- c(-1.1, -0.95, 0.2, 0.27, 1.3)
Sigma_hat <- c(0.8, 1.1, 0.9, 1.2, 1.0)
fit_scalar <- checked_fit(
  beta_hat,
  Sigma_hat,
  sigma2 = 0.05,
  gamma = 0.2,
  return_weights = TRUE,
  return_derivative = TRUE
)

# Store the values that Stata should reproduce for the scalar fixture.
scalar_data <- data.frame(
  beta_hat = beta_hat,
  sigma_hat = Sigma_hat,
  theta = as.numeric(fit_scalar$theta),
  tilde = as.numeric(fit_scalar$tilde),
  derivative = as.numeric(fit_scalar$derivative),
  unname(fit_scalar$weights),
  check.names = FALSE
)
names(scalar_data)[6:ncol(scalar_data)] <- paste0("w", seq_along(beta_hat))
write_csv(scalar_data, "reference_scalar.csv")

# Store scalar diagnostics separately because the certification script compares
# them through returned r() scalars.
write_scalars(
  c(
    alpha = fit_scalar$alpha,
    alpha_unconstrained = fit_scalar$alpha_unconstrained,
    gamma = fit_scalar$gamma,
    sure_A = fit_scalar$sure_A,
    sure_D = fit_scalar$sure_D
  ),
  "reference_scalar_scalars.csv"
)

# Vector-valued reference fixture: four cells and two coefficients per cell.
B <- rbind(
  c(-1.0, 0.2),
  c(-0.8, 0.1),
  c(0.6, -0.3),
  c(0.7, -0.4)
)
Sigma <- list(
  matrix(c(1.0, 0.1, 0.1, 1.3), 2),
  matrix(c(1.1, 0.0, 0.0, 0.9), 2),
  matrix(c(0.8, 0.2, 0.2, 1.4), 2),
  matrix(c(1.2, 0.1, 0.1, 1.0), 2)
)
fit_vector <- checked_fit(B, Sigma, sigma2 = 0.1, gamma = 0.05)

# Pull covariance entries into named columns because Stata's sigma() option
# receives variables, not R list objects.
vector_data <- data.frame(
  b1 = B[, 1],
  b2 = B[, 2],
  s11 = vapply(Sigma, function(x) x[1, 1], numeric(1)),
  s12 = vapply(Sigma, function(x) x[1, 2], numeric(1)),
  s21 = vapply(Sigma, function(x) x[2, 1], numeric(1)),
  s22 = vapply(Sigma, function(x) x[2, 2], numeric(1)),
  theta1 = fit_vector$theta[, 1],
  theta2 = fit_vector$theta[, 2],
  tilde1 = fit_vector$tilde[, 1],
  tilde2 = fit_vector$tilde[, 2]
)
write_csv(vector_data, "reference_vector.csv")

# Store diagnostics for the vector fixture.
write_scalars(
  c(
    alpha = fit_vector$alpha,
    alpha_unconstrained = fit_vector$alpha_unconstrained,
    gamma = fit_vector$gamma,
    sure_A = fit_vector$sure_A,
    sure_D = fit_vector$sure_D
  ),
  "reference_vector_scalars.csv"
)

# Raw-data reference fixture. Stata's ewgroup command starts from observations,
# so this fixture includes the original group and outcome columns. It uses the
# rule of thumb for gamma.
raw <- data.frame(
  group = rep(1:4, each = 5),
  y = c(
    -1.25, -1.10, -1.05, -0.95, -0.90,
    -0.85, -0.78, -0.72, -0.70, -0.65,
    0.35, 0.42, 0.55, 0.60, 0.63,
    1.05, 1.10, 1.22, 1.28, 1.35
  )
)
J <- length(unique(raw$group))
N <- nrow(raw)
sigma2_raw <- J / N

# Recreate the cell-level mean and scaled covariance calculations used by the
# Stata raw-data command, then run the R estimator on those cell-level values.
beta_raw <- as.numeric(tapply(raw$y, raw$group, mean))
Sigma_raw <- as.numeric(tapply(raw$y, raw$group, function(z) {
  sum((z - mean(z))^2) / length(z)^2 / sigma2_raw
}))
fit_raw <- checked_fit(beta_raw, Sigma_raw, sigma2 = sigma2_raw, gamma = "rule")

# Expand the cell-level estimates back to the observation rows so Stata can
# compare generated variables directly.
raw$theta <- fit_raw$theta[raw$group]
raw$tilde <- fit_raw$tilde[raw$group]
write_csv(raw, "reference_raw.csv")

# Store diagnostics for the raw-data fixture.
write_scalars(
  c(
    alpha = fit_raw$alpha,
    alpha_unconstrained = fit_raw$alpha_unconstrained,
    gamma = fit_raw$gamma,
    sigma2 = sigma2_raw,
    sure_A = fit_raw$sure_A,
    sure_D = fit_raw$sure_D
  ),
  "reference_raw_scalars.csv"
)

# General fixtures include all covariance paths, SURE boundaries, and changes
# of measurement units. Explicitly store all covariances in row-major order.
# Cases without a gamma use the rule of thumb; regressions.do passes the stored
# gamma to Stata as a number.
set.seed(904)
cases <- list()
add_case <- function(name, B, S, sigma2 = .15, gamma = "rule") {
  B <- as.matrix(B)
  d <- ncol(B)
  fit <- checked_fit(B, S, sigma2, gamma, return_derivative = TRUE)
  oracle <- paper_reference(B, S, sigma2, fit$gamma)
  out <- data.frame(case = name, cell = seq_len(nrow(B)), d = d,
                    sigma2 = sigma2, gamma = fit$gamma, alpha = fit$alpha,
                    sure_A = fit$sure_A, sure_D = fit$sure_D,
                    derivative_trace = oracle$derivative_trace)
  for (k in 1:3) {
    out[[paste0("b", k)]] <- if (k <= d) B[, k] else 0
    out[[paste0("theta", k)]] <- if (k <= d) fit$theta[, k] else 0
    out[[paste0("tilde", k)]] <- if (k <= d) fit$tilde[, k] else 0
    for (ell in 1:3) out[[paste0("s", k, ell)]] <- if (k <= d && ell <= d) {
      vapply(S, function(s) s[k, ell], numeric(1))
    } else 0
  }
  cases[[length(cases) + 1L]] <<- out
}
y <- c(-1.1, -.95, .2, .27, 1.3)
s <- c(.8, 1.1, .9, 1.2, 1)
add_case("scalar_interior", y, lapply(s, matrix), .05)
add_case("scalar_alpha_one", y, lapply(s, matrix), .05, .2)
add_case("scalar_alpha_zero", c(-3, 0, 3), rep(list(matrix(1)), 3), 1, .2)
add_case("tiny_units", y * 1e-8, lapply(s * 1e-16, matrix), .05)
add_case("large_units", y * 1e8, lapply(s * 1e16, matrix), .05)
add_case("single", matrix(c(.3, -.7), 1), list(diag(c(.5, 1))))
add_case("identical", matrix(rep(c(.25, -.5), each = 5), 5), rep(list(diag(2)), 5))
B3 <- matrix(rnorm(24), 8, 3)
S3 <- lapply(1:8, function(j) { A <- matrix(rnorm(9), 3); crossprod(A) / 3 + diag(.2, 3) })
add_case("full_three", B3, S3)
add_case("diagonal_three", B3, lapply(S3, function(s) diag(diag(s))))
add_case("zero_covariance", y, rep(list(matrix(0)), 5), 1, .2)
write_csv(do.call(rbind, cases), "reference_cases.csv")

# Least squares and HC0 covariances cell by cell, computed with QR here and
# independently of Stata's Mata code. X holds the regressors in Stata's order
# (constant last). Returns the coefficients, the covariances divided by sigma2,
# sigma2 = J / n, and the sorted cell identifiers.
cell_regressions <- function(y, X, group) {
  ids <- sort(unique(group))
  d <- ncol(X)
  sigma2 <- length(ids) / length(y)
  B <- matrix(0, length(ids), d)
  S <- vector("list", length(ids))
  for (j in seq_along(ids)) {
    sel <- group == ids[j]
    Xj <- X[sel, , drop = FALSE]
    fit <- lm.fit(Xj, y[sel])
    B[j, ] <- fit$coefficients
    invG <- solve(crossprod(Xj))
    S[[j]] <- invG %*% crossprod(Xj * fit$residuals) %*% invG / sigma2
  }
  list(B = B, S = S, sigma2 = sigma2, ids = ids)
}

# Raw-data OLS and HC0 with unsorted, nonconsecutive groups and both intercept
# conventions, with the rule of thumb for gamma.
raw_reg <- data.frame(group = rep(c(17, 3, 40, 9), each = 9),
                      x = rep(seq(-1, 1, length.out = 9), 4))
raw_reg$y <- .2 * raw_reg$group + (.4 + raw_reg$group / 20) * raw_reg$x +
  .3 * sin(seq_len(nrow(raw_reg)))
raw_reg <- raw_reg[sample(seq_len(nrow(raw_reg))), ]
raw_reg$row_id <- seq_len(nrow(raw_reg))
for (intercept in c(TRUE, FALSE)) {
  X <- if (intercept) cbind(raw_reg$x, 1) else matrix(raw_reg$x, ncol = 1)
  cr <- cell_regressions(raw_reg$y, X, raw_reg$group)
  d <- ncol(X)
  fit <- checked_fit(cr$B, cr$S, cr$sigma2, gamma = "rule")
  out <- raw_reg
  pos <- match(out$group, cr$ids)
  for (k in seq_len(d)) {
    out[[paste0("theta", k)]] <- fit$theta[pos, k]
    out[[paste0("tilde", k)]] <- fit$tilde[pos, k]
    out[[paste0("beta", k)]] <- cr$B[pos, k]
  }
  out$alpha <- fit$alpha
  out$sigma2 <- cr$sigma2
  write_csv(out, if (intercept) "reference_raw_regression.csv" else "reference_raw_noconstant.csv")
}

# SURE fixtures: gamma = "sure" and "sure_min" with the default grid, sigma2 at
# its default (1 for estimates, J / n for raw data). Each fixture has enough
# cells with group structure that the one-standard-error rule picks a smaller
# gamma than the minimizer; the script stops if that ever changes. Inputs are
# rounded and parsed from text, so R uses exactly the values Stata reads.
num <- function(x, digits) {
  out <- as.numeric(sprintf(paste0("%.", digits, "f"), x))
  dim(out) <- dim(x)
  out
}
methods <- c("sure", "sure_min")
sure_scalars <- list()
sure_paths <- list()
record_sure <- function(label, fits) {
  for (method in methods) {
    fit <- fits[[method]]
    sure_scalars[[length(sure_scalars) + 1L]] <<- data.frame(
      fixture = label, method = method,
      name = c("gamma", "alpha", "alpha_unconstrained", "risk_ratio", "sigma2",
               "max_lambda"),
      value = c(fit$gamma, fit$alpha, fit$alpha_unconstrained, fit$risk_ratio,
                fit$sigma2, fit$diagnostics$max_lambda))
    sure_paths[[length(sure_paths) + 1L]] <<- data.frame(
      fixture = label, method = method, row = seq_len(nrow(fit$sure_path)),
      fit$sure_path)
  }
  chosen <- match(fits$sure$gamma, fits$sure$sure_path$gamma)
  minimizer <- match(fits$sure_min$gamma, fits$sure_min$sure_path$gamma)
  if (!(chosen < minimizer)) {
    stop(label, ": the one-SE rule no longer picks a smaller gamma than the minimizer.")
  }
  cat(sprintf("SURE fixture %s: one-SE rule picks grid value %d of %d (gamma %.6g), minimizer %d (gamma %.6g)\n",
              label, chosen, nrow(fits$sure$sure_path), fits$sure$gamma,
              minimizer, fits$sure_min$gamma))
}

# (a) 40 scalar estimates with standard errors, true values in four groups.
set.seed(112)
truth <- rep(c(-1, 0, 1, 2), each = 10)
se <- num(runif(40, 0.2, 0.45), 3)
b <- num(truth + se * rnorm(40), 4)
fits <- list()
for (method in methods) {
  fits[[method]] <- checked_sure(ewgroup::ewgroup(b, se = se, gamma = method),
                                 b, se^2, 1, method, paste("scalar", method))
}
record_sure("scalar", fits)
sure_data <- data.frame(cell = seq_along(b), b = b, se = se)
for (method in methods) sure_data[[paste0("theta1_", method)]] <- fits[[method]]$theta
write_csv(sure_data, "reference_sure_scalar.csv")

# (b) 36 pairs of estimates in three groups, with full 2 x 2 covariances.
set.seed(218)
centers <- rbind(c(-1, 0.5), c(0, -0.5), c(1, 0.5))
type <- rep(1:3, each = 12)
S2 <- lapply(1:36, function(j) {
  v <- runif(2, .05, .15)
  r <- runif(1, -.5, .5)
  num(matrix(c(v[1], r * sqrt(v[1] * v[2]), r * sqrt(v[1] * v[2]), v[2]), 2), 5)
})
B2 <- num(t(sapply(1:36, function(j) {
  centers[type[j], ] + as.numeric(t(chol(S2[[j]])) %*% rnorm(2))
})), 4)
fits <- list()
for (method in methods) {
  fits[[method]] <- checked_sure(ewgroup::ewgroup(B2, S2, gamma = method),
                                 B2, S2, 1, method, paste("vector", method))
}
record_sure("vector", fits)
sure_data <- data.frame(cell = 1:36, b1 = B2[, 1], b2 = B2[, 2],
                        s11 = vapply(S2, function(x) x[1, 1], numeric(1)),
                        s12 = vapply(S2, function(x) x[1, 2], numeric(1)),
                        s21 = vapply(S2, function(x) x[2, 1], numeric(1)),
                        s22 = vapply(S2, function(x) x[2, 2], numeric(1)))
for (method in methods) for (k in 1:2) {
  sure_data[[paste0("theta", k, "_", method)]] <- fits[[method]]$theta[, k]
}
write_csv(sure_data, "reference_sure_vector.csv")

# (c) Raw data: 30 cells of 10 observations, three types of cells that differ
# in the constant or in the slope on x. R's ewgroup_lm() puts the intercept
# first; Stata puts _cons last, so theta1 is the slope and theta2 the constant.
set.seed(314)
group <- rep(1:30, each = 10)
type <- (1:30 - 1) %% 3 + 1
x <- num(rnorm(300), 3)
y <- num(c(0, 1, 0)[type][group] + c(0.5, 0.5, 1.5)[type][group] * x + rnorm(300), 3)
raw_sure <- data.frame(row_id = seq_along(y), group = group, x = x, y = y)
cr <- cell_regressions(y, cbind(x, 1), group)
fits <- list()
for (method in methods) {
  fit <- checked_sure(ewgroup::ewgroup(cr$B, cr$S, sigma2 = cr$sigma2, gamma = method),
                      cr$B, cr$S, cr$sigma2, method, paste("raw", method))
  lm_fit <- ewgroup::ewgroup_lm(y ~ x, data = raw_sure, group = group, gamma = method)
  agree(lm_fit$theta[, c("x", "(Intercept)")], fit$theta, paste("raw", method, "ewgroup_lm theta"))
  agree(lm_fit$gamma, fit$gamma, paste("raw", method, "ewgroup_lm gamma"))
  agree(lm_fit$sigma2, cr$sigma2, paste("raw", method, "ewgroup_lm sigma2"))
  fits[[method]] <- fit
}
record_sure("raw", fits)
for (method in methods) for (k in 1:2) {
  raw_sure[[paste0("theta", k, "_", method)]] <- fits[[method]]$theta[group, k]
}
write_csv(raw_sure, "reference_sure_raw.csv")
write_csv(do.call(rbind, sure_scalars), "reference_sure_scalars.csv")
write_csv(do.call(rbind, sure_paths), "reference_sure_path.csv")

cat("Fixtures checked against the installed R package and the paper's equations; written to ",
    normalizePath(out_dir), "\n", sep = "")
