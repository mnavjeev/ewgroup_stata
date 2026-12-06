*! version 0.3.0 06dec2026
version 16.0

// Drop old copies of these functions if the file is run again in the same
// session (for example after an update).
capture mata: mata drop _ewgroup_version()
capture mata: mata drop _ewgroup_core_compute()
capture mata: mata drop _ewgroup_core_stata()
capture mata: mata drop _ewgroup_raw_stata()
capture mata: mata drop _ewgroup_unflatten()
capture mata: mata drop _ewgroup_flatten()
capture mata: mata drop _ewgroup_trace()
capture mata: mata drop _ewgroup_sym()
capture mata: mata drop _ewgroup_check_inverse()
capture mata: mata drop _ewgroup_max_lambda()
capture mata: mata drop _ewgroup_make_sigma_flat()
capture mata: mata drop _ewgroup_store_scalar()
capture mata: mata drop _ewgroup_default_cgrid()
capture mata: mata drop _ewgroup_select()
capture mata: mata drop _ewgroup_grid()
capture mata: mata drop _ewgroup_ratio_terms()
capture mata: mata drop ewgroup_fit()

mata:

// Everything produced by one fit of the estimator.
struct ewgroup_fit {
    real matrix theta
    real matrix tilde
    real matrix weights
    real matrix adjustment
    real colvector trace_terms
    real colvector derivative_trace
    real colvector trace_sigma
    real scalar alpha
    real scalar alpha_unconstrained
    real scalar gamma
    real scalar sigma2
    real scalar sure_A
    real scalar sure_D
    real scalar max_lambda
    real scalar naive_risk
    real scalar risk_ratio
}

// Symmetric part of A.
real matrix _ewgroup_sym(real matrix A)
{
    return(A / 2 + A' / 2)
}

real scalar _ewgroup_trace(real matrix A)
{
    return(trace(A))
}

// Covariance matrices are stored one per row, d*d entries in row order.
// rowshape() fills by rows, so these two functions are inverses.
real matrix _ewgroup_unflatten(real rowvector x, real scalar d)
{
    return(rowshape(x, d))
}

real rowvector _ewgroup_flatten(real matrix A)
{
    return(rowshape(A, 1))
}

// Inverse of a matrix that must be positive definite. cholinv() returns
// missing values instead of a generalized inverse when it is not.
real matrix _ewgroup_check_inverse(real matrix A, string scalar message)
{
    real matrix inverse

    inverse = cholinv(_ewgroup_sym(A))
    if (hasmissing(inverse)) {
        errprintf("{p 0 4 2}%s{p_end}\n", message)
        exit(506)
    }
    return(inverse)
}

// Store a value in a Stata scalar when a name is given.
void _ewgroup_store_scalar(string scalar name, real scalar value)
{
    if (strlen(name) > 0) {
        st_numscalar(name, value)
    }
}

// Put covariance input in the common format: one row per cell holding the
// d x d matrix in row order. covtype is 1 (scalar), 2 (diagonal entries only)
// or 3 (all d*d entries).
real matrix _ewgroup_make_sigma_flat(real matrix Sin, real scalar d,
                                     real scalar covtype)
{
    real scalar r
    real matrix Sflat

    if (d < 1 | d != floor(d) | !anyof((1, 2, 3), covtype)) {
        errprintf("{p 0 4 2}invalid covariance dimensions or covariance type{p_end}\n")
        exit(503)
    }
    if ((covtype == 1 & (d != 1 | cols(Sin) != 1)) |
        (covtype == 2 & cols(Sin) != d) |
        (covtype == 3 & cols(Sin) != d*d)) {
        errprintf("{p 0 4 2}covariance dimensions do not match beta estimates{p_end}\n")
        exit(503)
    }
    // Preserve full entries: validation must see any asymmetry before
    // roundoff-level symmetrization is allowed.
    if (covtype != 2) return(Sin)
    Sflat = J(rows(Sin), d*d, 0)
    for (r = 1; r <= d; r++) {
        Sflat[., (r-1)*d+r] = Sin[., r]
    }
    return(Sflat)
}

// The estimator for one value of gamma (gamma missing means the rule of thumb
// factor / (d * max_j lambda_max)). B holds one row of estimates per cell and
// Sflat the matching covariance matrices. Notation follows the paper: for a
// target cell j and every cell k,
//   scores[k, .]  = g_jk' = (Omega_k (b_k - b_j) / sigma2)'
//   w             = normalized weights w_jk
//   N             = sum_k w_jk (b_k - b_j),  H = (I - Gamma_j)^(-1)
//   s             = H N, so that tilde_j = b_j + s
//   trace_terms[j] = tr(Sigma_j (P_j - I)), P_j = d tilde_j / d b_j
// A = sum_j ||s_j||^2, D = sigma2 * sum_j trace_terms[j], and alpha minimizes
// SURE = alpha^2 A + 2 alpha D + sigma2 sum_j tr(Sigma_j) over [0, 1].
struct ewgroup_fit scalar _ewgroup_core_compute(real matrix B,
                                                real matrix Sflat,
                                                real scalar covtype,
                                                real scalar sigma2,
                                                real scalar gamma,
                                                real scalar factor,
                                                real scalar want_weights)
{
    struct ewgroup_fit scalar fit
    real scalar Jn, d, j, k, is_diagonal, scale_S, max_lambda, tol
    real scalar rowsum_w, trace_update, adjustment_scale, norm_scaled
    real scalar trace_scale, trace_sum_scaled, log_A, log_abs_D, log_ratio
    real scalar sigma_scale, sigma_sum_scaled, a_ratio, d_ratio
    real matrix Id, S, S_work, eigenvectors, Omega, H, Sigma_H, Q, contraction
    real matrix Cflat, Omega_flat, Sdiag, Cdiag, Odiag, Ksum
    real matrix diff, scores, corrected_diff, centered_scores, adjustment
    real rowvector evals, N, s, score_bar, h, sigma_h
    real colvector logw, w, trace_terms, trace_sigma

    Jn = rows(B)
    d = cols(B)
    if (Jn < 1 | d < 1) {
        errprintf("{p 0 4 2}beta estimates must have at least one row and one column{p_end}\n")
        exit(198)
    }
    if (rows(Sflat) != Jn | cols(Sflat) != d*d |
        !anyof((1, 2, 3), covtype) | (covtype == 1 & d != 1)) {
        errprintf("{p 0 4 2}covariance dimensions do not match beta estimates{p_end}\n")
        exit(503)
    }
    if (hasmissing(B) | hasmissing(Sflat)) {
        errprintf("{p 0 4 2}beta estimates and covariances must be finite{p_end}\n")
        exit(198)
    }
    if (sigma2 <= 0 | missing(sigma2) | factor <= 0 | missing(factor)) {
        errprintf("{p 0 4 2}sigma2 and factor must be positive finite scalars{p_end}\n")
        exit(198)
    }
    // Check byte-count arithmetic before an optional quadratic allocation.
    // Allocation failures below this limit are reported by Mata itself.
    if (want_weights & Jn*Jn > (2^53-1)/8) {
        errprintf("{p 0 4 2}requested weights matrix is too large; omit weight outputs{p_end}\n")
        exit(3900)
    }

    Id = I(d)
    S_work = Sflat
    Sdiag = J(Jn, d, 0)
    trace_sigma = J(Jn, 1, 0)
    max_lambda = 0
    is_diagonal = 1
    tol = sqrt(epsilon(1))
    // Validate covariance matrices in their own units, so a change of units
    // cannot hide asymmetry or negative eigenvalues behind an absolute cutoff.
    for (k = 1; k <= Jn; k++) {
        S = _ewgroup_unflatten(S_work[k, .], d)
        scale_S = max(abs(S))
        if (scale_S > 0) {
            if (max(abs(S/scale_S - S'/scale_S)) > tol) {
                errprintf("{p 0 4 2}the covariance matrix in sigma() must be symmetric (cell %g of the estimation sample){p_end}\n", k)
                exit(506)
            }
            S = _ewgroup_sym(S)
        }
        if (sum(abs(S - diag(diagonal(S)))) == 0) {
            if (min(diagonal(S)) < 0) {
                errprintf("{p 0 4 2}sigma() contains a negative variance (cell %g of the estimation sample){p_end}\n", k)
                exit(506)
            }
            max_lambda = max((max_lambda, max(diagonal(S))))
        }
        else {
            is_diagonal = 0
            symeigensystem(S/scale_S, eigenvectors, evals)
            if (hasmissing(evals) | min(evals) < -tol) {
                errprintf("{p 0 4 2}the covariance matrix of cell %g of the estimation sample must be positive semidefinite; check sigma(){p_end}\n", k)
                exit(506)
            }
            // Remove only negative eigenvalues within roundoff tolerance.
            if (min(evals) < 0) {
                evals = evals :* (evals :> 0)
                S = _ewgroup_sym(eigenvectors * diag(evals) * eigenvectors') * scale_S
            }
            max_lambda = max((max_lambda, max(evals)*scale_S))
        }
        S_work[k, .] = _ewgroup_flatten(S)
        Sdiag[k, .] = diagonal(S)'
        trace_sigma[k] = sum(Sdiag[k, .])
    }
    if (hasmissing(trace_sigma) | missing(max_lambda)) {
        errprintf("{p 0 4 2}covariance magnitudes exceed finite numerical range{p_end}\n")
        exit(430)
    }
    if (missing(gamma)) {
        // The rule gives gamma * max_lambda = factor / d, which must be below 1.
        if (factor >= d) {
            errprintf("{p 0 4 2}factor() must be less than the number of coefficients per cell (%g){p_end}\n", d)
            exit(198)
        }
        if (max_lambda <= 0) {
            errprintf("{p 0 4 2}all covariances are zero, so gamma cannot be set from them; specify gamma(#), or gammagrid() with gamma(sure) or gamma(sure_min){p_end}\n")
            exit(198)
        }
        gamma = (factor/d)/max_lambda
    }
    if (gamma <= 0 | missing(gamma)) {
        errprintf("{p 0 4 2}gamma must be a positive finite scalar{p_end}\n")
        exit(198)
    }
    if (gamma*max_lambda >= 1) {
        errprintf("{p 0 4 2}gamma = %g is too large; it must be below %g, which is 1/lambda_max (see help ewgroup){p_end}\n",
            gamma, 1/max_lambda)
        exit(198)
    }

    // Cache all candidate covariance transforms once. All paths process one
    // target row at a time; full weights are the only quadratic allocation.
    if (is_diagonal) {
        Cdiag = gamma * Sdiag
        Odiag = gamma :/ (1 :- Cdiag)
        if (hasmissing(Odiag)) {
            errprintf("{p 0 4 2}covariance transform exceeds finite numerical range{p_end}\n")
            exit(430)
        }
    }
    else {
        // (X * Ksum)[., r] adds up columns (r-1)*d+1, ..., r*d of X.
        Ksum = I(d) # J(d, 1, 1)
        Cflat = gamma * S_work
        Omega_flat = J(Jn, d*d, 0)
        for (k = 1; k <= Jn; k++) {
            S = _ewgroup_unflatten(Cflat[k, .], d)
            Omega = gamma * _ewgroup_check_inverse(Id - S,
                "encountered non-invertible distance matrix")
            if (hasmissing(Omega)) {
                errprintf("{p 0 4 2}covariance transform exceeds finite numerical range{p_end}\n")
                exit(430)
            }
            Omega_flat[k, .] = _ewgroup_flatten(Omega)
        }
    }
    adjustment = J(Jn, d, 0)
    trace_terms = J(Jn, 1, 0)
    if (want_weights) fit.weights = J(Jn, Jn, .)
    else fit.weights = J(0, 0, .)

    // Mata's normal break-key processing remains active in these loops.
    for (j = 1; j <= Jn; j++) {
        diff = B :- B[j, .]
        if (is_diagonal) scores = (diff :* Odiag) / sigma2
        // Row k of scores is (Omega_k (b_k - b_j))' / sigma2.
        else scores = ((Omega_flat :* J(1, d, diff)) * Ksum) / sigma2
        contraction = diff :* scores
        // Mata reductions omit missing entries; reject overflow before reducing.
        if (hasmissing(contraction) | hasmissing(scores)) {
            errprintf("{p 0 4 2}distances exceed finite numerical range; rescale inputs{p_end}\n")
            exit(430)
        }
        logw = -0.5 * rowsum(contraction)
        if (hasmissing(logw)) {
            errprintf("{p 0 4 2}distances exceed finite numerical range; rescale inputs{p_end}\n")
            exit(430)
        }
        w = exp(logw :- max(logw))
        rowsum_w = sum(w)
        if (rowsum_w <= 0 | missing(rowsum_w)) {
            errprintf("{p 0 4 2}encountered invalid exponential weights{p_end}\n")
            exit(430)
        }
        w = w / rowsum_w
        if (want_weights) fit.weights[j, .] = w'

        // Accumulate differences, avoiding cancellation between two large means.
        N = w' * diff
        score_bar = w' * scores
        if (is_diagonal) {
            h = 1 :/ (1 :- w' * Cdiag)
            s = N :* h
            sigma_h = Sdiag[j, .] :* h
            corrected_diff = diff + Cdiag :* s
            if (hasmissing(corrected_diff) | hasmissing(sigma_h)) {
                errprintf("{p 0 4 2}smoothing exceeds finite numerical range; rescale inputs{p_end}\n")
                exit(430)
            }
            centered_scores = scores :- score_bar
            contraction = (w :* centered_scores) :* corrected_diff
            if (hasmissing(centered_scores) | hasmissing(contraction)) {
                errprintf("{p 0 4 2}SURE contraction exceeds finite numerical range; rescale inputs{p_end}\n")
                exit(430)
            }
            // Contract a displacement with a score before multiplying by a
            // covariance. This intermediate is dimensionless even in extreme units.
            contraction = sigma_h :* (colsum(contraction) :- (1-w[j]))
            if (hasmissing(contraction)) {
                errprintf("{p 0 4 2}SURE exceeds finite numerical range; rescale inputs{p_end}\n")
                exit(430)
            }
            trace_update = sum(contraction)
        }
        else {
            H = _ewgroup_check_inverse(Id - _ewgroup_unflatten(w' * Cflat, d),
                "encountered non-invertible debiasing matrix")
            s = (H * N')'
            // Row k of corrected_diff is (b_k - b_j + C_k s)'.
            corrected_diff = diff + Cflat * (I(d) # s')
            Sigma_H = _ewgroup_unflatten(S_work[j, .], d) * H
            centered_scores = scores :- score_bar
            if (hasmissing(corrected_diff) | hasmissing(Sigma_H) | hasmissing(centered_scores)) {
                errprintf("{p 0 4 2}smoothing exceeds finite numerical range; rescale inputs{p_end}\n")
                exit(430)
            }
            Q = corrected_diff' * (w :* centered_scores) - (1-w[j])*Id
            contraction = Sigma_H * Q
            if (hasmissing(Q) | hasmissing(contraction)) {
                errprintf("{p 0 4 2}SURE contraction exceeds finite numerical range; rescale inputs{p_end}\n")
                exit(430)
            }
            trace_update = _ewgroup_trace(contraction)
        }
        if (hasmissing(s) | missing(trace_update)) {
            errprintf("{p 0 4 2}smoothing or SURE exceeds finite numerical range; rescale inputs{p_end}\n")
            exit(430)
        }
        adjustment[j, .] = s
        trace_terms[j] = trace_update
    }

    // Evaluate the SURE ratio on a logarithmic scale. Diagnostics may underflow
    // to zero (or overflow to Stata missing) without changing the finite blend.
    adjustment_scale = max(abs(adjustment))
    trace_scale = max(abs(trace_terms))
    fit.sure_A = 0
    fit.sure_D = 0
    fit.alpha_unconstrained = 0
    fit.alpha = 0
    if (trace_scale > 0) {
        trace_sum_scaled = sum(trace_terms / trace_scale)
        if (trace_sum_scaled != 0) {
            log_abs_D = log(sigma2) + log(trace_scale) + log(abs(trace_sum_scaled))
            fit.sure_D = sign(trace_sum_scaled) * exp(log_abs_D)
        }
    }
    else trace_sum_scaled = 0
    if (adjustment_scale > 0) {
        norm_scaled = sum((adjustment / adjustment_scale):^2)
        log_A = 2*log(adjustment_scale) + log(norm_scaled)
        fit.sure_A = exp(log_A)
        if (trace_sum_scaled != 0) {
            log_ratio = log_abs_D - log_A
            fit.alpha_unconstrained = -sign(trace_sum_scaled)*exp(log_ratio)
            if (trace_sum_scaled < 0) {
                fit.alpha = (log_ratio >= 0 ? 1 : exp(log_ratio))
            }
        }
    }
    // Estimated risk of theta relative to the cell-by-cell estimates:
    // 1 + (alpha^2 A + 2 alpha D) / R0, where R0 = sigma2 * sum_j tr(Sigma_j)
    // is the risk of the cell-by-cell estimates. Built from scaled pieces so
    // that extreme units cannot overflow it. Missing if every Sigma_j is zero.
    fit.naive_risk = sigma2 * sum(trace_sigma)
    fit.risk_ratio = .
    sigma_scale = max(trace_sigma)
    if (sigma_scale > 0) {
        sigma_sum_scaled = sum(trace_sigma / sigma_scale)
        a_ratio = 0
        if (adjustment_scale > 0) {
            a_ratio = exp(log_A - log(sigma2) - log(sigma_scale) - log(sigma_sum_scaled))
        }
        d_ratio = trace_sum_scaled * (trace_scale / sigma_scale) / sigma_sum_scaled
        fit.risk_ratio = 1 + fit.alpha * (fit.alpha * a_ratio + 2 * d_ratio)
    }
    fit.theta = B + fit.alpha * adjustment
    fit.tilde = B + adjustment
    fit.derivative_trace = trace_sigma + trace_terms
    if (hasmissing(fit.theta) | hasmissing(fit.tilde) | hasmissing(fit.derivative_trace)) {
        errprintf("{p 0 4 2}estimates or derivatives exceed finite numerical range; rescale inputs{p_end}\n")
        exit(430)
    }
    fit.trace_sigma = trace_sigma
    fit.adjustment = adjustment
    fit.trace_terms = trace_terms
    fit.gamma = gamma
    fit.sigma2 = sigma2
    fit.max_lambda = max_lambda
    return(fit)
}

// Default SURE grid for gamma, written as c = gamma * max_j lambda_max(Sigma_j):
// 20 values evenly spaced on the log scale from 0.005 to 0.9. The R package
// uses the same grid.
real rowvector _ewgroup_default_cgrid()
{
    return(exp(log(0.005) :+ (0..19) * ((log(0.9) - log(0.005)) / 19)))
}

// Read a list of gamma values passed from Stata as a string. Returns an empty
// row vector when the string is empty.
real rowvector _ewgroup_grid(string scalar values)
{
    if (strlen(strtrim(values)) == 0) return(J(1, 0, .))
    return(strtoreal(tokens(values)))
}

// Per-cell contributions to the SURE risk ratio; they add up to risk_ratio - 1.
// Built from scaled pieces like risk_ratio. Missing if every Sigma_j is zero.
real colvector _ewgroup_ratio_terms(struct ewgroup_fit scalar fit)
{
    real scalar sigma_sum, scale, a
    real colvector norm

    sigma_sum = sum(fit.trace_sigma)
    if (sigma_sum <= 0 | missing(sigma_sum)) return(J(rows(fit.trace_terms), 1, .))
    scale = max(abs(fit.adjustment))
    a = 0
    norm = J(rows(fit.adjustment), 1, 0)
    if (scale > 0) {
        a = exp(2*log(scale) - log(fit.sigma2) - log(sigma_sum))
        norm = rowsum((fit.adjustment / scale):^2)
    }
    return(fit.alpha * (fit.alpha * a * norm + 2 * fit.trace_terms / sigma_sum))
}

// Choose gamma and fit the estimator. method is
//   0  a fixed gamma
//   1  the rule of thumb factor / (d * max_j lambda_max(Sigma_j))
//   2  SURE with the one-standard-error rule
//   3  the minimizer of SURE
// For 2 and 3, SURE (with its own best alpha) is computed at each value of
// grid, or of the default grid when grid is empty. Method 3 keeps the
// minimizer (the smallest gamma if several tie). Method 2 keeps the smallest
// gamma whose risk ratio is within one standard error of the minimum; the
// standard error of the difference is sqrt(J) times the standard deviation of
// the per-cell differences. path receives one row per grid value: gamma,
// alpha, risk_ratio and that standard error.
struct ewgroup_fit scalar _ewgroup_select(real matrix B,
                                          real matrix Sflat,
                                          real scalar covtype,
                                          real scalar sigma2,
                                          real scalar method,
                                          real scalar gamma,
                                          real scalar factor,
                                          real rowvector grid,
                                          real scalar want_weights,
                                          real matrix path)
{
    struct ewgroup_fit scalar fit
    real rowvector candidates
    real matrix T
    real colvector dlt
    real scalar g, G, crit, best_crit, best_g, chosen, se

    path = J(0, 4, .)
    if (method == 0) {
        return(_ewgroup_core_compute(B, Sflat, covtype, sigma2, gamma, factor,
            want_weights))
    }
    if (method == 1) {
        return(_ewgroup_core_compute(B, Sflat, covtype, sigma2, ., factor,
            want_weights))
    }
    if (method != 2 & method != 3) {
        errprintf("{p 0 4 2}invalid gamma method{p_end}\n")
        exit(198)
    }

    if (cols(grid) == 0) {
        // A rule-of-thumb fit checks the inputs and gives max_j lambda_max.
        fit = _ewgroup_core_compute(B, Sflat, covtype, sigma2, ., 0.2, 0)
        candidates = _ewgroup_default_cgrid() / fit.max_lambda
    }
    else {
        if (hasmissing(grid) | min(grid) <= 0) {
            errprintf("{p 0 4 2}gammagrid() must contain positive numbers{p_end}\n")
            exit(198)
        }
        candidates = uniqrows(grid')'
    }

    G = cols(candidates)
    path = J(G, 4, .)
    T = J(rows(B), G, .)
    best_g = 0
    best_crit = .
    for (g = 1; g <= G; g++) {
        fit = _ewgroup_core_compute(B, Sflat, covtype, sigma2, candidates[g],
            factor, 0)
        path[|g, 1 \ g, 3|] = (candidates[g], fit.alpha, fit.risk_ratio)
        if (method == 2) T[., g] = _ewgroup_ratio_terms(fit)
        crit = fit.risk_ratio
        if (missing(crit)) crit = fit.alpha * (fit.alpha * fit.sure_A + 2 * fit.sure_D)
        if (!missing(crit) & (best_g == 0 | crit < best_crit)) {
            best_g = g
            best_crit = crit
        }
    }
    if (best_g == 0) {
        errprintf("{p 0 4 2}SURE could not be evaluated on the gamma grid; rescale inputs{p_end}\n")
        exit(430)
    }

    chosen = best_g
    if (method == 2 & rows(B) > 1 & !hasmissing(T) & !hasmissing(path[., 3])) {
        for (g = 1; g <= G; g++) {
            dlt = T[., g] - T[., best_g]
            se = sqrt(rows(B) * variance(dlt))
            path[g, 4] = se
            if (path[g, 3] <= path[best_g, 3] + se & candidates[g] < candidates[chosen]) {
                chosen = g
            }
        }
    }
    // Refit at the chosen value, with weights if they were requested.
    return(_ewgroup_core_compute(B, Sflat, covtype, sigma2, candidates[chosen],
        factor, want_weights))
}

// Adapter used by ewgroup_core.ado. It reads cell-level estimates from the
// Stata data set, calls the core estimator, writes optional output variables,
// and stores requested matrices/scalars back in Stata.
void _ewgroup_core_stata(string scalar bvars,
                         string scalar sigvars,
                         string scalar tousevar,
                         real scalar sigma2,
                         real scalar method,
                         real scalar gamma,
                         real scalar factor,
                         string scalar grid_values,
                         real scalar covtype,
                         string scalar theta_vars,
                         string scalar tilde_vars,
                         string scalar weight_vars,
                         string scalar theta_mat,
                         string scalar tilde_mat,
                         string scalar weights_mat,
                         string scalar deriv_mat,
                         string scalar alpha_s,
                         string scalar alpha_u_s,
                         string scalar gamma_s,
                         string scalar sure_A_s,
                         string scalar sure_D_s,
                         string scalar max_lambda_s,
                         string scalar risk_ratio_s,
                         string scalar path_mat)
{
    struct ewgroup_fit scalar fit
    real colvector idx
    real matrix B, Sin, Sflat, path

    // `st_data()` reads variables from the Stata data set into Mata. `idx`
    // selects only observations marked for use by the ado wrapper.
    idx = selectindex(st_data(., tousevar) :!= 0)
    B = st_data(idx, tokens(bvars))
    Sin = st_data(idx, tokens(sigvars))

    // Convert the covariance variables to the common flattened matrix format.
    Sflat = _ewgroup_make_sigma_flat(Sin, cols(B), covtype)

    // Run the estimator. We request weights if either output variables or a
    // returned matrix need them.
    fit = _ewgroup_select(
        B,
        Sflat,
        covtype,
        sigma2,
        method,
        gamma,
        factor,
        _ewgroup_grid(grid_values),
        strlen(weight_vars) > 0 | strlen(weights_mat) > 0,
        path
    )

    // Write optional generated variables back into the Stata data set.
    if (strlen(theta_vars) > 0) {
        st_store(idx, tokens(theta_vars), fit.theta)
    }
    if (strlen(tilde_vars) > 0) {
        st_store(idx, tokens(tilde_vars), fit.tilde)
    }
    if (strlen(weight_vars) > 0) {
        st_store(idx, tokens(weight_vars), fit.weights)
    }

    // Store optional matrices for return results.
    if (strlen(theta_mat) > 0) {
        st_matrix(theta_mat, fit.theta)
    }
    if (strlen(tilde_mat) > 0) {
        st_matrix(tilde_mat, fit.tilde)
    }
    if (strlen(weights_mat) > 0) {
        st_matrix(weights_mat, fit.weights)
    }
    if (strlen(deriv_mat) > 0) {
        st_matrix(deriv_mat, fit.derivative_trace)
    }

    // Store scalar return values. Empty scalar names are ignored by
    // _ewgroup_store_scalar().
    _ewgroup_store_scalar(alpha_s, fit.alpha)
    _ewgroup_store_scalar(alpha_u_s, fit.alpha_unconstrained)
    _ewgroup_store_scalar(gamma_s, fit.gamma)
    _ewgroup_store_scalar(sure_A_s, fit.sure_A)
    _ewgroup_store_scalar(sure_D_s, fit.sure_D)
    _ewgroup_store_scalar(max_lambda_s, fit.max_lambda)
    _ewgroup_store_scalar(risk_ratio_s, fit.risk_ratio)
    if (strlen(path_mat) > 0 & rows(path) > 0) st_matrix(path_mat, path)
}

// Adapter used by ewgroup.ado. It starts from raw observations, estimates one
// regression inside each group, builds the covariance inputs, then calls the
// same core estimator used by ewgroup_core.ado.
void _ewgroup_raw_stata(string scalar depvar,
                        string scalar xvars,
                        string scalar groupvar,
                        string scalar tousevar,
                        real scalar noconstant,
                        real scalar sigma2_arg,
                        real scalar method,
                        real scalar gamma,
                        real scalar factor,
                        string scalar grid_values,
                        string scalar theta_vars,
                        string scalar tilde_vars,
                        string scalar theta_mat,
                        string scalar beta_mat,
                        string scalar tilde_mat,
                        string scalar cells_mat,
                        string scalar ncell_mat,
                        string scalar deriv_mat,
                        string scalar alpha_s,
                        string scalar alpha_u_s,
                        string scalar gamma_s,
                        string scalar sigma2_s,
                        string scalar sure_A_s,
                        string scalar sure_D_s,
                        string scalar max_lambda_s,
                        string scalar J_s,
                        string scalar risk_ratio_s,
                        string scalar path_mat)
{
    struct ewgroup_fit scalar fit
    real colvector idx, y, g, cells, ord, e, e2, cell_n, ycell, rdiag
    real matrix X, X0, Xcell, panels, B, Sflat, H, Q1, R1, Rinv, meat, Sigma
    real matrix output, path
    real rowvector xmax, xscale, bscaled, tau, q, qinv
    real scalar N, Jn, d, j, k, sigma2, covtype
    string scalar group_label_name, cell_label
    string rowvector xnames

    // Read the selected observations from Stata into Mata.
    idx = selectindex(st_data(., tousevar) :!= 0)
    y = st_data(idx, depvar)
    g = st_data(idx, groupvar)
    N = rows(y)

    if (N < 1) {
        errprintf("{p 0 4 2}no observations{p_end}\n")
        exit(2000)
    }

    // Build the regression design matrix X. With no covariates, X is just a
    // column of ones so each cell estimate is a mean. With covariates, append a
    // column of ones unless noconstant was requested. xnames holds the
    // coefficient names in the same order, for error messages.
    if (strlen(xvars) == 0) {
        if (noconstant) {
            errprintf("{p 0 4 2}noconstant is not allowed when no covariates are specified{p_end}\n")
            exit(198)
        }
        X = J(N, 1, 1)
        xnames = "_cons"
    }
    else {
        X0 = st_data(idx, tokens(xvars))
        xnames = tokens(xvars)
        if (noconstant) {
            X = X0
        }
        else {
            X = X0, J(N, 1, 1)
            xnames = xnames, "_cons"
        }
    }

    d = cols(X)
    // Factor the columns in R's order, the constant first, so that the
    // collinearity test and the regressor it names match ewgroup_lm().
    // X[., q] is that order, and qinv = invorder(q) undoes it.
    q = 1..d
    if (!noconstant & d > 1) q = (d, (1..(d - 1)))
    qinv = invorder(q)

    // Identify the unique cells and choose sigma2. If the user did not provide
    // sigma2, use J/N, matching the package's default for the raw-data command.
    // Sort only Mata copies. idx retains each observation's original Stata
    // row, and panel boundaries avoid rescanning the dataset for every cell.
    ord = order(g, 1)
    idx = idx[ord]
    y = y[ord]
    g = g[ord]
    X = X[ord, .]
    panels = panelsetup(g, 1)
    cells = g[panels[., 1]]
    Jn = rows(cells)
    if (sigma2_arg > 0 & !missing(sigma2_arg)) {
        sigma2 = sigma2_arg
    }
    else {
        sigma2 = Jn / N
    }

    B = J(Jn, d, .)
    Sflat = J(Jn, d * d, .)
    cell_n = J(Jn, 1, 0)
    group_label_name = st_varvaluelabel(groupvar)

    // Least squares in each cell by Householder QR, X[., q] = Q1 R1, on
    // columns scaled to unit length; both outputs are then put back in the
    // order of xnames and in the original units. The HC0 covariance
    // (X'X)^-1 X'diag(e^2)X (X'X)^-1 equals R1^-1 Q1'diag(e^2)Q1 R1^-T. The
    // column order and the collinearity rule are those of R's qr() in
    // ewgroup_lm(), so both versions apply the same test.
    for (j = 1; j <= Jn; j++) {
        cell_label = ""
        if (strlen(group_label_name) > 0) cell_label = st_vlmap(group_label_name, cells[j])
        if (strlen(cell_label) == 0) cell_label = strtrim(strofreal(cells[j], "%18.0g"))
        cell_n[j] = panels[j, 2] - panels[j, 1] + 1
        if (cell_n[j] <= d) {
            errprintf("{p 0 4 2}cell %g (group %s) has %g observation%s for %g coefficients; it needs more observations than coefficients{p_end}\n",
                j, cell_label, cell_n[j], (cell_n[j] == 1 ? "" : "s"), d)
            exit(2001)
        }
        Xcell = panelsubmatrix(X, j, panels)
        ycell = panelsubmatrix(y, j, panels)
        // Scale each column to unit length. Dividing by the largest absolute
        // value first keeps the squares from overflowing or underflowing.
        xmax = colmax(abs(Xcell))
        if (min(xmax) == 0) {
            k = min(selectindex(xmax :== 0))
            errprintf("{p 0 4 2}%s is zero for every observation in cell %g (group %s); drop the cell or the regressor{p_end}\n",
                xnames[k], j, cell_label)
            exit(506)
        }
        xscale = xmax :* sqrt(quadcolsum((Xcell :/ xmax):^2))
        if (hasmissing(xscale)) {
            errprintf("{p 0 4 2}regressors exceed finite numerical range in cell %g (group %s){p_end}\n", j, cell_label)
            exit(430)
        }
        Xcell = Xcell :/ xscale
        // hqrd() does not pivot, so |R1[k,k]| is the length of the part of
        // column q[k] not explained by the columns before it in R's order
        // (the constant first, then the regressors). Below 1e-7 counts as
        // collinear, as in R's qr() with its default tolerance.
        hqrd(Xcell[., q], H, tau, R1)
        rdiag = abs(diagonal(R1))
        if (min(rdiag) < 1e-7) {
            k = min(selectindex(rdiag :< 1e-7))
            errprintf("{p 0 4 2}regressors are collinear in cell %g (group %s): %s depends on the other regressors{p_end}\n",
                j, cell_label, xnames[q[k]])
            exit(506)
        }
        Q1 = hqrdq1(H, tau)
        Rinv = solveupper(R1, I(d))
        // Coefficients in the order of xnames.
        bscaled = (Rinv * quadcross(Q1, ycell))'
        bscaled = bscaled[qinv]
        B[j, .] = bscaled :/ xscale
        e = ycell - Xcell * bscaled'
        e2 = e:^2
        if (hasmissing(e) | hasmissing(e2)) {
            errprintf("{p 0 4 2}regression residuals exceed finite numerical range in cell %g (group %s){p_end}\n", j, cell_label)
            exit(430)
        }
        meat = quadcross(Q1, e2, Q1)
        Sigma = _ewgroup_sym(Rinv * meat * Rinv')
        Sigma = Sigma[qinv, qinv]
        Sigma = (Sigma :/ xscale :/ xscale') / sigma2
        if (hasmissing(B[j, .]) | hasmissing(Sigma)) {
            errprintf("{p 0 4 2}regression exceeds finite numerical range in cell %g (group %s){p_end}\n", j, cell_label)
            exit(430)
        }
        Sflat[j, .] = _ewgroup_flatten(_ewgroup_sym(Sigma))
    }

    // Raw-data estimates always produce scalar covariance input when d is one
    // and full covariance input when there is more than one coefficient.
    covtype = (d == 1 ? 1 : 3)
    fit = _ewgroup_select(B, Sflat, covtype, sigma2, method, gamma, factor,
        _ewgroup_grid(grid_values), 0, path)

    // Expand output using cached panel ranges and write to original row indices.
    // Allocate just one observation-level output at a time.
    if (strlen(theta_vars) > 0) {
        output = J(N, d, .)
        for (j = 1; j <= Jn; j++) {
            output[|panels[j, 1], 1 \ panels[j, 2], d|] =
                J(cell_n[j], 1, 1) * fit.theta[j, .]
        }
        st_store(idx, tokens(theta_vars), output)
    }
    if (strlen(tilde_vars) > 0) {
        output = J(N, d, .)
        for (j = 1; j <= Jn; j++) {
            output[|panels[j, 1], 1 \ panels[j, 2], d|] =
                J(cell_n[j], 1, 1) * fit.tilde[j, .]
        }
        st_store(idx, tokens(tilde_vars), output)
    }

    // Store result matrices requested by the ado wrapper.
    if (strlen(theta_mat) > 0) {
        st_matrix(theta_mat, fit.theta)
    }
    if (strlen(beta_mat) > 0) {
        st_matrix(beta_mat, B)
    }
    if (strlen(tilde_mat) > 0) {
        st_matrix(tilde_mat, fit.tilde)
    }
    if (strlen(cells_mat) > 0) {
        st_matrix(cells_mat, cells)
    }
    if (strlen(ncell_mat) > 0) {
        st_matrix(ncell_mat, cell_n)
    }
    if (strlen(deriv_mat) > 0) {
        st_matrix(deriv_mat, fit.derivative_trace)
    }

    // Store scalar results requested by the ado wrapper.
    _ewgroup_store_scalar(alpha_s, fit.alpha)
    _ewgroup_store_scalar(alpha_u_s, fit.alpha_unconstrained)
    _ewgroup_store_scalar(gamma_s, fit.gamma)
    _ewgroup_store_scalar(sigma2_s, sigma2)
    _ewgroup_store_scalar(sure_A_s, fit.sure_A)
    _ewgroup_store_scalar(sure_D_s, fit.sure_D)
    _ewgroup_store_scalar(max_lambda_s, fit.max_lambda)
    _ewgroup_store_scalar(J_s, Jn)
    _ewgroup_store_scalar(risk_ratio_s, fit.risk_ratio)
    if (strlen(path_mat) > 0 & rows(path) > 0) st_matrix(path_mat, path)
}

// Loader sentinel. The ado files reload this file unless the sentinel returns
// the current version. It is defined last, so it exists only if every function
// above compiled.
real scalar _ewgroup_version()
{
    return(300)
}

end
