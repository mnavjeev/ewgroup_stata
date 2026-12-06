# Deliberately small reference implementation of the paper's equations.
# It uses full matrices and solves, and is only used for small test fixtures.
paper_reference <- function(beta_hat, Sigma_hat, sigma2, gamma) {
  B <- as.matrix(beta_hat)
  J <- nrow(B)
  d <- ncol(B)
  S <- paper_covariances(Sigma_hat, J, d)
  Id <- diag(d)
  Omega <- lapply(S, function(s) gamma * solve(Id - gamma * s))
  W <- matrix(0, J, J)
  displacement <- matrix(0, J, d)
  P <- vector("list", J)
  trace <- numeric(J)
  for (j in seq_len(J)) {
    delta <- sweep(B, 2L, B[j, ], "-")
    scores <- t(matrix(vapply(seq_len(J), function(k) {
      as.numeric(Omega[[k]] %*% delta[k, ]) / sigma2
    }, numeric(d)), nrow = d, ncol = J))
    logits <- vapply(seq_len(J), function(k) {
      -as.numeric(crossprod(delta[k, ], Omega[[k]] %*% delta[k, ])) / (2 * sigma2)
    }, numeric(1L))
    w <- exp(logits - max(logits)); w <- w / sum(w)
    W[j, ] <- w
    Gamma <- Reduce(`+`, Map(function(wk, sk) gamma * wk * sk, w, S))
    H <- solve(Id - Gamma)
    move <- as.numeric(H %*% as.numeric(crossprod(w, delta)))
    displacement[j, ] <- move
    centered_score <- sweep(scores, 2L, as.numeric(crossprod(w, scores)), "-")
    update <- matrix(0, d, d)
    for (k in seq_len(J)) {
      update <- update + w[k] * tcrossprod(
        delta[k, ] + as.numeric(gamma * S[[k]] %*% move), centered_score[k, ])
    }
    P[[j]] <- Id - (1 - w[j]) * H + H %*% update
    trace[j] <- sum(diag(S[[j]] %*% P[[j]]))
  }
  trace_sigma <- vapply(S, function(s) sum(diag(s)), numeric(1L))
  A <- sum(displacement^2)
  D <- sigma2 * sum(trace - trace_sigma)
  au <- if (A == 0) 0 else -D / A
  alpha <- max(0, min(1, au))
  # SURE of theta relative to the risk R0 of the cell-by-cell estimates, and
  # each cell's contribution to risk_ratio - 1 (used by the one-SE rule).
  R0 <- sigma2 * sum(trace_sigma)
  cell_terms <- (alpha^2 * rowSums(displacement^2) +
                   2 * alpha * sigma2 * (trace - trace_sigma)) / R0
  list(theta = B + alpha * displacement, tilde = B + displacement,
       alpha = alpha, alpha_unconstrained = au, sure_A = A, sure_D = D,
       risk_ratio = 1 + (alpha^2 * A + 2 * alpha * D) / R0,
       cell_terms = cell_terms, weights = W, derivative = P,
       derivative_trace = trace)
}

paper_covariances <- function(Sigma_hat, J, d) {
  if (is.list(Sigma_hat)) return(Sigma_hat)
  if (length(dim(Sigma_hat)) == 3L) {
    return(lapply(seq_len(J), function(j) matrix(Sigma_hat[, , j], d, d)))
  }
  lapply(Sigma_hat, function(s) matrix(s, 1L, 1L))
}

# Choosing gamma by SURE, written out directly. SURE is evaluated at every grid
# value (by default 20 values of gamma * max_j lambda_max(Sigma_j), evenly
# spaced on the log scale from 0.005 to 0.9). "sure_min" keeps the minimizer;
# "sure" keeps the smallest gamma whose risk ratio is within one standard
# error of the minimum, the standard error being sqrt(J) times the standard
# deviation of the per-cell differences from the minimizer.
paper_sure <- function(beta_hat, Sigma_hat, sigma2, method, grid = NULL) {
  B <- as.matrix(beta_hat)
  J <- nrow(B)
  S <- paper_covariances(Sigma_hat, J, ncol(B))
  if (is.null(grid)) {
    lambda <- max(vapply(S, function(s) {
      max(eigen(s, symmetric = TRUE, only.values = TRUE)$values)
    }, numeric(1L)))
    grid <- exp(seq(log(0.005), log(0.9), length.out = 20L)) / lambda
  }
  grid <- sort(unique(grid))
  fits <- lapply(grid, function(g) paper_reference(B, S, sigma2, g))
  ratio <- vapply(fits, function(f) f$risk_ratio, numeric(1L))
  best <- which.min(ratio)
  se <- rep(NA_real_, length(grid))
  chosen <- best
  if (method == "sure" && J > 1L) {
    se <- vapply(fits, function(f) {
      sqrt(J) * stats::sd(f$cell_terms - fits[[best]]$cell_terms)
    }, numeric(1L))
    chosen <- min(which(ratio <= ratio[best] + se))
  }
  list(grid = grid, alpha = vapply(fits, function(f) f$alpha, numeric(1L)),
       risk_ratio = ratio, se = se, best = best, chosen = chosen,
       fit = fits[[chosen]])
}
