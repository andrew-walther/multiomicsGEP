# ============================================================
# Script: verify_omega_weight.R
# Purpose: Check weighted YFB coordinate optima against a direct objective.
# Author: Andrew Walther
# Created: 2026-12-06
# Dependencies: base R
# ============================================================

# Tiny posterior state ----
Y <- matrix(c(1, -2, 0.5, 2, 0, -1), 3, 2)
m_L <- c(0.4, -0.7, 0.2)
v_L <- c(0.10, 0.25, 0.15)
m_F <- c(0.35, -0.15)
v_F <- c(0.08, 0.12)
m_beta <- 0.6
v_beta <- 0.09
tau <- c(1.2, 0.85)
w <- c(0.6, 0.8, 0.4)
z <- c(0.5, -1.2, 0.3)
prior_var <- 1.3
omega <- 0.3
expr_weight <- 1 - omega
w_S <- omega * length(Y) / 2

# The Normal q variances and priors are held fixed, so the variable part of
# each KL is the squared posterior mean divided by twice the prior variance.
# Compute the surrogate from expectations of the original quadratic losses.
#' Evaluate the weighted objective up to a constant.
#' @param l,f,b Posterior means of L, F and beta.
#' @param precision Positive gene noise precisions.
#' @param X Cox design, either Y or its rank-r approximation.
#' @return Scalar weighted objective.
#' @examples
#' # objective(m_L, m_F, m_beta, tau)
objective <- function(l = m_L, f = m_F, b = m_beta, precision = tau, X = Y) {
  residual2 <- Y^2 - 2 * Y * tcrossprod(l, f) +
    tcrossprod(l^2 + v_L, f^2 + v_F)
  expression <- sum(nrow(Y) * log(precision) - precision * colSums(residual2)) / 2
  score <- drop(X %*% f)
  score2 <- score^2 + drop(X^2 %*% v_F)
  cox <- -sum(w * (z^2 - 2 * z * score * b + score2 * (b^2 + v_beta))) / 2
  kl <- (sum(l^2) + sum(f^2) + b^2) / (2 * prior_var)
  expr_weight * expression + w_S * cox - kl
}

# Closed-form means and independent maximization ----
i <- 2L
j <- 1L
l_opt <- (expr_weight * sum(tau * Y[i, ] * m_F)) /
  (expr_weight * sum(tau * (m_F^2 + v_F)) + 1 / prior_var)
for (survival_rank in c(ncol(Y), 1L)) {
  decomposition <- svd(Y, nu = survival_rank, nv = survival_rank)
  X <- tcrossprod(sweep(decomposition$u, 2L,
                       decomposition$d[seq_len(survival_rank)], "*"), decomposition$v)
  if (survival_rank == ncol(Y)) stopifnot(max(abs(X - Y)) < 1e-12)
  offset <- drop(X[, -j, drop = FALSE] %*% m_F[-j])
  b_F <- expr_weight * tau[j] * sum(Y[, j] * m_L) +
    w_S * sum(w * X[, j] * (m_beta * z - (m_beta^2 + v_beta) * offset))
  a_F <- expr_weight * tau[j] * sum(m_L^2 + v_L) +
    w_S * (m_beta^2 + v_beta) * sum(w * X[, j]^2)
  f_opt <- b_F / (a_F + 1 / prior_var)
  score <- drop(X %*% m_F)
  score2 <- score^2 + drop(X^2 %*% v_F)
  beta_opt <- w_S * sum(w * z * score) / (w_S * sum(w * score2) + 1 / prior_var)
  tau_opt <- nrow(Y) / sum(Y[, j]^2 - 2 * Y[, j] * m_L * m_F[j] +
                             (m_L^2 + v_L) * (m_F[j]^2 + v_F[j]))

  closed <- c(L = l_opt, F = f_opt, beta = beta_opt, tau = tau_opt)
  numeric_opt <- c(
    L = optimize(function(x) objective(l = replace(m_L, i, x), X = X), c(-5, 5),
                 maximum = TRUE, tol = 1e-10)$maximum,
    F = optimize(function(x) objective(f = replace(m_F, j, x), X = X), c(-5, 5),
                 maximum = TRUE, tol = 1e-10)$maximum,
    beta = optimize(function(x) objective(b = x, X = X), c(-5, 5),
                    maximum = TRUE, tol = 1e-10)$maximum,
    tau = optimize(function(x) objective(precision = replace(tau, j, x), X = X), c(0.01, 10),
                   maximum = TRUE, tol = 1e-10)$maximum
  )
  error <- abs(closed - numeric_opt)
  cat("Survival rank", survival_rank, "\n")
  print(data.frame(closed_form = closed, numeric_maximum = numeric_opt, absolute_error = error),
        digits = 10)
  stopifnot(all(is.finite(error)), all(error < 2e-7))
}
