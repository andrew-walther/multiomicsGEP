# ============================================================
# Script: test_yfb_survival_rank.R
# Purpose: Verify the training and held-out YFB survival projection.
# Author: Andrew Walther
# Created: 2026-12-06
# Dependencies: ebnm, survival, tests/test_helpers.R
# ============================================================

#' Fit a deterministic wide expression matrix with an observed survival signal.
#' @param ... Optional arguments to the canonical YFB fitter.
#' @return List of the training design and fitted posterior.
#' @examples
#' # survival_rank_test_fit(survival_rank = 2L)
survival_rank_test_fit <- function(...) {
  set.seed(892)
  y <- matrix(rnorm(24 * 32), 24L, 32L)
  time <- rank(-y[, 1] + rnorm(24, sd = 0.6))
  status <- rep(c(1L, 1L, 0L), 8)
  fit <- fit_ssbmf_yfb(y, time, status, K = 2L,
    max_iter = 4L, canonicalize = TRUE, w_S = 3, expr_weight = 0.9,
    prior_LF = "point_laplace", verbose = FALSE, ...)
  list(y = y, fit = fit, time = time, status = status)
}

run_test("Survival rank: NULL exactly reproduces the default fit", {
  assert_true(identical(survival_rank_test_fit(), survival_rank_test_fit(survival_rank = NULL)))
})

run_test("Survival rank: full thin rank reproduces the training posterior and traces", {
  base <- survival_rank_test_fit()
  full <- survival_rank_test_fit(survival_rank = min(dim(base$y)))$fit
  assert_true(identical(dim(full$survival_basis), c(32L, 24L)))
  full$survival_basis <- NULL
  assert_true(isTRUE(all.equal(full, base$fit, tolerance = 1e-8)))
})

run_test("Survival rank: training and held-out scores use the frozen right singular basis", {
  result <- survival_rank_test_fit(survival_rank = 2L)
  y <- result$y
  fit <- result$fit
  train_svd <- svd(y, nu = 2L, nv = 2L)
  v <- train_svd$v
  assert_near(tcrossprod(fit$survival_basis), tcrossprod(v), 1e-10)
  pred <- predict_ssbmf_yfb(y, fit$EF, fit$EBeta, fit$EF_norms,
    survival_basis = fit$survival_basis)
  assert_true(max(abs(pred$ZF_test)) > 0.1)
  assert_true(max(abs(pred$risk_scores)) > 1e-6)
  outside <- pred$risk_scores - train_svd$u %*% crossprod(train_svd$u, pred$risk_scores)
  assert_near(drop(outside), rep(0, nrow(y)), 1e-10)

  test_y <- matrix(rnorm(5 * ncol(y)), 5L)
  pred <- predict_ssbmf_yfb(test_y, fit$EF, fit$EBeta, fit$EF_norms,
    survival_basis = fit$survival_basis)
  ef <- sweep(fit$EF, 2, fit$EF_norms, "/")
  expected_z <- test_y %*% tcrossprod(v) %*% ef
  assert_near(pred$ZF_test, expected_z, 1e-10)
  assert_near(pred$risk_scores, drop(expected_z %*% fit$EBeta), 1e-10)
  test_v <- svd(test_y, nu = 0L, nv = 2L)$v
  assert_true(max(abs(expected_z - test_y %*% tcrossprod(test_v) %*% ef)) > 1e-4)
})

run_test("Survival rank: invalid ranks fail before fitting", {
  for (invalid in list(0, 2.5, 25, Inf, NA, c(1, 2))) {
    err <- tryCatch(survival_rank_test_fit(survival_rank = invalid), error = identity)
    assert_true(inherits(err, "error") && startsWith(conditionMessage(err), "survival_rank"))
  }
})

run_test("Survival rank: the trace combines projected Cox moments and full expression", {
  result <- survival_rank_test_fit(survival_rank = 2L)
  fit <- result$fit
  y <- result$y
  projected <- y %*% tcrossprod(fit$survival_basis)
  score <- projected %*% fit$EF
  score2 <- score^2 + projected^2 %*% pmax(fit$EF2 - fit$EF^2, 0)
  cox <- calc_cox_taylor_yf(drop(score %*% fit$EBeta), result$time, result$status)
  cox_objective <- cox$logPL - sum(cox$w * rowSums(
    sweep(score2, 2, fit$EBeta2, "*") - sweep(score^2, 2, fit$EBeta^2, "*"))) / 2
  expression <- fit$expr_weight * update_tau(y, fit$EL, fit$EL2, fit$EF, fit$EF2)$elbo_proxy
  assert_near(tail(fit$history$elbo_proxy, 1L), expression, 1e-8)
  assert_near(tail(fit$history$elbo_full, 1L),
    expression + fit$w_S * cox_objective + sum(fit$neg_kl), 1e-8)
})

run_test("Survival rank: an orthogonal Cox gradient retains the expression start", {
  y <- cbind(rep(10, 4), c(1, -1, 1, -1))
  args <- list(Y = y, time = 1:4, status = c(1L, 0L, 0L, 0L), K = 1L,
    canonicalize = TRUE, survival_rank = 1L, prior_LF = "point_laplace",
    max_iter = 2L, verbose = FALSE)
  base <- do.call(fit_ssbmf_yfb, args)
  started <- do.call(fit_ssbmf_yfb, c(args, list(init_supervised = TRUE)))
  assert_true(all(is.finite(started$history$rmse)))
  assert_true(identical(base, started))
})
