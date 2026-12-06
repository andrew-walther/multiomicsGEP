# ============================================================
# Script: test_yfb_fixed_tau.R
# Purpose: Verify fixed noise precisions and the objective evaluated at them.
# Author: Andrew Walther
# Created: 2026-12-06
# Dependencies: ebnm, survival, tests/test_helpers.R
# ============================================================

#' Fit a deterministic rank-one fixture for four sweeps.
#' @param ... Optional arguments to the canonical YFB fitter.
#' @param fitter Fitter with optional instrumentation.
#' @return Canonical YFB fit.
#' @examples
#' # fixed_tau_test_fit()
fixed_tau_test_fit <- function(..., fitter = fit_ssbmf_yfb) {
  set.seed(852)
  y <- scale(matrix(rnorm(120), 20, 6))
  fitter(y, seq_len(20), rep(c(1L, 0L), 10), K = 1L, max_iter = 4L,
         canonicalize = TRUE, prior_LF = "point_laplace", verbose = FALSE, ...)
}

run_test("Fixed tau: explicit defaults exactly reproduce the current fit", {
  default <- fixed_tau_test_fit()
  explicit <- fixed_tau_test_fit(tau_fixed = FALSE, tau_init = NULL)
  assert_true(identical(default, explicit))
})

run_test("Fixed tau: supplied precision reaches every sweep and scores the same objective", {
  tau <- seq(0.6, 1.6, length.out = 6)
  weight <- 0.7
  records <- residuals <- list()
  observer <- new.env(parent = environment(fit_ssbmf_yfb))
  original_l <- update_L_surv_YFB_k
  original_r2 <- compute_expected_residual_sq
  observer$update_L_surv_YFB_k <- function(Tau, ...) {
    records[[length(records) + 1L]] <<- Tau
    original_l(Tau, ...)
  }
  observer$update_tau <- function(...) stop("Fixed tau incorrectly invokes update_tau()")
  observer$compute_expected_residual_sq <- function(...) {
    r2 <- original_r2(...)
    residuals[[length(residuals) + 1L]] <<- colSums(r2)
    r2
  }
  fitter <- fit_ssbmf_yfb
  environment(fitter) <- observer
  fit <- fixed_tau_test_fit(w_S = 0, expr_weight = weight,
                            tau_fixed = TRUE, tau_init = tau, fitter = fitter)
  assert_true(identical(fit$Tau, tau))
  assert_true(length(records) == 4L && length(residuals) == 4L)
  for (sweep in seq_along(records)) {
    assert_near(records[[sweep]], weight * tau, 1e-12)
    gaussian <- weight * sum(20 * log(tau) - tau * residuals[[sweep]]) / 2
    assert_near(fit$history$elbo_proxy[sweep], gaussian, 1e-10)
  }
  assert_near(tail(fit$history$elbo_full, 1),
              tail(fit$history$elbo_proxy, 1) + sum(fit$neg_kl), 1e-10)
})

run_test("Fixed tau: missing, malformed, or nonpositive precision fails", {
  for (invalid in list(NULL, 1, c(0, rep(1, 5)), c(NA, rep(1, 5)), matrix(1, 2, 3))) {
    err <- tryCatch(fixed_tau_test_fit(tau_fixed = TRUE, tau_init = invalid),
                    error = identity)
    assert_true(inherits(err, "error"))
    assert_true(startsWith(conditionMessage(err), "tau_init"))
  }
})

run_test("Estimated tau: tau_init sets the first sweep, then precision updates", {
  tau <- seq(0.6, 1.6, length.out = 6)
  first_tau <- NULL
  observer <- new.env(parent = environment(fit_ssbmf_yfb))
  original_l <- update_L_surv_YFB_k
  observer$update_L_surv_YFB_k <- function(Tau, ...) {
    if (is.null(first_tau)) first_tau <<- Tau
    original_l(Tau, ...)
  }
  fitter <- fit_ssbmf_yfb
  environment(fitter) <- observer
  fit <- fixed_tau_test_fit(tau_init = tau, fitter = fitter)
  assert_true(identical(first_tau, tau))
  assert_true(any(abs(fit$Tau - tau) > 1e-4))
})
