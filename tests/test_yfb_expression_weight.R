# ============================================================
# Script: test_yfb_expression_weight.R
# Purpose: Check the canonical YFB expression weight against its objective.
# Author: Andrew Walther
# Created: 2026-12-06
# Dependencies: ebnm, survival, tests/test_helpers.R
# ============================================================

set.seed(338)
omega_y <- scale(matrix(rnorm(120), 20, 6))
omega_time <- seq_len(nrow(omega_y))
omega_event <- rep(c(1, 1, 0, 0), 5)

#' Run one deterministic canonical sweep for the omega fixture.
#' @param ... Optional fitter arguments.
#' @param fitter Fitter, optionally instrumented to record coordinate inputs.
#' @param time Outcome times for the fixture.
#' @return Canonical YFB fit.
#' @examples
#' # omega_test_fit(w_S = 0, expr_weight = 1)
omega_test_fit <- function(..., fitter = fit_ssbmf_yfb, time = omega_time) {
  set.seed(339)
  fitter(omega_y, time, omega_event, K = 1L, max_iter = 1L,
         canonicalize = TRUE, prior_LF = "point_laplace", verbose = FALSE, ...)
}

run_test("Expression weight: default and explicit unit weight give identical fits", {
  assert_true(identical(omega_test_fit(w_S = 2), omega_test_fit(w_S = 2, expr_weight = 1)))
})

run_test("Expression weight: zero survival reduces to expression-only EBMF", {
  first <- omega_test_fit(w_S = 0, expr_weight = 1, trace_supervision = TRUE)
  second <- omega_test_fit(w_S = 0, expr_weight = 1, trace_supervision = TRUE,
                           time = rev(omega_time))
  for (field in c("EL", "EL2", "EF", "EF2", "Tau", "neg_kl"))
    assert_true(identical(first[[field]], second[[field]]), field)
  assert_near(first$EBeta, 0, 1e-12)
  assert_near(first$history$trace$shareA_p90, 0, 1e-12)
  assert_near(first$history$elbo_full, first$history$elbo_proxy + sum(first$neg_kl), 1e-10)
})

run_test("Expression weight: c = NP matches hand-computed L and F inputs and objective", {
  a <- 0.7
  ws <- 0.3 * length(omega_y) / sum(omega_event)
  tau <- 1 / apply(omega_y, 2, var)
  observer <- new.env(parent = environment(fit_ssbmf_yfb))
  l <- f <- NULL
  original_l <- update_L_surv_YFB_k
  original_f <- multimodal_yfb_update_F_mk
  observer$update_L_surv_YFB_k <- function(Tau, EF_k, EF2_k, R_k, ...) {
    ans <- original_l(Tau, EF_k, EF2_k, R_k, ...)
    l <<- list(answer = ans, ef = EF_k, ef2 = EF2_k, residual = R_k)
    ans
  }
  observer$multimodal_yfb_update_F_mk <- function(Y_m, Tau_m, EL_k, EL2_k, R_mk, w,
      h_minus_k, EZ_k, VZ_k, EF_k, EF2_k, EBeta_k, EBeta2_k, ...) {
    ans <- original_f(Y_m, Tau_m, EL_k, EL2_k, R_mk, w, h_minus_k,
                      EZ_k, VZ_k, EF_k, EF2_k, EBeta_k, EBeta2_k, ...)
    f <<- list(answer = ans, y = Y_m[, 1L], el = EL_k, el2 = EL2_k,
               residual = R_mk[, 1L], working_w = w / ws,
               working_signal = h_minus_k / ws, offset = EZ_k - Y_m[, 1L] * EF_k[1L],
               beta = EBeta_k, beta2 = EBeta2_k)
    ans
  }
  fitter <- fit_ssbmf_yfb
  environment(fitter) <- observer
  fit <- omega_test_fit(w_S = ws, expr_weight = a, fitter = fitter)
  assert_near(l$answer$A, a * sum(tau * l$ef2), 1e-10)
  assert_near(l$answer$B, a * drop(l$residual %*% (tau * l$ef)), 1e-10)
  assert_near(f$answer$details$A[1L], a * tau[1L] * sum(f$el2) +
                ws * f$beta2 * sum(f$working_w * f$y^2), 1e-10)
  assert_near(f$answer$details$B[1L], a * tau[1L] * sum(f$residual * f$el) +
                ws * sum(f$y * (f$beta * f$working_signal -
                                  f$beta2 * f$working_w * f$offset)), 1e-10)
  r2 <- compute_expected_residual_sq(omega_y, fit$EL, fit$EL2, fit$EF, fit$EF2)
  rss <- colSums(r2)
  assert_near(fit$Tau, nrow(omega_y) / rss, 1e-10)
  ll <- sum(nrow(omega_y) * log(fit$Tau) - fit$Tau * rss) / 2
  score <- omega_y %*% fit$EF
  var_score <- omega_y^2 %*% pmax(fit$EF2 - fit$EF^2, 0)
  tay <- calc_cox_taylor_yf(drop(score %*% fit$EBeta), omega_time, omega_event)
  cox <- compute_survival_elbo(tay$logPL, tay$w, score, score^2 + var_score,
                              fit$EBeta, fit$EBeta2)
  assert_near(fit$history$elbo_full, a * ll + ws * cox + sum(fit$neg_kl), 1e-8)
})
