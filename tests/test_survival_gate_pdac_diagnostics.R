# ============================================================
# Script: test_survival_gate_pdac_diagnostics.R
# Purpose: Check fold-pair stability, shared permutation blocks and fair Cox refitting.
# Author: Andrew Walther
# Created: 2026-11-29
# Dependencies: survival and project follow-up and test helpers
# ============================================================
pdac_diagnostics_standalone <- sys.nframe() == 0L
if (!exists("run_test")) source("tests/test_helpers.R")
source("results/benchmark_sim/run_survival_gate_pdac.R")
source("code/fit_yfb_supervised.R")

run_test("PDAC diagnostics: correlations and overlaps enumerate each unique fold pair", {
  a <- c(-9, 8, 1, 0, -1)
  b <- c(2, 1, -7, 0, 6)
  pairs <- pdac_gate_direction_pairs(cbind(a, -a, b), k = 2L)
  assert_equal(pairs$fold, c(1L, 1L, 2L))
  assert_equal(pairs$other_fold, c(2L, 3L, 3L))
  assert_near(pairs$abs_r, c(1, abs(cor(a, b)), abs(cor(a, b))))
  assert_equal(pairs$overlap, c(2L, 0L, 0L))
})

run_test("PDAC diagnostics: the common permutation respects cohort, fold and discovery sets", {
  fold <- rep(1:2, each = 8L)
  cohort <- rep(rep(c("A", "B"), each = 4L), 2L)
  discovery <- cbind(fold == 2L, fold == 1L & rep(c(TRUE, TRUE, FALSE, FALSE), 4L))
  block <- pdac_gate_outcome_blocks(fold, cohort, discovery)
  set.seed(10L)
  index <- pdac_gate_permute_outcomes(block)
  assert_equal(sort(index), seq_along(fold))
  assert_true(any(index != seq_along(index)), "the permutation moves eligible outcomes")
  assert_equal(fold[index], fold)
  assert_equal(cohort[index], cohort)
  assert_equal(discovery[index, ], discovery)
})

run_test("PDAC diagnostics: the four-program comparator refits only on the saved Cox subset", {
  set.seed(123L)
  X <- matrix(rnorm(80L * 6L), ncol = 6L)
  d <- list(X = X, time = rexp(nrow(X), exp(X[, 1] + X[, 5])),
    status = rbinom(nrow(X), 1L, .7), cohort = rep(c("A", "B"), length.out = nrow(X)),
    fold = rep(c(1L, 2L), each = 40L))
  te <- which(d$fold == 1L)
  tr <- which(d$fold != 1L)
  discovery <- seq_len(20L)
  coefficient <- 21:40
  Y <- lb_yfb_study_scale(X, d$cohort, tr, "zscore")
  four <- diag(6L)[, 1:4]
  X_discovery <- scale(Y[tr[discovery], ], center = TRUE, scale = FALSE)
  scores <- X_discovery %*% four
  base <- ss_alt_cox(scores, d$time[tr[discovery]], d$status[tr[discovery]])
  cfg <- list(cavi = list(max_iter = 100L, tol = 1e-6))
  ridge <- ss_alt_ridge(X_discovery, d$time[tr[discovery]], d$status[tr[discovery]],
    drop(scores %*% base$beta), 10000, cfg$cavi$max_iter, cfg$cavi$tol)
  five <- cbind(four, ridge$direction)
  risk_beta <- c(.25, -.2, 0, .4, .5)
  score_cv <- function(risk) {
    lb_yfb_study_concordance(risk[te], d$time[te], d$status[te], d$cohort[te])$C_within
  }
  saved_cv <- c(score_cv(drop(Y %*% five %*% risk_beta)),
                score_cv(drop(Y %*% four %*% risk_beta[1:4])))
  fold <- list(fold = 1L,
    fits = list(separate = list(F = five, beta = risk_beta, converged = TRUE,
      training_rows = discovery, coefficient_rows = coefficient),
      twostep = list(F = cbind(four, diag(6L)[, 6L]))),
    metrics = data.frame(arm = c("separate", "separate_drop5"), C_within = saved_cv))
  result <- pdac_gate_diagnostic_fold(fold, d, 10000, cfg)
  Z <- Y %*% four
  coef_index <- tr[coefficient]
  coef_scores <- Z[coef_index, ]
  cox <- survival::coxph(survival::Surv(d$time[coef_index], d$status[coef_index]) ~ coef_scores,
    ties = "breslow", control = survival::coxph.control(timefix = FALSE))
  direct_cv <- score_cv(drop(Z %*% coef(cox)))
  assert_near(result$cv[["refit_four"]], direct_cv)
  assert_near(result$cv[["five_minus_refit"]], saved_cv[1] - direct_cv)
  assert_true(abs(direct_cv - saved_cv[2]) > 1e-8, "deletion and refitting produce distinct estimates")
})

if (pdac_diagnostics_standalone) {
  check <- report_results("test_survival_gate_pdac_diagnostics.R")
  if (check$failed > 0L) quit(status = 1L)
}
