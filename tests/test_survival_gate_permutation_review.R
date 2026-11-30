# ============================================================
# Script: test_survival_gate_permutation_review.R
# Purpose: Check paired resampling, structural matching and oracle concordance.
# Author: Andrew Walther
# Created: 2026-11-29
# Dependencies: base R and repository test helpers
# ============================================================
if (!exists("run_test")) source("tests/test_helpers.R")
source("results/benchmark_sim/summarize_survival_gate_sensitivity.R")
source("results/benchmark_sim/run_survival_candidate_screen.R")

run_test("Supervision review: pair within seed before subtracting EBMF and bootstrapping", {
  rows <- data.frame(seed = rep(1:3, 4),
                     cell = rep(c("primary", "null", "primary", "null"), each = 3),
                     arm = rep(c("canonical", "two_step"), each = 6),
                     value = c(12, 30, 45, 10, 19, 40, 11, 41, 52, 10, 40, 50))
  rows <- rows[c(9:12, 3:8, 1:2), ]
  draws <- cbind(rep(1L, 3), rep(2L, 3), rep(3L, 3))
  out <- gate_permutation_contrasts(rows, "value", draws)
  a <- out[out$arm == "canonical", ]
  assert_near(a$difference, mean(c(2, 11, 5)))
  assert_near(a$did, mean(c(1, 10, 3)))
  assert_near(a$did_sd, sd(c(1, 10, 3)))
  assert_near(a$did_lower, unname(quantile(c(1, 10, 3), .025)))
  assert_near(a$did_upper, unname(quantile(c(1, 10, 3), .975)))
})

run_test("Supervision review: exclusive assignment can differ from a best single match", {
  nuisance <- c(1, 1, -1, -1)
  planted <- c(1, -1, 1, -1)
  noise <- c(1, -1, -1, 1)
  loadings <- cbind(.8 * nuisance + .6 * planted,
                    .1 * nuisance + .55 * planted + sqrt(.6875) * noise)
  assert_equal(which.max(abs(drop(cor(planted, loadings)))), 1L)
  assert_equal(ss_aligned_loading(cbind(nuisance, planted), loadings,
                                  return_match = TRUE), c(1L, 2L))
  assert_near(ss_aligned_loading(cbind(nuisance, planted), loadings), .675)
})

run_test("Supervision review: span R2 is invariant to redundant rescaled loadings", {
  a <- c(1, 1, -1, -1)
  b <- c(1, -1, 1, -1)
  assert_near(gate_span_r2(a + b, cbind(a, a * 1e-5, rep(4, 4))), .5)
  assert_near(gate_span_r2(a + b, cbind(a + b, a - b)), 1)
  assert_near(gate_span_r2(b, cbind(a, a)), 0)
  assert_near(gate_span_r2(b, matrix(1, 4, 2)), 0)
})

run_test("Supervision review: oracle C uses the higher hazard's pair probability", {
  assert_near(gate_oracle_concordance(c(0, log(2))), 2 / 3)
  assert_near(gate_oracle_concordance(c(4, 4)), .5)
})

if (sys.nframe() == 0L && report_results("Survival gate permutation review")$failed > 0L)
  quit(status = 1L)
