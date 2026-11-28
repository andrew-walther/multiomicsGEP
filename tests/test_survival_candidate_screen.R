# ============================================================
# Script: test_survival_candidate_screen.R
# Purpose: Verify training-only projection and one-to-one loading alignment.
# Author: Andrew Walther
# Created: 2026-11-28
# Dependencies: base R
# ============================================================
source("results/benchmark_sim/run_survival_candidate_screen.R")

Y <- cbind(c(-1, 0, 1), c(1, -2, 1), c(0, 0, 0))
op <- ss_spectral(Y)
train <- ss_spectral_columns(op, 1)
heldout <- matrix(c(1, 2, 8), nrow = 1)
F <- cbind(c(2, -1, 5), c(0, 1, 7))
effective <- ss_effective_loadings(op, 1, F)
stopifnot(isTRUE(all.equal(train, Y %*% diag(c(2/6, 6/10, 0)), tolerance = 1e-10)))
stopifnot(isTRUE(all.equal(Y %*% effective, train %*% F, tolerance = 1e-10)))
stopifnot(isTRUE(all.equal(heldout %*% effective,
                          heldout %*% diag(c(2/6, 6/10, 0)) %*% F, tolerance = 1e-10)))
stopifnot(isTRUE(all.equal(ss_aligned_loading(F, cbind(-F[, 2], F[, 1])), 1)))
stopifnot(ss_aligned_loading(F, cbind(F[, 1], F[, 1])) < 1)

raw <- cbind(c(1, 2, 3), c(0, 0, 3))
d <- ss_prepare(raw, raw + 4)
stopifnot(all(abs(colMeans(d$train)) < 1e-10))
stopifnot(isTRUE(all.equal(d$validation - d$train,
                          matrix(rep(4/apply(raw, 2, sd), each = 3), nrow = 3),
                          check.attributes = FALSE)))
cat("Projection, factor alignment and training preprocessing checks passed\n")

source("results/benchmark_sim/summarize_survival_candidate_screen.R")
mock <- expand.grid(seed = 11:40, cell = c("primary", "preserve", "positive", "null"),
                    arm = c("canonical", "two_step", "candidate"), stringsAsFactors = FALSE)
mock$value <- 1
mock$converged <- TRUE
mock$recovered <- with(mock, cell == "preserve" | (cell == "primary" & arm == "candidate" & seed < 17))
mock$c_validation <- ifelse(mock$cell == "null", .5, .65)
mock$cal_slope <- 1
mock$false_active <- 0L
mock$objective_ok <- mock$arm == "candidate"
mock$abs_r <- .7
mock$effective_r <- .7
mock$ebmf_similarity <- .9
mock$min_tau <- 1
stopifnot(ss_summarize(mock)$gates$advance)
mock$converged[with(mock, arm == "candidate" & cell == "primary" & seed == 11)] <- FALSE
stopifnot(!ss_summarize(mock)$gates$recovery_primary)
mock$objective_ok[with(mock, arm == "candidate" & cell == "preserve" & seed == 11)] <- FALSE
stopifnot(!ss_summarize(mock)$gates$objective)
cat("Advancement gate checks passed\n")
null_recovery <- ss_recovery_interval(rep(FALSE, 30), rep(FALSE, 30))
stopifnot(null_recovery["delta"] == 0, null_recovery["lower"] < 0, null_recovery["upper"] > 0)
