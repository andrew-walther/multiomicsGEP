# ============================================================
# Script: test_survival_gate_followup.R
# Purpose: Check threshold definitions and fixed Cox score attribution.
# Author: Andrew Walther
# Created: 2026-11-28
# Dependencies: project follow-up scripts and base R
# ============================================================
source("results/benchmark_sim/summarize_survival_gate_sensitivity.R")
source("results/benchmark_sim/run_survival_gate_pdac.R")

d <- data.frame(converged = c(TRUE, TRUE, TRUE, FALSE),
                r = c(.25, .4, .7, .9),
                signed = c(TRUE, TRUE, FALSE, TRUE),
                active = c(TRUE, FALSE, TRUE, TRUE))
stopifnot(identical(gate_count(d, c(.25, .3, .7), "active"), c(1L, 0L, 0L)),
          identical(gate_count(d, c(.25, .3, .7), "sign"), c(2L, 1L, 0L)),
          identical(gate_count(d, c(.25, .3, .7), "alignment"), c(3L, 2L, 1L)))

# The new direction is present in the full score and absent from the ablation.
Y <- rbind(1:5, -1:-5)
fit <- list(F = diag(5), beta = c(2, 1, 0, 0, 3))
r <- pdac_gate_risk(Y, list(separate = fit))
stopifnot(identical(r$separate, c(19, -19)), identical(r$separate_drop5, c(4, -4)))
cat("Threshold, direction, activity, and frozen-score deletion checks passed\n")
