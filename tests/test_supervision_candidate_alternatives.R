# ============================================================
# Script: test_supervision_candidate_alternatives.R
# Purpose: Check held-out coefficient estimation and candidate loading geometry.
# Author: Andrew Walther
# Created: 2026-11-28
# Dependencies: survival, ebnm, yaml
# ============================================================
source("results/benchmark_sim/run_yfb_survival_weight_p2000.R")
s9_load()
source("results/benchmark_sim/supervision_candidate_alternatives.R")

set.seed(382)
n <- 120L
latent <- matrix(rnorm(n * 3L), n)
Y <- cbind(outer(latent[, 1L], rep(4, 6)),
           outer(latent[, 2L], rep(2, 6)),
           outer(latent[, 3L], rep(1, 4))) + matrix(rnorm(n * 16, sd = 0.18), n)
Y <- scale(Y, scale = FALSE)
event_time <- rexp(n, rate = exp(1.4 * latent[, 3L]))
censor_time <- rexp(n, rate = 0.3)
time <- pmin(event_time, censor_time)
event <- as.integer(event_time <= censor_time)
base <- list(F = cbind(rep(c(1, 0), c(6, 10)), rep(c(0, 1, 0), c(6, 6, 4))),
             tau = rep(1, ncol(Y)), split_seed = 132L)
cfg <- yaml::read_yaml("config/globals.yml")
cfg$cavi$max_iter <- 30L

g <- ss_arm_alternative("separate", Y, time, event, 2L, 1000, cfg, base)
stopifnot(
  g$converged, g$objective_ok, g$active[2L],
  all(g$F[, 1L] == base$F[, 1L]),
  abs(cor(drop(Y %*% g$F[, 2L]), latent[, 3L])) > 0.65,
  cor(drop(Y %*% g$F %*% g$beta), latent[, 3L]) > 0.65,
  length(intersect(g$training_rows, g$coefficient_rows)) == 0,
  length(union(g$training_rows, g$coefficient_rows)) == n
)

r0 <- ss_arm_alternative("response_row", Y, time, event, 2L, 0, cfg, base)
r1 <- ss_arm_alternative("response_row", Y, time, event, 2L, 180, cfg, base)
stopifnot(
  r0$objective_ok, r1$objective_ok, r1$converged,
  all(dim(r1$F) == c(ncol(Y), 2L)),
  max(abs(cor(Y %*% r1$F, latent[, 3L]))) >
    max(abs(cor(Y %*% r0$F, latent[, 3L]))) + 0.15
)

s <- ss_arm_alternative("cox_screen", Y, time, event, 2L, 4, cfg, base)
stopifnot(
  setequal(s$selected, 13:16),
  all(s$F[-s$selected, ] == 0),
  any(abs(s$F[s$selected, ]) > 0),
  identical(s$training_rows, g$training_rows),
  identical(s$coefficient_rows, g$coefficient_rows)
)

# Match the score at zero with tied times from an independent Cox calculation.
tied_time <- round(time, 1)
scores <- ss_alt_cox_scores(cbind(Y, 1), tied_time, event)
score_ref <- vapply(seq_len(ncol(Y)), function(j) {
  x <- Y[, j]
  fit <- survival::coxph(survival::Surv(tied_time, event) ~ x,
                        ties = "breslow", control = survival::coxph.control(iter.max = 0))
  sqrt(unname(fit$score))
}, numeric(1))
stopifnot(max(abs(scores[seq_len(ncol(Y))] - score_ref)) < 1e-8,
          scores[ncol(Y) + 1L] == -Inf)
cat("Supervision candidate alternatives passed.\n")
