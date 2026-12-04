# Plan: EBMF rank under the same training cross-validation as SSBMF-YFB

Written 2026-12-04, before any EBMF fit in this study. Author: Andrew Walther.
Parent plan: [lab-meeting issues plan](2026-12-04-lab-meeting-issues-plan.md), Phase 1.
Origin: Naim Rashid's question at the 12/3 lab meeting (issue #10). In the DeSurv work the
supervised method chose a smaller K than NMF. Does unsupervised EBMF also select K = 5 under
the training CV that selected K = 5 for SSBMF-YFB?

## Question

Which rank does EBMF select when it is scored by the exact cross-validation that chose
K = 5 for SSBMF-YFB ([training-CV findings](../findings/2026-11-12-training-cv-redo-findings.md))?

## Data and scope

The 273 TCGA and CPTAC training patients only, in the prepared input
`data/training_cv_redo_inputs_2026-11-12.rds` (D4 screen, 2,218 genes, per-cohort z-score,
input `D4_Z`). The external cohorts (ICGC, PACA-AU and others) are never read. The prepared
input is not regenerated or overwritten.

## Arms

Both arms fit the unsupervised factorization on the training folds only and then fit a Cox
model on the training-fold factor scores. Held-out risk is the held-out score matrix times
the training-fold Cox coefficients.

- **A, the repository's EBMF.** `fit_ssbmf_yfb(w_S = 0)` with the SSBMF grid settings:
  `canonicalize = TRUE`, point-Laplace L and F, no pruning, `max_iter` and `tol` from
  `config/globals.yml` (300 sweeps). At w_S = 0 the survival term has no weight in any
  update, so β receives no likelihood information and stays at its prior mean. Held-out risk
  from the fit's own β would then be constant. The code is checked first
  (`beta_lik_weight = w_S` in `code/fit_ssbmf_yfb.R`), and if β is zero the scoring uses an
  unpenalized training-fold `coxph(Surv(time, status) ~ Y_tr %*% EF)`, which is the same
  scoring used for arm B.
- **B, the flashier package.** `flashier::flash(Y_tr, var_type = 2, greedy_Kmax = K,
  backfit = TRUE)` as in `results/benchmark_sim/run_prompt7_ebmf.R`, scores `Y_tr %*% F`
  with `ldf(type = "2")$F`, and the same training-fold `coxph`. The rank flashier actually
  reaches at each K is recorded, because greedy fitting may stop below the ceiling.

## Folds, grid and metric

- K grid 2:12, as in the SSBMF grid.
- Five folds balanced by cohort and event from `f_folds`. Seed 2026 is the primary
  partition (it reproduces the S-11 folds). Repeat partitions use seeds 2027, 2028, 2029 and
  2030.
- Metric: held-out within-cohort concordance C from `lfp_concordance` (pairs only within
  TCGA or within CPTAC), the same function as the SSBMF grid.
- Fold-level checkpoints go to ignored `data/ebmf_rank_cv_2026-12-04/`. Aggregates go to
  `results/benchmark_sim/outputs/ebmf_rank_cv_2026-12-04/`. The runner refuses to write
  into an existing output directory.

## Selection rule

One-SE rule, unchanged: the smallest K whose mean C over the five folds is at least the
best mean minus the SE of the fold concordances at the best K (SE = SD / √5). It is applied
to each arm in each of the five partitions. The partition-averaged curve is also reported,
with SE equal to the mean over partitions of the fold SE at the best K, as in the SSBMF
repeat-split summary.

## Failures and non-convergence

A fit that errors, fails to converge, returns fewer than K factors, or leaves a Cox
coefficient undefined stays in the denominator. It is reported by count and never dropped.
A fold whose C cannot be computed stops the summary instead of shrinking the fold set.
Arm A convergence is `fit$history$converged`. Flashier convergence is its own flag.

## Flashier's own greedy rank

One flashier fit on all 273 training patients with `greedy_Kmax = 50` and `backfit = FALSE`,
to report where greedy factor addition stops by itself. If it reaches the ceiling, the
result is reported as "at least 50". This is a description of the package's stopping rule on
these data. It is not a rank selection.

## Reference rows

SSBMF-YFB's selected K for each partition comes from the existing SSBMF fits (K = 5 in
seeds 2026, 2027, 2029 and 2030, and K = 10 in seed 2028). The summary must reproduce
K = 5 for seed 2026 from the saved fits, or it stops.

## What is not decided here

No result of this study changes the working rank or adopts a method. It answers a
reviewer's question for the prelim slide 14. The matched-K external comparison at K = 5
(0.630 vs 0.631) is reported separately and is not reanalyzed.
