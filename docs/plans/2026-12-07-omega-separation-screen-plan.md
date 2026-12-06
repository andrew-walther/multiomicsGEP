# Survival coefficient controls at large normalized Cox weights

Andrew Walther · Registered 2026-12-06

## Question and objective

Can restraining the survival coefficients avoid the training separation
seen at ω ≥ 0.10, allow larger changes in the gene loadings, and preserve
held-out within-cohort concordance? The preceding screen found separation
at every tested ω ≥ 0.10. At ω = 0.08 and 0.09 its full fits moved the
loadings but lost fold convergence and held-out concordance.
[Prior training screen](../findings/2026-12-06-omega-weight-screen-findings.md)

Use the same training-only D4 per-cohort z-scored matrix as that screen,
with 273 patients, 2,218 genes and 139 deaths. Use the c = NP objective with
expression weight a = 1 − ω and Cox weight w_S = ωNP/d. For each fold, N
and d are computed on the training rows. Both arms use estimated per-gene τ,
canonical pooled YFB, point-Laplace priors on patient weights and gene
loadings, an SVD start, no pruning, and the same 300-sweep cap and relative
tolerance 1e-5 as the prior screen. All weights in {0.05, 0.08, 0.10, 0.15,
0.20, 0.30} are fit at K = 5 with each coefficient setting.

## Coefficient controls

**A. Weight the survival block.** Set `survival_block_weight = TRUE` and
retain the per-program empirical-Bayes Normal coefficient priors. The
objective adds w_S times the Cox surrogate and subtracts w_S times
KL(q(β) || g_β). The patient-weight and gene-loading KL terms stay at weight
1. Dividing the survival block by w_S when optimizing β gives a unit Cox
weight for its coefficient update and its empirical-Bayes prior fit. The
gene-loading update still uses w_S for the Cox contribution. The fitted per-program Normal prior variances can change across sweeps, and
the coefficient priors retain unbounded support.

**B. Fix the point-Normal slab scale.** Set `survival_block_weight = FALSE`,
`prior_beta = "point_normal"`, and `beta_prior_mode = "shared"`. Use
`beta_slab_sd` 0.05 or 0.25 in separate arms. At initialization the shared
prior is half point mass at zero and half N(0, slab SD²). Hold the prior fixed
within a sweep and re-estimate the mixture probability from the finite
normal-means pseudo-observations after each sweep. The slab SD stays fixed
and KL(q(β) || g_β) has weight 1. The β and gene-loading updates both use w_S
for their Cox contributions. The Gaussian slab changes the shrinkage scale and retains unbounded support. The mixing probability may
reach zero.

The fitter documents β on the log-hazard scale per SD of the canonical
program score. Slab SD 0.05 gives a tight continuous component near zero
and matches the lower scale considered in the previous non-collapsing
prior proposal. Slab SD 0.25 gives a fivefold wider scale and was one of
the standardized coefficient scales in the fixed-prior sensitivity
study. The central 95% intervals of the two continuous components
correspond to hazard ratios of about 0.91 to 1.10 and 0.61 to 1.63 per
score SD. The prior contribution can still be small compared with a
highly weighted Cox likelihood.
[Fitter](../../code/fit_ssbmf_yfb.R) · [Scale proposal](2026-10-30-realignment-plan.md)
· [Fixed-prior study](2026-11-14-bounded-risk-supervision-plan.md)

## Full-fit metrics and eligibility

Record native convergence, the objective trace and the number of
decreases larger than 1e-5 times the absolute previous objective. A fit
counts as converged only if the native flag is true, the trace is finite
and there are zero qualifying decreases. Flag training concordance equal
to 1 as separation. Report training C within cohorts, directional
survival precision share and median and 90th-percentile gene-wise shares
by program, matched absolute gene-loading correlations to the prior
estimated-τ ω = 0 reference, coefficient means and SDs, and reconstruction
RMSE. Store the expected expression log likelihood, minimum τ, and
loading norms as accompanying diagnostics.

A fit enters CV only when the screen convergence flag is true, training
C is finite and below 1, and its smallest defined matched |r| is below
0.95. Match loadings one-to-one by the largest available absolute
correlation, as in the earlier screen. Report which active programs
account for the measured engagement. Activity uses nonzero gene loadings
and |E[β]| ≥ 1.96 SD(β) with positive SD.

## Training CV and interpretation

Carry each eligible setting and ω into K = 3, 4, 5, 6, and 7 with the original
seed-2026 cohort-by-event folds. Use the frozen fold-matched two-step
reference from the prior screen. It fits the expression-only gene
loadings and Cox coefficients on the training rows of each fold. Use
`lfp_concordance` for held-out within-cohort C. Count all five folds in
the convergence denominator and retain finite scores from nonconverged
folds in the mean. Report how many pairs are finite.

Report engagement, movement, reconstruction balance and generalization
separately. For the held-out retention check, require at least four
converged folds, five finite pairs and mean paired ΔC at least minus one
paired fold SE. Interpret evidence for a shifted separation cliff against
the full-data screen and the K = 5 CV row. The CV is conditional on the
cached preprocessing and full-training eligibility screen. The separate
simulation recovery, false-active and convergence gate governs adoption.
External cohorts are outside this study.

Run `Rscript results/benchmark_sim/run_omega_separation_screen.R full 5`
and then `Rscript results/benchmark_sim/run_omega_separation_screen.R cv 5`
from this worktree. The runner writes patient-level checkpoints under
`data/omega_separation_screen_2026-12-07/` and aggregate tables under
`results/benchmark_sim/outputs/omega_separation_screen_2026-12-07/`.

## Implementation notes on the monitored objective

The shared-prior KL in the trace uses the prior held during that sweep's
coefficient updates. The recorded objective uses this KL after the
mixing-probability refit. Canonicalization rescales the returned coefficient
moments onto the updated score scale while the shared slab keeps its
prescribed SD. A refit with zero slab mass can retain a placeholder
slab SD in the prior object. That component has zero contribution to
the prior distribution. The screen uses the recorded trace for its convergence
rule.
