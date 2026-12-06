# Training-data screen of the normalized YFB survival weight

Andrew Walther · 2026-12-06

## Objective and fit grid

Use the cached D4 expression matrix with per-cohort z-scores from
`data/training_cv_redo_inputs_2026-11-12.rds`. The training data contain
273 TCGA and CPTAC patients, 2,218 genes, and 139 deaths. Use the saved
matrix for all fold splits, as in the training CV redo. The gene screen
and z-scores were prepared before these folds.

For each training split let N be the number of patients, P the number of
genes, and d the number of deaths. Use `expr_weight = 1 - omega` and
`w_S = omega * N * P / d` with unit weights on all KL terms. The check
with expression weight 1 uses `w_S = omega * N * P / ((1 - omega) * d)`.
Use a canonical pooled fit, point-Laplace priors for patient weights and
gene loadings, a per-program Normal prior for the survival coefficients,
the usual SVD start, no pruning, and `survival_block_weight = FALSE`.
Use 300 sweeps and relative tolerance 1e-5 from `config/globals.yml`.

At K = 5 cross estimated per-gene τ and τ fixed at the estimated τ from
the ω = 0 fit with ω in {0, 0.005, 0.01, 0.02, 0.03, 0.05, 0.10, 0.20,
0.30, 0.50, 0.70, 0.90}. Run the survival-only weighting check at
ω = 0.10 and 0.30 with estimated τ. A fixed-τ fit starts with its fixed
vector and otherwise uses the same SVD setup. No guarded updates are
used. Record every objective value and count the sweeps after the first
with a decrease larger than 1e-5 times the absolute previous value.
Screen convergence requires the fitter's convergence flag, a finite
trace, and zero such decreases. Keep failed fits and objective decreases
visible.

## Full-data summaries

Record the convergence flags, iteration count, number of decreases,
and objective trace. Compute final gene-wise loading precision shares
from the final posterior moments and Cox working weights. Report their
median and 90th percentile within each program, and the share of
precision in the direction of the program's posterior mean loadings
using the full quadratic form. A program is survival-active when its
loading vector is nonzero and |E[β]| ≥ 1.96 SD(β) with positive SD(β).
Match gene loadings one-to-one by the project's largest-remaining
absolute-correlation rule against that arm's ω = 0 fit. Report unmatched
programs as undefined. Report coefficient means and SDs on the fit's
own canonical score scale, loading norms, minimum τ, pooled and
within-cohort training concordance, expected Gaussian log likelihood
with its normalizing constant, and RMSE of the posterior-mean
reconstruction.

## Five-fold training CV

Choose the τ arm with more converged positive-ω fits in the primary
form. If tied, use the largest directional share on a survival-active
program among those converged fits, then use estimated τ if still
tied. Carry forward each primary-form ω whose full fit converges in
that arm. Evaluate every carried-forward ω at K = 3, 4, 5, 6, and 7
using the seed-2026 cohort-by-event folds from
`run_training_cv_redo.R`. Compute the ω mapping and any fixed-τ
reference using training rows only for that fold and rank. Fit τ at
ω = 0 in the fold for that reference, even if its trace later fails
the convergence screen.

Use `lfp_concordance` with held-out risk oriented by the fitted Cox
model. Record raw concordance as undefined for a constant risk score.
For generalization against ω = 0, also score a two-step reference
using that fold's ω = 0 gene loadings and pooled Breslow Cox regression
on its training scores. This supplies a prognostic ω = 0 comparator,
since a zero survival power leaves the jointly estimated risk constant.
Compute paired differences and their fold SE using the same five test
folds. Keep all five folds in the convergence denominator even when a
fold does not converge. Include finite scores from such folds in the
mean, and show the number of scores. Require all five finite pairs
for a result-slide comparison. Retain a separate row for every fold.
Neither arm accesses external cohorts.

## Evaluation

Assess engagement by how far the survival share rises above parts per
million. Assess movement by how far the matched absolute correlations
fall below 0.99. Assess balance by expected expression log likelihood
and reconstruction RMSE relative to ω = 0. Read training concordance
alongside held-out concordance to identify overfitting.

A result qualifies for consideration for a preliminary slide only if
the K = 5 full fit and at least four of its five folds converge, a
survival-active program supplies at least 5% directional survival
precision and has matched |r| < 0.95, and mean held-out C is no more
than one paired fold SE below the corresponding ω = 0 reference.
The screen supports no model adoption. Adoption requires the registered
simulation recovery, false-active, and convergence gate.

## Run

From the worktree root, run `Rscript results/benchmark_sim/run_omega_weight_screen.R full 5`
and then `Rscript results/benchmark_sim/run_omega_weight_screen.R cv 5`.
Run CV as a background job. Checkpoints with patient-level fit objects
stay under `data/omega_weight_screen_2026-12-06/`. The runner writes
only aggregate CSVs to its results directory.

## Post-registration refinement (2026-12-06)

Andrew approved this add-on after the registered full-data sweep. Finish the
registered CV before running the refinement. At K = 5, fit ω = 0.06, 0.07,
0.08, and 0.09 with estimated τ, which won the registered tie-break. Use the
same starting conditions, priors, objective, metrics, convergence tolerance,
and 300-sweep cap as the primary grid. Label training C = 1.000 as separation
and retain the fitted coefficient means, SDs, and objective-decrease counts.

Only refinement weights with a converged full fit and within-cohort training
C below 1.000 advance to the add-on CV. Use the same ranks, seed-2026 folds,
training-only normalization, and two-step expression-only references. Keep
the original and refinement aggregate results in separate files.

Run `Rscript results/benchmark_sim/run_omega_weight_screen.R refine 4`
and then `Rscript results/benchmark_sim/run_omega_weight_screen.R refine_cv 5`.
The second command records the eligibility outcome and runs CV only for
qualifying weights.
