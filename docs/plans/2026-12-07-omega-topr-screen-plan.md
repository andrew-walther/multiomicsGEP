# Restricting the YFB survival design to the leading expression directions

Registered on 2026-12-06 before the training fits.

## Question and data

In the coefficient-restraint screen, every tested control reached training
concordance 1 starting at ω = 0.10. The current screen tests whether restricting
the Cox design to leading expression directions allows larger loading changes
without that separation pattern or a loss of held-out concordance.
[Coefficient-restraint findings](https://github.com/andrew-walther/multiomicsGEP/blob/55f280b2/docs/findings/2026-12-07-omega-separation-screen-findings.md)

Use the same preprocessed training matrix as the normalized-weight screen.
It has 273 TCGA and CPTAC patients, 2,218 genes and 139 deaths. The study
uses training cohorts throughout.

## Model and full-data screen

Compute the right singular basis Vᵣ from the training expression matrix Y.
Use YVᵣVᵣᵀ for the Cox score, survival updates and Cox objective. Use the full
Y for expression. The coefficients use per-program empirical-Bayes Normal
priors. All KL terms have unit weight. The expression weight is 1 − ω
and the Cox weight is ωNP/d, where d counts deaths among the training rows.
[Derivation addendum](../../derivations/SSBMF-YFB-model-derivations/components/omega_weight/2026-12-06-omega-weight-note.qmd#addendum-rank-restricted-cox-design)

Fit all 18 combinations of r ∈ {10, 25, 50} and ω ∈ {0.05, 0.08, 0.10,
0.15, 0.20, 0.30} at K = 5. Estimate per-gene τ. Use the canonical pooled
B2 settings with point-Laplace priors for patient weights and gene
loadings, a signed SVD start, seed 42, and the configured 300-sweep cap
and relative tolerance of 1e-5. The fitter uses its ordinary updates
without pruning.

Count a fit as converged if the native convergence flag is true, the
objective trace is finite, and no sweep decreases the objective by more
than 1e-5 times the absolute previous objective. Report objective drops
and training concordance using comparable pairs within cohorts. Classify
training C = 1 as separated. Report reconstruction RMSE using the full Y.
For each program, report E[β], SD(β), and directional survival precision
share using the projected Cox design and the full expression precision.
Match gene-loading columns by the largest available absolute correlation
to the saved estimated-τ, ω = 0, K = 5 fit. Report the minimum defined
matched absolute correlation. Activity requires nonzero gene loadings,
positive SD(β), and |E[β]| ≥ 1.96 SD(β).

## Eligibility, cross-validation and interpretation

Advance a setting to CV if it converges, has finite training C < 1, and
has minimum matched |r| < 0.95. For each eligible setting, fit K = 3, 4,
5, 6 and 7 on the seed-2026 cohort-by-event folds used in B3. Compute Vᵣ
on each fold's training rows. Score held-out rows with that training
basis and use comparable pairs within each cohort. Pair each result with
the original fold- and K-matched two-step reference, which uses
expression-only loadings and a Cox fit from the training rows.

Report submitted and converged folds, finite C scores and paired
differences, mean held-out C and its fold SE, mean reference C, and mean
paired ΔC with its fold SE. Count all five submitted folds in convergence
and retain finite scores from nonconverged fits. Check held-out retention
using at least four converged folds, five finite pairs and mean ΔC at
least minus one paired SE. Interpret retention at K = 5 for the full-data
settings. Separately report engagement, gene-loading movement,
reconstruction balance, and generalization. For the prior results-slide
criterion, the same active program must have directional share at least
5% and matched |r| < 0.95, with K = 5 held-out retention. The CV estimates
are conditional on the preprocessing and screening on the full training
set. Adoption remains subject to the registered simulation recovery,
false-active and convergence gate.

## Reproduction

```sh
Rscript results/benchmark_sim/run_omega_topr_screen.R full 5
Rscript results/benchmark_sim/run_omega_topr_screen.R cv 5
```

Both commands use the ignored training input under `data/`. The full fit
also uses the prior expression-only checkpoint in that directory. The
CV command uses the tracked fold-level two-step reference. Patient-level
checkpoints are stored in `data/omega_topr_screen_2026-12-07/`.
Aggregate tables go to
`results/benchmark_sim/outputs/omega_topr_screen_2026-12-07/`.
