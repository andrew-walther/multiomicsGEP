# Can survival supervision recover a weak expression program?

Andrew Walther, November 28, 2026

At the working Cox likelihood power $w_S=1$, the survival and expression terms
share parameters, but the expression likelihood supplies almost all the precision
in the loading update. The survival contribution along a survival-active
program in the PDAC training fit was at most about 0.015% of loading precision.
The signed YFB and unsupervised EBMF programs had loading correlations above
0.99999 in the November comparison. Raising the power can move the loadings.
The earlier weight grid also showed that the movement can erase a prognostic
program and lower held-out concordance. We evaluated whether eight changes
could recover a weak prognostic program at realistic survival signal.

[November 20 diagnosis and candidate list](2026-11-20-supervision-influence-brainstorm-findings.md)

## Primary result

The seven fitted candidates each recovered zero of 30 programs in the primary
realistic-signal cell. The eighth candidate, share targeting, could not
calculate a weight from its pilot. The two signed comparators also recovered
zero.
The paired follow-up finds partial alignment for unit-weight YFB when the
original survival outcomes replace permuted outcomes on the same expression.

[Paired permutation results](https://github.com/andrew-walther/multiomicsGEP/blob/4243e15f4dfeb61587248f34e5d2423b0bf811e3/results/benchmark_sim/outputs/survival_gate_followup_2026-11-28/permutation_contrast.csv)

The separate ridge-Cox program had the highest mean validation C, 0.589.
Its mean paired gain over unit-weight YFB was 0.016, with a descriptive 95%
interval from 0.001 to 0.030. Its mean best-match correlation with the planted loading direction was 0.230,
close to the signed YFB value of 0.226. The added fifth direction was the
closest match in 25 of 30 datasets, with mean absolute correlation 0.206.
Deleting that direction from the fitted score, with the other coefficients
held fixed, reduced mean validation C from 0.589 to 0.561. The improvement
supports incremental prediction while the program itself remained unrecovered.

| Method | Setting | Converged | Recovered | Mean structural `abs(r)` | Mean held-out C |
|---|---:|---:|---:|---:|---:|
| Signed EBMF then Cox | Cox weight 0 in factorization | 30 | 0 | 0.140 | 0.555 |
| Signed YFB | Cox weight 1 | 30 | 0 | 0.226 | 0.574 |
| Nonnegative two-step | Cox weight 0 in factorization | 30 | 0 | 0.028 | 0.574 |
| Nonnegative guarded unit-weight fit | Cox weight 1 | 30 | 0 | 0.028 | 0.577 |
| Nonnegative unguarded weight control | Cox weight 10 | 25 | 0 | 0.123 | 0.546 |
| Guarded ascent | Cox weight 10 | 30 | 0 | 0.028 | 0.577 |
| Spectral shrinkage | Median squared singular value | 30 | 0 | 0.028 | 0.562 |
| Fixed noise precision | Cox weight 10 | 30 | 0 | 0.028 | 0.577 |
| Separate program | Ridge penalty 10,000 | 30 | 0 | 0.230 | 0.589 |
| Share-targeted weight | Target 1% | 0 | 0 | undefined | undefined |
| Tempered expression likelihood | Power 0.5 | 30 | 0 | 0.028 | 0.578 |
| Gaussian response feature | Relative weight 10 | 30 | 0 | 0.184 | 0.577 |
| Cox gene screen | 400 genes | 30 | 0 | 0.250 | 0.582 |

Means in the table use all finite values. In paired prediction comparisons
we require both fits to converge. For example, the unguarded weight-10
comparison against unit-weight signed YFB used 25 pairs and had a mean C
difference of −0.028, with a descriptive 95% interval from −0.049 to −0.008.

## Design

The simulations used 2,000 genes, 400 training observations, 120 independent
validation observations and five fitted factors. The primary program had a nominal share of
0.05% of expression variance, and the true training log hazard had SD 0.8. The
preservation cell increased the program's variance share to 0.1%. A very strong
survival signal provided a positive control. An independent permutation of
time and event pairs in each sample provided a null control. The 30 seeds in each
cell were paired across methods.

We compared a signed expression-only fit followed by Cox regression with the
working signed YFB fit. The two-step fit obtains the expression loadings from
the same YFB code at $w_S=0$. It is the matched EBMF reference for this study. The nonnegative diagnostic model had its own
expression-only and unit-weight controls. It uses a point-exponential prior
and a normalized Cox score. Comparisons across these two groups confound the
candidate change with the baseline choice of prior and factor representation.
The matched diagnostic comparison is the one that identifies whether a change
helped the experimental fitter.

For every tunable candidate, we used four calibration folds from two independent
simulated datasets. We preferred settings with more converged folds and then
higher mean validation Cox partial likelihood per event. The paired evaluation
seeds entered after that selection. The advancement rule required a recovery
gain of at least six of 30 datasets in the primary cell, preservation of the
0.1% program, and prespecified checks for convergence, objective behavior,
specificity, concordance and calibration. We matched the fitted loadings to EBMF
by absolute correlation with a one-to-one assignment. A match can support the
interpretation of a recovery gain. A low matched correlation on its own can
arise from the prior, the choice of data used for the fit, or overfitting. The real-data goal is
a distinct, reproducible survival-associated loading direction after accounting
for sign and permutation.

[Registered design and advancement criteria](https://github.com/andrew-walther/multiomicsGEP/blob/c2d64360b9532433088372c55c06a6967f82a467/docs/plans/2026-11-28-survival-supervision-screen-plan.md)

## Candidate definitions

1. **Spectral shrinkage of survival inputs.** With training expression
   $Y = UDV^\top$, the Cox term used $YPF$ where
   $P=V\operatorname{diag}\{d_j^2/(d_j^2+a)\}V^\top$. The Gaussian term still
   used $LF^\top$. We used $PF$ to score new patients with the training
   transformation. Every retained singular direction has a positive weight,
   so this shrinkage preserves numerical row-space rank. We evaluated program
   recovery using $F$. This distinguishes evidence for a different expression factorization from improvement that
   arises solely from filtering the Cox score.
2. **Guarded ascent.** We compared the accepted sequence of one normalized
   fixed-curvature criterion at the same Cox power in guarded and unguarded
   fits. The guard retries a rejected sweep with a smaller survival update and
   marks exhausted retries as a stall. It also uses fixed conservative Cox
   curvature in the proposal and coefficient warm-up. It checks whole posterior
   sweeps starting once the fitted priors and KL values are available. The criterion is defined
   using the current loading normalization.
3. **Fixed gene noise precision.** We used the expression-only diagnostic fit
   to estimate the precision vector $\tau$, then held it fixed in a guarded
   Cox-power-10 fit. The adaptive control started from the same estimate.
4. **A separate prognostic program.** We kept four expression-only programs.
   We used one training subset to fit a ridge Cox gene direction at an offset
   from those programs and a disjoint subset to estimate the final five score
   coefficients. The ridge penalty acts on discovery of the gene direction. The amplitude
   of its final Cox coefficient is estimated on the coefficient subset.
5. **Share-targeted Cox weight.** A guarded unit-weight pilot supplied an
   estimate of the directional Cox working curvature relative to expression
   precision. The calibrated weight was the value needed to reach the target
   fraction with the pilot moments held fixed, bounded to the interval
   $[1,10{,}000]$. A pilot needs a survival-active program for this rule. The
   weight is held fixed during the final guarded fit.
6. **Gaussian likelihood tempering.** We multiplied the expected Gaussian log
   likelihood by $\omega<1$ and held the Cox power and all prior KL weights at
   one. The loading and activity precision messages use $\omega\tau$.
   Conditional on the variational moments, the Gaussian noise estimate is still
   $\tau_j=n/E[\mathrm{RSS}_j]$, subject to the existing precision cap.
7. **Gaussian response feature.** We appended a standardized, weighted
   martingale residual from a null Cox model to the gene matrix and took the
   rank-five weighted least-squares factorization by singular value
   decomposition. We kept the gene coordinates for prediction and fit the
   Cox coefficients on a disjoint subset. This experiment used a fixed
   working response and common expression precision.
8. **Cox gene screen.** We ranked genes by the absolute standardized Breslow
   score statistic in the discovery subset, fit signed unit-weight YFB on the
   selected genes, and fit the Cox coefficients in a disjoint subset.
   Excluded genes had zero loadings. The screen was repeated inside each
   calibration fit.

The separate-program, response-feature and screened fits used two event-balanced
parts of training for survival-assisted discovery and final coefficient
estimation. The split reduces the sample available to each step. It also avoids
declaring training-selected directions active using the outcomes that selected
them. Recovery comparisons use the complete registered pipeline, including that
cost of sample splitting.

## Preservation of the 0.1% program

At realistic survival strength, signed unit-weight YFB recovered 28 of 30
programs and had mean validation C of 0.674. Signed EBMF followed by Cox
recovered 25 of 30 with mean C of 0.668. The separate-program candidate
recovered 25 of 30 with mean C of 0.664. Every recovery in that arm came
from the inherited third EBMF program. All other candidates recovered
zero of 30 under the registered criteria. The screened fit had the highest
mean loading correlation among those candidates, 0.390, and validation C
of 0.623. The response-feature fit reached mean C of 0.617 and mean loading
correlation of 0.256.

## Very strong survival signal

The signed unit-weight YFB positive control recovered 11 of 30 programs, with
mean validation C of 0.802. Signed EBMF followed by Cox recovered zero of 30
with mean C of 0.615. This reproduces the earlier simulation result that
unit-weight survival supervision can recover the 0.05% program when survival
signal is much stronger.

None of the seven fitted candidates recovered the program under the strong
signal. Share targeting had no usable active pilot in this cell.
The Cox screen had mean validation C of 0.765 and mean structural loading
correlation of 0.510. The unguarded nonnegative weight-10 control had a
higher mean structural correlation of 0.562, still with zero recoveries and
zero passed full trajectory audits. The guarded weight-10 fit had a mean
structural correlation of 0.048. Within this diagnostic family the guard
removed the observed objective declines and reduced movement toward the
planted program.

## Permuted survival and advancement decision

All seven fitted candidates met the null false-activity and concordance
criteria. Their mean held-out C ranged from 0.502 to 0.517. Mean false-active
counts were 0 for the four guarded nonnegative variants, 0.10 for the Cox
screen, 0.17 for the response feature and 0.27 for the separate program.
The signed references had mean false-active counts of 0.33 for EBMF plus Cox
and 0.40 for unit-weight YFB. Two signed YFB null fits had undefined C and
calibration because their predicted risks had negligible variation. In the
unguarded weight-10 diagnostic control, only 20 of 30 null fits converged.

We recorded all 1,560 arm-by-dataset results. Of these, 1,416 converged,
24 unguarded weight-10 controls hit the sweep cap, and 120 share-target
entries had no active pilot from which to calculate a weight. All 30 datasets
in every cell remain in the recovery denominator. The separate-program
candidate passed every advancement check except primary recovery. Its gain in
prediction alone did not qualify it for PDAC training CV. No candidate advanced
to real-data fitting or external scoring.

## Findings by candidate

| Candidate | Evidence at realistic survival strength | Conclusion for the tested change |
|---|---|---|
| Spectral shrinkage | The median-square filter increased mean effective loading correlation from 0.028 for the unfiltered guarded fit to 0.118 in the primary cell. The structural correlation stayed at 0.028, and mean C fell from 0.577 to 0.562. | The filter changed the predictive loading direction without recovering the prognostic expression program. |
| Guarded ascent | At Cox power 10, all 30 guarded fits converged and passed the same-criterion audit. The unguarded arm converged in 25 of 30 and passed the audit in zero. The guarded arm's median calibration slope was about 3,451. | The guard improved numerical behavior and left the molecular factorization near the nonnegative expression-only fit. The near-zero Cox score variation gave poor calibration. |
| Fixed noise precision | Median minimum gene precision was 0.980 for both fixed and adaptive guarded fits. Their mean primary C rounded to 0.577 and both recovered zero. | Fixed precision adds little where the guarded adaptive fit already maintains expression precision. The October study supports it as a protection against noise collapse in other settings. |
| Separate prognostic program | The fifth program improved the fitted score's primary held-out C by about 0.029 in the deletion diagnostic. In the preservation cell, all 25 recovered programs came from the unchanged EBMF columns. | This candidate added a predictive direction in the primary cell. It did not improve recovery of the planted molecular program. |
| Share-targeted power | Neither target had a usable calibration fold. All 60 realistic-signal pilot fits lacked a usable active program, so no targeted power was estimable in those cells. Under the earlier signed-model study the real-data 1% target converged, had loadings almost identical to unit weight, and failed the registered null risk-variance gate. | Targeting depends on an active pilot. The guarded implementation could not deliver the proposed survival influence at realistic signal. |
| Gaussian likelihood tempering | Power 0.5 converged in every primary fit. Mean C was 0.578 and mean structural loading correlation was 0.028. The loadings remained close to those of the matched expression-only diagnostic fit. | Halving the Gaussian likelihood in the guarded nonnegative model did not improve weak-program recovery. |
| Gaussian response feature | Relative weight 10 gave mean C of 0.577 and mean structural loading correlation of 0.184 in the primary cell. It recovered zero in both realistic cells. | A fixed null-martingale response feature did not improve recovery for this rank-five Gaussian approximation. |
| Cox gene screen | The 400-gene fit had mean C of 0.582 and mean structural loading correlation of 0.250 in the primary cell. The objective audit passed in 22 of 30 primary fits and 19 of 30 preservation fits. | Screening gave some loading movement and did not recover the weak or easier program. The earlier real-data screen also had lower mean C than using all 2,218 D4 genes. |

[Signed-model share targeting](2026-11-13-share-targeted-weight-findings.md) ·
[Earlier real-data Cox screening](2026-11-04-supervised-real-data-findings.md)

## What the screen establishes

A candidate must change the expression loading in the direction of the planted
program for this simulation to support a survival-informed factorization. The
continuous best-match correlation helps distinguish weak recovery from a mere
change in factorization. Held-out C can improve when several imperfect program
scores jointly predict survival, even when no individual program reaches the
recovery criterion. The separate-program arm illustrates that distinction.

The guarded optimizer should be interpreted as a package. It changes both the
working curvature and the acceptance rule. The curvature can shrink the Cox
contribution enough to produce monotone updates with essentially unchanged
structural loadings. The in-study contrast cannot isolate the effect of
backtracking alone. The October precision diagnostic used different inputs
and weights and showed that fixed $\tau$ can remove runaway reconstruction
feedback. That result and its convergence failures establish why stabilization
and program recovery need separate criteria.

The spectrum experiment evaluated a soft filter. A hard rank restriction could
remove tail directions from the set of attainable Cox predictors, but could
also remove a weak prognostic direction. The fixed-noise experiment did not
estimate a shrinkage prior on $\tau$. The share experiment calibrated a fixed
power and did not implement direct gradient-share control. The response
experiment used one fixed residual feature. Its conclusions apply to that
Gaussian approximation.

[October noise and objective diagnostics](2026-10-30-yfb-targeted-diagnostics-findings.md)

## Implementation and reproducibility

Run the registered calibration, evaluation and summary commands from the
repository README. The R runner writes the arm-level metrics for every
paired dataset and keeps posterior fit checkpoints in the ignored local
data directory. It keeps diagnostic failures as rows with an explicit flag.
The three focused test scripts cover likelihood overrides, prediction on the
training spectral scale, sign and permutation alignment, Cox scores with ties,
and the advancement rule. The repository regression suite passed 879 tests.
It emitted the expected bounded-coefficient optimizer fallback warning.

- [Per-dataset metrics](https://github.com/andrew-walther/multiomicsGEP/blob/c2d64360b9532433088372c55c06a6967f82a467/results/benchmark_sim/outputs/survival_candidate_screen_2026-11-28/evaluate.csv)
- [Cell summaries](https://github.com/andrew-walther/multiomicsGEP/blob/c2d64360b9532433088372c55c06a6967f82a467/results/benchmark_sim/outputs/survival_candidate_screen_2026-11-28/summary.csv)
- [Paired comparisons](https://github.com/andrew-walther/multiomicsGEP/blob/c2d64360b9532433088372c55c06a6967f82a467/results/benchmark_sim/outputs/survival_candidate_screen_2026-11-28/paired.csv)
- [Advancement decisions](https://github.com/andrew-walther/multiomicsGEP/blob/c2d64360b9532433088372c55c06a6967f82a467/results/benchmark_sim/outputs/survival_candidate_screen_2026-11-28/gates.csv)
- [Separate-program attribution](https://github.com/andrew-walther/multiomicsGEP/blob/c2d64360b9532433088372c55c06a6967f82a467/results/benchmark_sim/outputs/survival_candidate_screen_2026-11-28/separate_attribution.csv)

| Code | Inputs and calculation | Output and interpretation |
|---|---|---|
| `ss_prepare`, `ss_spectral`, `ss_spectral_columns`, `ss_effective_loadings` | Fit column means, scales and a thin base-R SVD on the training expression. Apply the diagonal shrinkage in right-singular coordinates twice, once to form $YP$ and once to form $PF$. A constant training column uses scale one. | Standardized patient-by-gene matrices and a gene-by-program predictive loading matrix. Thin SVD avoids allocation of a dense gene-by-gene operator. Prediction requires the feature order and transformations used in training. |
| `fit_yfb_supervised`, `yfb_bound_objective` | Keep the expression and Cox matrices separate through the normalized loading updates. Pass the weighted Gaussian precision to the existing empirical-Bayes posterior updates, and evaluate expected residuals with the posterior variances. | Original loading and activity moments, coefficient moments, and a criterion trace. `monitor_bound` adds a read-only audit to the unguarded fit. The guard checks a normalized moment criterion with a Cox curvature bound. It checks successive valid sweeps. |
| `ss_signed`, `ss_diagnostic`, `ss_target_weight` | Fit signed and nonnegative controls in their own model families. Map normalized coefficients back to the raw projection scale before predicting. For pilot calibration, divide the directional survival working precision by directional expression precision. | Common representation with $p$ by $K$ loadings and a length-$K$ coefficient vector. No active pilot means no estimable target. The target share concerns the pilot, since fitting changes the moments and the guard changes working curvature. |
| `ss_alt_cox`, `ss_alt_cox_scores` | Rescale nonconstant program scores for Breslow Cox fitting then transform coefficients back. Use cumulative first and second risk-set moments within tied times for the univariate null score. | Raw-score coefficients, conditional Wald activity, and a length-$p$ screen statistic. Zero-information features and aliased programs cannot contribute activity. |
| `ss_alt_ridge`, `ss_arm_alternative` | Fit a ridge direction with backtracking, solve the augmented Gaussian rank-five approximation with base-R SVD, or call signed YFB after selecting genes. Use event-balanced discovery and coefficient subsets. | Five structural loading columns in the original feature space and fresh Cox coefficients. Subset splitting affects power, and the fixed working residual defines an approximation to the survival loss. |
| `ss_aligned_loading`, `ss_score` | Align loadings with a one-to-one assignment using absolute correlation. Score Cox risks with the frozen risk orientation. Fit a validation Cox model with the risk as the sole covariate for the calibration slope. | Sign-invariant program similarity, recovery and held-out performance. The assignment is enumerated at $K=5$. Constant risks give undefined concordance and slope. |
| `ss_task`, `ss_run` | Generate matching data and folds once per task. Calibrate from held-out training folds and use frozen values on independent seeds. Use one process per paired dataset at a time with Base R parallel workers. | Atomic fit checkpoints and aggregate CSVs. A change to the arm grid or fit code requires a fresh phase checkpoint directory. |
| `ss_finite_mean`, `ss_paired_interval`, `ss_recovery_interval`, `ss_summarize`, `ss_diagnostic_alignment`, `ss_separate_attribution` | Summarize finite descriptive scores and compute paired differences from converged fits. Apply the registered recovery counts and margins. Compare diagnostic loadings to the matched nonnegative reference. | Cell tables, paired differences and the advancement decision. The paired intervals describe between-dataset variation and the decision rule uses the registered point margins. |
