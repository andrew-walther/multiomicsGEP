# EBMF rank under the same training cross-validation as SSBMF-YFB

Date: 2026-12-04. Author: Andrew Walther.

**Result.** Under the training CV that selected K = 5 for SSBMF-YFB, unsupervised EBMF also
selects K = 5. On the primary partition (seed 2026) both EBMF arms select K = 5. On the
five partitions the one-SE choice is K = 5 in four partitions for the repository fit and
three for flashier (K = 6 in seed 2028 for both, and K = 4 for flashier in seed 2030). On the curve averaged over the five partitions the rule selects K = 5 for
both arms, as it does for SSBMF-YFB. The repository's EBMF (arm A) and the flashier package
(arm B) agree to within 0.005 in mean C at every K on the primary partition. Flashier's own
greedy factor addition did not stop on the 273 training patients: it reached the ceiling of
50 factors, so its own stopping rank is at least 50. The selected rank is therefore a
property of the expression data and this CV, not of the survival term, and these results do
not show that supervision lowers the selected rank.

Registration: [ebmf-rank-cv-plan](../plans/2026-12-04-ebmf-rank-cv-plan.md) (`62e98950`) and
the 2026-12-04 entry in the [attempts log](../plans/2026-10-16-round2-attempts-log.md).
Question: Naim Rashid, 12/3 lab meeting (issue #10). Runner: part `rank_ebmf` of
`results/benchmark_sim/run_training_cv_redo.R`. Aggregate outputs:
`results/benchmark_sim/outputs/ebmf_rank_cv_2026-12-04/`. Training data only (273 TCGA and
CPTAC patients). The external cohorts were not used.

## Design

Same data, folds, K grid, metric and rule as the
[SSBMF training-CV redo](2026-11-12-training-cv-redo-findings.md): D4 genes with per-cohort
z-score, five folds balanced by cohort and event, K = 2 to 12, held-out within-cohort
concordance (`lfp_concordance`), and the one-SE rule (smallest K with mean C at least the best mean minus the SE of the fold C at the best K).
Partitions use fold seeds 2026 (the primary one) and 2027 to 2030. Each arm fits the
unsupervised factorization on four folds and then fits an unpenalized Cox model on the
training-fold scores `Y_tr F`. The held-out risk is `Y_te F b`.

- **A, repository EBMF:** `fit_ssbmf_yfb(w_S = 0)` with the SSBMF settings (canonical, point-Laplace,
  no pruning, 300 sweeps). At w_S = 0 the Cox term has no weight in any update, so β
  stays at its prior mean. The maximum |E[β]| over all 275 fits is 0. The fit's own β
  therefore cannot score held-out patients, and the training-fold Cox fit on `Y_tr EF` was used.
- **B, flashier package:** `flashier::flash(Y_tr, var_type = 2, greedy_Kmax = K, backfit = TRUE)`,
  with the same Cox scoring.

All 550 fits (2 arms × 11 ranks × 5 folds × 5 partitions) returned without errors or warnings.
Flashier returned the full requested rank in every fit. No Cox coefficient was undefined.

## Primary partition (seed 2026)

Mean held-out within-cohort C (SE of the five fold values). SSBMF-YFB values are from the
saved fits of the 11/12 findings.

| K | A: repository EBMF | B: flashier | SSBMF-YFB |
|---|---|---|---|
| 2 | 0.605 (0.021) | 0.606 (0.021) | 0.611 (0.022) |
| 3 | 0.621 (0.013) | 0.622 (0.013) | 0.617 (0.019) |
| 4 | 0.621 (0.026) | 0.621 (0.025) | 0.620 (0.024) |
| **5** | **0.644 (0.027)** | **0.644 (0.027)** | **0.655 (0.029)** |
| 6 | 0.645 (0.022) | 0.646 (0.023) | 0.659 (0.022) |
| 7 | 0.646 (0.026) | 0.645 (0.026) | 0.658 (0.026) |
| 8 | 0.645 (0.028) | 0.647 (0.028) | 0.656 (0.027) |
| 9 | 0.634 (0.023) | 0.635 (0.022) | 0.649 (0.022) |
| 10 | 0.646 (0.026) | 0.643 (0.024) | 0.666 (0.027) |
| 11 | 0.656 (0.024) | 0.653 (0.024) | 0.661 (0.021) |
| 12 | 0.643 (0.026) | 0.638 (0.025) | 0.654 (0.020) |

The best mean is at K = 11 for both EBMF arms (thresholds 0.632 and 0.629), and K = 5 is the smallest rank above the threshold. K = 4 is below
it. For SSBMF-YFB the best mean is at K = 10 and the choice is K = 5, reproduced here from
the saved fits. The two arms give the same C at K = 5 to seven digits. That is expected: unpenalized Cox on K scores is invariant to an invertible linear
transformation of the scores, so two factorizations that span the same K-dimensional score space give the same held-out risk.

## Selected K by partition (one-SE rule)

| Fold seed | A: repository EBMF | B: flashier | SSBMF-YFB |
|---|---|---|---|
| 2026 | 5 | 5 | 5 |
| 2027 | 5 | 5 | 5 |
| 2028 | 6 | 6 | 10 |
| 2029 | 5 | 5 | 5 |
| 2030 | 5 | 4 | 5 |

K = 5 is chosen in four of five partitions by the repository fit, three of five by flashier,
and four of five by SSBMF-YFB. The EBMF departures are one rank up (seed 2028) or one rank down (seed 2030, flashier only), and
the SSBMF departure in seed 2028 is larger (K = 10). Selected-K differences of one rank are within what the rule's
flat plateau allows (below).

## Curve averaged over the five partitions

Mean over partitions of the partition mean C, with the mean fold SE. The rule uses SE = mean fold SE at
the best K, as in the SSBMF repeat-split summary. Folds converged is out of 25.

| K | A mean C | B mean C | SSBMF mean C | Mean fold SE (A) | A converged | B converged | SSBMF converged |
|---|---|---|---|---|---|---|---|
| 2 | 0.607 | 0.607 | 0.610 | 0.025 | 25 | 25 | 25 |
| 3 | 0.616 | 0.617 | 0.614 | 0.022 | 25 | 25 | 25 |
| 4 | 0.623 | 0.623 | 0.618 | 0.028 | 25 | 25 | 25 |
| **5** | **0.642** | **0.641** | **0.643** | 0.029 | 25 | 25 | 25 |
| 6 | 0.649 | 0.650 | 0.648 | 0.029 | 22 | 25 | 23 |
| 7 | 0.647 | 0.647 | 0.644 | 0.031 | 18 | 25 | 18 |
| 8 | 0.648 | 0.647 | 0.646 | 0.031 | 13 | 25 | 13 |
| 9 | 0.640 | 0.640 | 0.645 | 0.029 | 8 | 25 | 9 |
| 10 | 0.641 | 0.640 | 0.649 | 0.029 | 6 | 25 | 6 |
| 11 | 0.652 | 0.652 | 0.650 | 0.025 | 3 | 25 | 3 |
| 12 | 0.652 | 0.650 | 0.651 | 0.026 | 2 | 25 | 1 |

On the averaged curve the rule selects K = 5 for A (threshold 0.627), B (0.626) and SSBMF-YFB (0.626).
The three curves have the same shape: C about 0.61 to 0.62 at K = 2 to 4, a step of about
0.02 at K = 5, and a flat plateau of 0.64 to 0.65 from K = 5 to 12. EBMF is within 0.006 of
SSBMF-YFB at every K on the averaged curve.

## Flashier's own greedy rank

One flashier fit on all 273 patients (`greedy_Kmax = 50`, no backfit) added factors until the
ceiling and returned 50 factors, converged, in 21 seconds. Flashier's own stopping rule has
not stopped on these data, so its rank is reported as at least 50 (as at the ceiling of 20 in
the earlier external runs). This describes the package's stopping behavior and is not a rank selection.

## Convergence and failures

- Flashier converged in all 275 fits and reached the requested rank in all 275.
- The repository fit converged in 172 of 275 fits. All 25 folds converged at each K = 2 to 5,
  22 of 25 at K = 6, and the count falls to 2 of 25 at K = 12. The SSBMF-YFB fits show the same fall in
  convergence with K (23 of 25 at K = 6 down to 1 of 25 at K = 12). Concordance for non-converged
  fits is taken at the 300-sweep cap and these fits stay in all denominators.
- No fit errored and no Cox coefficient was undefined. The summary stops if any registered fit
  or fold is missing a finite C.

## Limits

- The five partitions share the same 273 patients. They measure sensitivity to the fold
  assignment, not sampling variability. The one-SE rule uses the fold SE, which is larger than
  the differences between neighboring ranks (the curve is flat from K = 5), so the selected
  K is the first point on a plateau.
- The rule picks the smallest rank on the plateau. It does not show that K = 5 predicts better
  than larger ranks, for EBMF or for SSBMF-YFB.
- C is measured through an unpenalized Cox fit on the scores. For both arms the survival term has no role in finding the
  loadings, so the comparison isolates the effect of the expression factorization on held-out
  prognostic information.
- The matched-K external comparison (SSBMF-YFB 0.630 against EBMF 0.631 at K = 5) is from
  earlier work and is not part of this study.
