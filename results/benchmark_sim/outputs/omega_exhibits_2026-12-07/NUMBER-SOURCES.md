# Number sources for the omega exhibits

Andrew Walther • December 6, 2026

Preliminary: training cohorts only, simulation gate pending

Brief E uses only saved aggregate CSVs. Rebuild the PNGs and backup table from the repository root with `Rscript presentation/prelim-slides/tools/make_omega_exhibits.R`. All paths in the source tables below are relative to `results/benchmark_sim/outputs/` unless otherwise stated. The [weighting](../../../../docs/findings/2026-12-06-omega-weight-screen-findings.md), [coefficient-control](https://github.com/andrew-walther/multiomicsGEP/blob/55f280b25dee3737961794d4955175cb463b5ad6/docs/findings/2026-12-07-omega-separation-screen-findings.md) and [restricted-survival](../../../../docs/findings/2026-12-07-omega-topr-screen-findings.md) findings record the study designs and denominators.

## Rank and concordance

`rashid_omega_rank_omega.png` uses the five rows with `survival_rank = 50` and `omega = 0.15` in [b3_summary.csv](../omega_topr_screen_2026-12-07/b3_summary.csv). The restricted-survival series uses `mean_C` and `se_C`. Two-step EBMF uses the matching `ref_C` values in [b3_folds.csv](../omega_topr_screen_2026-12-07/b3_folds.csv). The script verifies both means and the restricted-survival SE against the summary. Each SE is the sample SD of the five fold values divided by √5. Bars are mean ± 1 fold SE. The K = 5 marker identifies the working rank established before this comparison.

| K | Restricted C | Fold SE | Two-step C | Fold SE |
|---:|---:|---:|---:|---:|
| 3 | 0.631119 | 0.015878 | 0.621381 | 0.013553 |
| 4 | 0.628549 | 0.020588 | 0.620647 | 0.025780 |
| 5 | 0.640541 | 0.022621 | 0.644419 | 0.026816 |
| 6 | 0.638439 | 0.024876 | 0.645082 | 0.022403 |
| 7 | 0.642463 | 0.024111 | 0.645729 | 0.026317 |

## Loading precision and correspondence

`rashid_pdac_precision_omega.png` uses `100 * directional_share`. The unit-weight series comes from the last iteration, 52, of the [unit-weight pilot trace](../share_targeted_ws_2026-11-13/real_pilot_w1_trace.csv). That pilot reproduced the saved K = 5 working fit and retained the second moments needed for exact directional shares. The old slide used a median gene-wise share. The revised exhibit uses the directional share for both series. The restricted-survival series comes from [b2_programs.csv](../omega_topr_screen_2026-12-07/b2_programs.csv) at 50 directions and ω = 0.15.

`rashid_program_correspondence_omega.png` uses `abs_r` from the five diagonal rows for `w_S=1 vs w_S=0` in the [working-fit correspondence](../k5_working_2026-11-12/prelim_ch4/programs_correspondence.csv). These five matches agree with `best_r_unsupervised` in the [working-fit program summary](../k5_working_2026-11-12/s15/programs_full_fit.csv). The restricted-survival series uses `abs_r` and `match` from the same five restricted rows as the precision plot. Its B2 reference is the expression-only estimated-precision fit at ω = 0. The original correspondence table uses the historical expression-only fit. Both references use the same training matrix and both exhibit series match programs 1 through 5 in order.

| Program | Unit directional share (%) | Restricted share (%) | Unit matched absolute r | Restricted matched absolute r |
|---:|---:|---:|---:|---:|
| 1 | 5.86213 × 10⁻¹¹ | 0.152215 | 0.9999997 | 0.9997363 |
| 2 | 0.012205 | 20.660158 | 0.9999991 | 0.9982759 |
| 3 | 0.002449 | 5.757309 | 0.9999940 | 0.9987751 |
| 4 | 0.007593 | 26.686342 | 0.9999936 | 0.9966266 |
| 5 | 0.015306 | 94.104885 | 0.9999948 | 0.1547276 |

### Standalone full correlation heatmap for slide 52

`rashid_loading_correlations_omega.png` shows all 25 signed Pearson correlations
for the restricted fit against the historical K = 5 EBMF fit. It pairs with
`rashid_pdac_precision_omega.png` on the slide. The builder aligns the saved
B2 and EBMF loading matrices on 2,218 training genes and uses the labels and
orientation in [program_mapping_omega.csv](program_mapping_omega.csv).
[loading_correlations_omega.csv](loading_correlations_omega.csv) contains the
25 restricted-fit correlations and the 25 historical unit-weight comparisons.
The slide uses the original signed color scale and displays two decimal places.
Restricted-fit correlations with their EBMF matches are 0.999736, 0.998276, 0.998775, 0.996627 and 0.154728.
The axis labels use the working program numbers.

The plot labels use **SSBMF (w = 1)** for the historical fit with Cox weight
one and full expression scores. **SSBMF (ω = 0.15, 50 directions)** uses
expression weight 0.85, Cox weight ωNP/d (about 653.4 in the full training
fit), and survival restricted to the 50 leading training expression
directions. The Cox weight changes with training-fold dimensions and the
event count. [Frozen configuration](config.yml)

## Weight paths

| Panel | CSVs | Rows and displayed fields |
|---|---|---|
| Program 5 matched absolute loading correlation and directional share, weighting alone | [B2 programs](../omega_weight_screen_2026-12-06/b2_programs.csv), [B2 refinement programs](../omega_weight_screen_2026-12-06/b2_refinement_programs.csv) | `form = primary`, `arm = estimated`, `match = 5`, `omega <= 0.30`. Plot `abs_r` and `100 * directional_share`. The legend calls this series “Full expression scores.” For ω = 0.20 and 0.30 the one-to-one match to reference Program 5 uses raw columns 4 and 2. |
| Program 5 matched absolute loading correlation and directional share, survival restricted to the leading expression directions | [B2 programs](../omega_topr_screen_2026-12-07/b2_programs.csv) | `match = 5` at 10, 25 and 50 directions. Plot the same fields. |
| Shading | [Weighting B2 fits](../omega_weight_screen_2026-12-06/b2_fits.csv) | Estimated-precision primary arm. Shading starts at the first tested weight with training `train_C = 1`, ω = 0.10. The separated weighting-alone points are drawn as a separate segment. |
| Held-out concordance at K = 5 | [Weighting B3 summary](../omega_weight_screen_2026-12-06/b3_summary.csv), [B3 refinement summary](../omega_weight_screen_2026-12-06/b3_refinement_summary.csv), [restricted-survival B3 summary](../omega_topr_screen_2026-12-07/b3_summary.csv) | K = 5, estimated precision, finite `mean_C`. Bars are `mean_C ± se_C`. Means include finite scores from nonconverged folds. Points mark settings that were scored. The restricted-survival screen sent only eligible full fits to CV. |
| Two-step band | [Restricted-survival B3 folds](../omega_topr_screen_2026-12-07/b3_folds.csv) | At K = 5, `ref_C` at 50 directions and ω = 0.15. Mean 0.644419, SE 0.026816, band 0.617602 to 0.671235. |

## What we tried

| Row | Numerical source |
|---|---|
| Raise the survival weight | The estimated-precision primary rows in [weighting B2 fits](../omega_weight_screen_2026-12-06/b2_fits.csv) report training C = 1 and 300 sweeps at every tested ω ≥ 0.10. |
| Restrain the survival coefficients | [Separation B2 fits](https://github.com/andrew-walther/multiomicsGEP/blob/55f280b25dee3737961794d4955175cb463b5ad6/results/benchmark_sim/outputs/omega_separation_screen_2026-12-07/b2_fits.csv) give the 12 separated fits at ω ≥ 0.10 across all three controls. [Separation B3 summary](https://github.com/andrew-walther/multiomicsGEP/blob/55f280b25dee3737961794d4955175cb463b5ad6/results/benchmark_sim/outputs/omega_separation_screen_2026-12-07/b3_summary.csv) gives the highest K = 5 mean C of 0.626124 for `B_slab025` and its paired reference of 0.644419. |
| Restrict survival to the leading expression directions | All 18 [restricted-survival B2 fits](../omega_topr_screen_2026-12-07/b2_fits.csv) converged with training C below 1. Program 5's matched correlation and directional share are from the fixed-configuration row in [B2 programs](../omega_topr_screen_2026-12-07/b2_programs.csv). |
| Measure reconstruction and concordance | RMSE is 0.753093923 at the estimated-precision ω = 0 row of [weighting B2 fits](../omega_weight_screen_2026-12-06/b2_fits.csv) and 0.775797109 at the fixed row of [restricted-survival B2 fits](../omega_topr_screen_2026-12-07/b2_fits.csv), an increase of 3.0147%. K = 5 concordances are the two means in the rank figure. |

## Brief F external backup exhibits

The [frozen configuration](config.yml) was committed before the five external cohorts were opened. The scorer reuses the B2 checkpoint and applies the training basis. The external exhibits draw on the saved score cache. In the external comparison legends, SSBMF denotes the frozen fit at ω = 0.15 with 50 directions. The slide handoff gives editable caption wording that distinguishes training-only model selection from external evaluation. The [findings](../../../../docs/findings/2026-12-07-omega-exhibits-findings.md) give the matched labels, estimates, and draft slide text.

| Figure | Aggregate source and displayed quantities |
|---|---|
| `rashid_external_performance_omega.png` | [external_cindex_omega.csv](external_cindex_omega.csv). One row per cohort and model. C and the within-cohort bootstrap interval come from `C`, `lo`, and `hi`. Calibration uses `cal_slope ± 1.96 * cal_se`. The note's equal-cohort means average C across the five rows. The pooled difference and interval use [external_paired_diff_donor_omega.csv](external_paired_diff_donor_omega.csv). |
| `rashid_pooled_program_km_omega.png` | [pooled_km_tests_omega.csv](pooled_km_tests_omega.csv) supplies the HR, donor-clustered interval, events and group counts. [pooled_km_monthly_omega.csv](pooled_km_monthly_omega.csv) supplies the survival estimates and at-risk counts at the six shown time points. The curves use pooled Kaplan–Meier steps drawn from the private cache. The monthly table gives the aggregate values only. |
| `rashid_external_program_hr_omega.png` | [external_program_hr_omega.csv](external_program_hr_omega.csv), SSBMF and EBMF rows for Programs 2, 4 and 5, columns `hr`, `lo` and `hi`. Unit-weight rows reproduce the 15 estimates and intervals in the [working-fit associations](../k5_working_2026-11-12/prelim_ch4/external_program_direction.csv). |
| `rashid_enrichment_nes_omega.png` | [programs_enrichment_omega.csv](programs_enrichment_omega.csv), nine prespecified sets for each program. Tiles show `NES` to two decimals and a star for `padj < 0.05`. [enrichment_poles_omega.csv](enrichment_poles_omega.csv) lists the first two sets per signed pole by adjusted p-value, with the unit-weight estimates from the [working-fit enrichment](../k5_working_2026-11-12/prelim_ch4/programs_enrichment.csv). |
| `rashid_program_loadings_p2_p4_p5_omega.png` | [gene_poles_omega.csv](gene_poles_omega.csv), SSBMF rows ranked 1 to 10 by absolute loading within each signed pole. The plotted length is `scaled`; `effect` follows the training coefficient. Unit-weight rows provide the same-pole overlap counts. |
| `rashid_program5_expression_heatmap_omega.png` | [program5_expression_deciles_omega.csv](program5_expression_deciles_omega.csv), SSBMF rows. Each cell is `mean_z` for a top Program 5 pole gene and a training score decile. The unit-weight comparison uses its own top genes and deciles. `n` is 27 or 28 in both sets of deciles. |

`rashid_external_program_hr_boxed_omega.png` reads the same SSBMF and EBMF
rows in [external_program_hr_omega.csv](external_program_hr_omega.csv).
The boxes mark the side of 1 that contains every point estimate for both
methods in Program 2 and Program 4. The intervals may cross the boundary.
Program 5 is unboxed.
