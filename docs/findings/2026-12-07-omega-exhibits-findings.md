# Prelim exhibits for survival restricted to the leading expression directions

Andrew Walther • December 6, 2026

**Preliminary: training cohorts only, simulation gate pending.**

The model changed Program 5 substantially and gave mean training cross-validation C of 0.641 at K = 5, versus 0.644 for two-step EBMF. In the five external cohorts it gave mean C of 0.583, versus 0.631 for EBMF and 0.630 for unit-weight SSBMF. The external result does not reproduce the close training CV comparison. Programs 2 and 4 retained their external associations. Program 5 had no clear external association in the pooled median-split curves. [Training figure ledger](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/NUMBER-SOURCES.md)

## Frozen fit and program mapping

We froze K = 5, 50 leading expression directions for survival, ω = 0.15, and estimated gene-specific τ. The c = NP objective used expression weight 0.85 and Cox weight 653.432374, calculated as ωNP/d for 273 patients, 2,218 genes, and 139 deaths in TCGA and CPTAC. The other B2 settings were canonical YFB, point-Laplace priors on patient weights and gene loadings, per-program Normal survival coefficients, seed 42, at most 300 sweeps, and relative tolerance 10⁻⁵. We reused the verified B2 checkpoint, which converged in 28 sweeps with zero objective drops above tolerance. The freeze commit `d9f32d1d` precedes external loading. [Configuration](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/config.yml) · [Scoring provenance](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/external_provenance_omega.txt) · [Training fit metrics](../../results/benchmark_sim/outputs/omega_topr_screen_2026-12-07/b2_fits.csv)

We matched the gene loadings one-to-one by repeatedly taking the largest remaining absolute Pearson correlation across the same genes. All matches retained the working-fit sign. The Program 5 label records its assignment, with correlation 0.155 to the working fit and 0.155 to the expression-only reference. The first four correlations to the working fit exceed 0.996. [Program mapping](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/program_mapping_omega.csv) · [Expression-only comparison](../../results/benchmark_sim/outputs/omega_topr_screen_2026-12-07/b2_programs.csv)

| Working label | New fit column | Signed loading r | New E[β] | Unit E[β] |
|---:|---:|---:|---:|---:|
| 1 | 1 | 0.99974 | 0.060 | <0.001 |
| 2 | 2 | 0.99824 | −0.577 | −0.372 |
| 3 | 3 | 0.99866 | 0.209 | 0.101 |
| 4 | 4 | 0.99654 | 0.512 | 0.209 |
| 5 | 5 | 0.15499 | 1.111 | 0.230 |

## External concordance and calibration

The scoring pass used the S-12 preprocessing, filling absent training genes with zero on the standardized scale. It applied the training basis V to each external expression matrix, with risk $\eta = Y_{\mathrm{test}} V V^\top F\beta$. The frozen training sign defines the concordance direction. The five cohorts contribute 616 records and 414 deaths from 568 donors. The paired donor bootstrap keeps all records from a donor together, including the 47 donors present in both PACA-AU assays. The pooled comparison weights the five cohort-specific C differences equally. [C and calibration](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/external_cindex_omega.csv) · [Paired intervals](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/external_paired_diff_omega.csv) · [Donor bootstrap](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/external_paired_diff_donor_omega.csv)

| Cohort | Records | Deaths | Restricted SSBMF C | Two-step EBMF C | Unit SSBMF C | Restricted minus EBMF (95% CI) |
|---|---:|---:|---:|---:|---:|---:|
| Dijk | 90 | 81 | 0.569 | 0.599 | 0.599 | −0.029 (−0.105, 0.051) |
| Moffitt | 123 | 83 | 0.538 | 0.538 | 0.538 | −0.0002 (−0.068, 0.069) |
| PACA-AU array | 63 | 38 | 0.625 | 0.666 | 0.664 | −0.041 (−0.115, 0.024) |
| PACA-AU RNA-seq | 52 | 31 | 0.591 | 0.699 | 0.704 | −0.108 (−0.202, −0.020) |
| Puleo | 288 | 181 | 0.592 | 0.651 | 0.645 | −0.059 (−0.095, −0.022) |
| Equal-cohort mean | 616 | 414 | 0.583 | 0.631 | 0.630 | −0.047 (−0.082, −0.013) |

Unit-weight SSBMF and EBMF had similar external concordance. Their equal-cohort difference was −0.001 (donor-bootstrap 95% CI −0.010 to 0.008). For the restricted fit, excluding PACA-AU RNA-seq gave a difference of −0.032 (95% CI −0.065 to 0.001) under the S-12 within-cohort bootstrap. The largest difference was in PACA-AU RNA-seq. The restricted score was more dispersed than the unit-weight and EBMF scores in every cohort. The restricted-fit calibration slopes ranged from 0.116 to 0.320. All five slope estimates and their nominal 95% intervals were below 1, consistent with log-hazard contrasts that were too large for these cohorts. The Dijk and Moffitt intervals also included zero. [C and calibration](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/external_cindex_omega.csv) · [Paired intervals](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/external_paired_diff_omega.csv) · [Donor bootstrap](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/external_paired_diff_donor_omega.csv)

| Calibration slope | Dijk | Moffitt | PACA-AU array | PACA-AU RNA-seq | Puleo |
|---|---:|---:|---:|---:|---:|
| Restricted SSBMF | 0.116 | 0.130 | 0.312 | 0.320 | 0.189 |
| Two-step EBMF | 0.683 | 0.333 | 0.736 | 1.602 | 0.968 |
| Unit SSBMF | 0.738 | 0.353 | 0.833 | 1.852 | 1.066 |

## Pooled survival by program

We split each cohort at its median score. The direction of higher risk comes from the training coefficient, below the median for Program 2 and above it for Programs 4 and 5. Each comparison has 307 higher-risk and 309 lower-risk records. The unadjusted Cox model stratifies by cohort and uses a donor-clustered interval. The Kaplan–Meier curves pool records descriptively. Programs 2 and 4 separated in the same direction as at unit weight. Program 5's pooled hazard ratio was near 1 and its interval included 1 with either fit. The ordinary stratified Cox fit gave Schoenfeld test p-values of 0.030, 0.005, and 0.527 for restricted Programs 2, 4, and 5. The first two time-averaged hazard ratios summarize associations that may change over follow-up. [Pooled tests](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/pooled_km_tests_omega.csv) · [Survival and at-risk counts](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/pooled_km_monthly_omega.csv)

| Program | Restricted HR (95% CI) | Unit HR (95% CI) | Restricted 24-month survival, lower / higher risk | Unit 24-month survival, lower / higher risk |
|---:|---:|---:|---:|---:|
| 2 | 1.52 (1.24, 1.86) | 1.49 (1.22, 1.82) | 54.3% / 36.0% | 53.7% / 36.5% |
| 4 | 1.45 (1.18, 1.78) | 1.40 (1.14, 1.72) | 54.8% / 35.0% | 54.2% / 35.7% |
| 5 | 0.95 (0.78, 1.15) | 0.99 (0.82, 1.21) | 42.3% / 47.9% | 44.5% / 45.5% |

## Hazard ratios by cohort

Program 2 point estimates are below 1 in all five cohorts and Program 4 point estimates are above 1 in all five. Three intervals exclude 1 for each, as at unit weight. For Program 5, all five restricted intervals include 1. The Dijk unit-weight association of 0.752 (95% CI 0.598 to 0.944) moved to 0.948 (0.772 to 1.163). The largest Program 5 change from unit weight was in PACA-AU RNA-seq, from 1.429 to 1.056. Estimates are per cohort SD of one score in unadjusted Cox regressions. [All hazard ratios and intervals](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/external_program_hr_omega.csv)

| Cohort | Program | Restricted SSBMF HR (95% CI) | EBMF HR | Unit SSBMF HR |
|---|---:|---:|---:|---:|
| Dijk | 2 | 0.635 (0.487, 0.827) | 0.638 | 0.638 |
| Dijk | 4 | 1.152 (0.920, 1.442) | 1.151 | 1.152 |
| Dijk | 5 | 0.948 (0.772, 1.163) | 0.751 | 0.752 |
| Moffitt | 2 | 0.900 (0.725, 1.119) | 0.905 | 0.905 |
| Moffitt | 4 | 1.018 (0.817, 1.268) | 1.022 | 1.022 |
| Moffitt | 5 | 1.053 (0.859, 1.291) | 0.895 | 0.896 |
| PACA-AU array | 2 | 0.799 (0.593, 1.077) | 0.803 | 0.803 |
| PACA-AU array | 4 | 1.478 (1.084, 2.016) | 1.500 | 1.501 |
| PACA-AU array | 5 | 1.137 (0.803, 1.611) | 1.115 | 1.116 |
| PACA-AU RNA-seq | 2 | 0.709 (0.512, 0.983) | 0.721 | 0.721 |
| PACA-AU RNA-seq | 4 | 1.684 (1.159, 2.444) | 1.758 | 1.763 |
| PACA-AU RNA-seq | 5 | 1.056 (0.743, 1.500) | 1.423 | 1.429 |
| Puleo | 2 | 0.708 (0.598, 0.838) | 0.716 | 0.716 |
| Puleo | 4 | 1.184 (1.020, 1.375) | 1.209 | 1.212 |
| Puleo | 5 | 0.908 (0.782, 1.055) | 0.959 | 0.960 |

## Enrichment and signed gene lists

We ranked signed gene loadings and tested 548 sets per program. The signed analysis adjusted p-values within each program. The restricted and unit fits, respectively, had 121 and 133 sets with adjusted p < 0.05 for Program 2, 37 and 37 for Program 4, and 46 and 64 for Program 5. The figure shows nine prespecified PDAC and Hallmark signatures used in the unit-weight exhibit. [Full enrichment](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/programs_enrichment_omega.csv) · [Top sets at each pole](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/enrichment_poles_omega.csv) · [Unit enrichment](../../results/benchmark_sim/outputs/k5_working_2026-11-12/prelim_ch4/programs_enrichment.csv)

- **Program 2.** The positive pole retained Bailey ADEX enrichment (normalized enrichment score, NES, 3.48 versus 3.56 at unit weight) and DeSurv D1 classical (2.75 versus 2.67). The negative pole retained Hallmark EMT (−2.86 versus −2.88) and DeSurv D3 basal-like (−2.55 versus −2.49).
- **Program 4.** The positive pole retained Bailey ADEX (NES 2.71 versus 2.75). The strongest negative results still included Hallmark allograft rejection (−2.44 versus −2.40) and interferon-γ response (−2.30 versus −2.14).
- **Program 5.** DeSurv D1 classical became more negative (NES −2.89 versus −1.89). DeSurv D2 stromal/immune stayed enriched at the positive pole and the NES fell from 2.78 to 1.90. Hallmark mitotic spindle and EMT no longer met adjusted p < 0.05. Their NES values changed from 2.49 to 1.52 and −2.26 to −1.26, respectively.

The signed loading exhibit shows the ten largest absolute loadings on each pole. Programs 2 and 4 retained most of their genes. Neither Program 5 pole shared a gene with the same unit-weight pole in its top ten. The pole colors follow the direction implied by the training coefficient. [Ranked genes and loadings](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/gene_poles_omega.csv)

| Program | Shared top-ten genes, positive / negative | Restricted top positive / negative | Unit top positive / negative |
|---:|---:|---|---|
| 2 | 10 / 8 | METTL7A / LOXL2 | METTL7A / LOXL2 |
| 4 | 9 / 10 | CTRB2 / EMB | SERPINA5 / SLAMF6 |
| 5 | 0 / 0 | RHOF / COL22A1 | UHMK1 / RCN3 |

## Program 5 training expression

The heatmap averages standardized training expression in score deciles, with 27 or 28 records per decile. Each fit defines its own deciles and top-pole genes. In the restricted fit, mean RHOF expression rose from −0.41 in the lowest decile to 0.48 in the highest. Mean COL22A1 fell from 0.63 to −0.51. At unit weight, top positive gene UHMK1 rose from −1.34 to 1.13, and top negative gene RCN3 fell from 1.07 to −1.07. Across all displayed gene and decile cells, mean z-scores ranged from −0.93 to 0.81 in the restricted fit and −1.53 to 1.31 at unit weight. [Expression decile means](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/program5_expression_deciles_omega.csv)

## Slide 52 figure pair

Use the [standalone precision plot](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/rashid_pdac_precision_omega.png)
and the [standalone signed loading-correlation matrix](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/rashid_loading_correlations_omega.png).
Survival supplies 94.1% of directional loading precision for Program 5,
compared with 0.0153% at unit weight. Its matched loading correlation with EBMF
is 0.155, while the matches for Programs 1–4 range from 0.997 to 1.000 to
three decimals. The figure shows loading movement in training. The external
concordance results show the cost of this setting.

## Draft backup slide titles and fig-notes

Use **SSBMF (ω = 0.15, 50 directions)** as the model label in the fig-notes for the pooled survival, enrichment, signed loading, and Program 5 expression slides. In the external slide captions, distinguish training-only model selection from external evaluation. Keep the preliminary wording as editable slide text.

| PNG | Draft title | Draft fig-note |
|---|---|---|
| `rashid_external_performance_omega.png` | External concordance is lower with survival restricted to the leading expression directions | Five external cohorts. Concordance uses the frozen training risk direction. The equal-cohort mean is 0.583 for SSBMF and 0.631 for two-step EBMF. The donor-paired difference is −0.047 (95% CI −0.082 to −0.013). A calibration slope of 1 indicates the expected risk scale. |
| `rashid_pooled_program_km_omega.png` | Programs 2 and 4 separate pooled external survival | SSBMF (ω = 0.15, 50 directions). 616 records, 568 donors, 414 deaths. Each cohort is split at its own median in the direction of the training coefficient. Hazard ratios are stratified by cohort with donor-clustered 95% intervals. Program 5 has HR 0.95 (0.78 to 1.15). |
| `rashid_external_program_hr_boxed_omega.png` | Programs 2 and 4 retain their association directions in all five cohorts | Each line shows a 95% interval for an unadjusted hazard ratio per cohort SD of the program score. The teal box marks hazard ratios below 1 for Program 2, and the red box marks ratios above 1 for Program 4. All five point estimates for both methods fall within the respective box. All five SSBMF intervals for Program 5 include 1. |
| `rashid_enrichment_nes_omega.png` | Programs 2 and 4 retain their enrichment patterns while Program 5 changes | SSBMF (ω = 0.15, 50 directions). Tiles show normalized enrichment scores from the signed gene loadings. Stars mark adjusted p < 0.05 within a program. The new Program 5 has NES −2.89 for DeSurv D1 classical and 1.90 for DeSurv D2 stromal/immune. |
| `rashid_program_loadings_p2_p4_p5_omega.png` | Program 5 has different genes at both loading poles | SSBMF (ω = 0.15, 50 directions). Bars show the ten largest absolute gene loadings at each pole, scaled by the largest absolute loading in the program. Colors follow the training coefficient. Program 5 shares zero of ten genes at either pole with the unit-weight fit. |
| `rashid_program5_expression_heatmap_omega.png` | Training expression across Program 5 score deciles | SSBMF (ω = 0.15, 50 directions). Columns show mean standardized expression by training score decile, with 27 or 28 records in each. Rows are the ten genes with the largest absolute loadings at each pole. |

The five external cohorts were used to evaluate the frozen setting. The restricted model moved the gene loadings and had lower external concordance. Program 5 had weak external survival associations. The registered simulation recovery, false-activity, and convergence gate remains pending. The unit-weight YFB fit remains the working model.

## Verification

The full R suite passed 899 tests with zero failures. The checks reproduced the held-out projection on synthetic data and verified the aggregate concordances, calibration slopes, Cox intervals, Kaplan–Meier summaries, loading ranks, and decile means against the saved scores and training fit. The five cohort scores were computed once. The final scorer run regenerated only the aggregate tables from the private cache.
