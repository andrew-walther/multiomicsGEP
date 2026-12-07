# Prelim slide handoff for the survival supervision results

Andrew Walther • December 6, 2026

Use the updated Part III PNGs in `/Users/ajwalther/GithubProjects/bios-dissertation/slides/prelim/draft/figures/part3/`. The slide source is `/Users/ajwalther/GithubProjects/bios-dissertation/slides/prelim/draft/prelim_deck.qmd`. The slide numbers below are from the current rendered deck. The backup counter starts again after the backup divider. Use the menu titles to locate slides if other edits move them.

## Results and source files

Analysis worktree: `/Users/ajwalther/GithubProjects/multiomicsGEP-omega-weight` on `ssbmf/omega-exhibits`.

- [Findings, draft slide titles, and fig-notes](../findings/2026-12-07-omega-exhibits-findings.md). Includes the program mapping, concordance and calibration by cohort, hazard ratios, enrichment, and loading results.
- [Figure output directory](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/) with the PNGs and aggregate CSVs. [Number-source ledger](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/NUMBER-SOURCES.md) · [Frozen configuration](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/config.yml).
- Training evidence for the three attempted fixes is in the [normalized weighting findings](../findings/2026-12-06-omega-weight-screen-findings.md), [coefficient-control findings](https://github.com/andrew-walther/multiomicsGEP/blob/55f280b25dee3737961794d4955175cb463b5ad6/docs/findings/2026-12-07-omega-separation-screen-findings.md), and [leading-direction findings](../findings/2026-12-07-omega-topr-screen-findings.md).
- [What we tried](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/omega_steps_table.md) is a four-row source table for a backup slide or main-slide speaker notes. It covers weighting alone, restraining coefficients, restricting the expression directions in the Cox term, and the cost to reconstruction and concordance.

The PNGs and aggregate tables are ready to use. Use the figures and aggregate tables in the deck. Patient-level fits and scores stay in ignored `data/`.

## Main results and methods backup

| Current slide or placement | PNG | What it shows |
|---|---|---|
| Main 51 · Rank selection | `rashid_omega_rank_omega.png` | Mean held-out within-cohort C at K = 3–7 with ±1 fold SE for the fixed survival setting and the two-step EBMF reference. K = 5 is the previously chosen working rank. This plot is a comparison at fixed ω and 50 directions. |
| Main 52 · Loading precision, left panel | `rashid_pdac_precision_omega.png` | Per-program directional share of loading precision supplied by survival. Compare SSBMF (w = 1) with SSBMF (ω = 0.15, 50 directions). The x-axis is logarithmic. |
| Main 52 · Loading precision, right panel | `rashid_loading_correlations_omega.png` | Full signed 5×5 loading-correlation matrix for the new SSBMF fit against EBMF, in the original slide 52 format. Place it next to the precision PNG in the deck. Program 5 rounds to 0.15 in the matrix. Its full value is 0.1547. |
| Optional matched-correlation backup | `rashid_program_correspondence_omega.png` | Matched absolute correlations under both SSBMF settings. This is a compact comparison of the matched pairs. |
| New methods backup, alongside “What we tried” | `rashid_omega_path_omega.png` | Program 5’s loading correlation and directional share versus ω, using full expression scores or 10, 25, or 50 leading directions. Shading marks separation for full expression scores. The right panel is K = 5 CV C with the two-step band. Only settings taken to CV have held-out points. |

The main-slide result is that survival changed Program 5. Its directional share rose from 0.0153% to 94.1% and its EBMF loading correlation fell to 0.155. The four other matched loading correlations stayed at about 0.997 or higher. At K = 5, held-out training CV C was 0.641 versus 0.644 for two-step EBMF. Training reconstruction RMSE rose from 0.7531 to 0.7758, an increase of 3.0% relative to the expression-only baseline. The external comparison below shows the cost of this setting. Main 53, Proposed fix, can describe the completed training screen. Main 54, Take-home, can pair the Program 5 loading change with the external concordance result.

## Updated real-data backups

| Current backup slide and menu title | PNG to use | What it shows and what to revise |
|---|---|---|
| 73 · B: External performance | `rashid_external_performance_omega.png` | External concordance and calibration by cohort. Retitle to state that the new SSBMF has lower external concordance than two-step EBMF. The equal-cohort means are 0.583 and 0.631. All five restricted-fit calibration slopes and their 95% intervals are below 1. |
| 74 · B: Program survival | `rashid_pooled_program_km_omega.png` | Pooled within-cohort median-split Kaplan–Meier curves for Programs 2, 4 and 5. The HRs are 1.52, 1.45 and 0.95, respectively. The donor-clustered 95% interval for Program 5 is 0.78 to 1.15. For Program 2 the higher-risk group has the lower score. For Programs 4 and 5 it has the higher score. |
| 75 · B: External hazard ratios | `rashid_external_program_hr_boxed_omega.png` | Cohort-specific unadjusted HR per cohort SD for Programs 2, 4 and 5. The Program 2 box covers HR < 1 and the Program 4 box covers HR > 1. For Programs 2 and 4, all five point estimates per method fall inside the respective boxes. All five SSBMF intervals for Program 5 include 1. Update the old near-overlap claim, particularly for Program 5. The unboxed `rashid_external_program_hr_omega.png` displays the same estimates. |
| 76 · B: Gene-set enrichment | `rashid_enrichment_nes_omega.png` | Signed normalized enrichment scores for Programs 2, 4 and 5. Programs 2 and 4 largely retained their patterns. For Program 5, DeSurv D1 classical NES is −2.89 and D2 stromal/immune is +1.90. The old mitotic-spindle and EMT results no longer meet adjusted p < 0.05. |
| 87 · B: Program 2 and 4 poles. Can also replace 77 · B: Signed loadings if that slot is preferred | `rashid_program_loadings_p2_p4_p5_omega.png` | Signed bars for ten genes per pole for Programs 2, 4 and 5. This matches the bar format on 87. If used on 77, revise the old heatmap explanation for the six bar panels. Program 5 shares zero of ten genes at either pole with the corresponding unit-weight pole. |
| New backup after the signed gene-loading slide | `rashid_program5_expression_heatmap_omega.png` | Training expression averaged over ten Program 5 score deciles for the top ten positive and ten negative genes. Each column summarizes 27 or 28 training records. This is a training expression figure and has no direct counterpart in the current deck. |

There is also a table slot at **backup 79 · B: External concordance**. If using that slot for the new fit, use the [cohort concordances](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/external_cindex_omega.csv), [paired intervals](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/external_paired_diff_omega.csv), and [donor-pooled difference](../../results/benchmark_sim/outputs/omega_exhibits_2026-12-07/external_paired_diff_donor_omega.csv). Backups 80–84 use the historical comparator, fixed-cutpoint, and individual-cohort Kaplan–Meier analyses. Identify those slides as historical if retained.

## Labels and interpretation

- **SSBMF (w = 1)** means the historical working fit with unit Cox weight and full expression scores. Its equal-cohort external C was 0.630. That fit and EBMF had similar external concordance.
- **SSBMF (ω = 0.15, 50 directions)** is the frozen K = 5 fit with estimated gene precision and survival restricted to the leading expression directions. Its expression weight was 0.85. Cox weight was ωNP/d, about 653.4 in the full training fit.
- The new fit’s external equal-cohort difference versus EBMF was −0.047 (donor-bootstrap 95% CI −0.082 to −0.013). Calibration slopes ranged from 0.116 to 0.320. The scores implied log-hazard differences that were too large for these five cohorts.
- Use the model setting in the fig-notes for the pooled survival, enrichment, signed loading, and Program 5 expression slides. Add the preliminary wording as editable slide text. For external slides, use “Preliminary. Model selection used training cohorts only. Results shown are external. Simulation gate pending.” For training-only results, use “Preliminary: training cohorts only, simulation gate pending.”
- The Program 5 name follows the one-to-one working-label assignment. Its correlation with the old Program 5 is only 0.155. Programs 2 and 4 retained their external association directions. The simulation recovery, false-activity, and convergence gate remains pending. Present the loading change as a preliminary result, with the external concordance loss alongside it.
