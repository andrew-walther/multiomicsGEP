# December Rashid Lab deck fix report

Author: Andrew Walther
Date: 2026-11-28

Slide numbers in the tables refer to the reviewed deck unless marked as rendered numbers.

## Review and author decisions

| Item | Disposition |
|---|---|
| MUST-FIX 1 and 2, author notes 14 and decisions c | Redrew all four Kaplan–Meier exhibits from the saved rank-five outputs. Slide 23 names the frozen 0.618 training-SD cutpoint. Slide 24 and backup 49 give the series-median rule and the adverse training direction. Slide 24 explicitly identifies below-median Program 2 scores as higher risk. Backup 49 gives Programs 4 and 5 their own headings. Backup 45 retains the distinct tertile comparison, with lower, middle and higher risk groups and a tertile fig-note. |
| MUST-FIX 3 and decision i | Backup 48 panels use the observed true-risk C ranges from the saved rank-seven runs. The fig-note explains fixed SSBMF weight 5. |
| MUST-FIX 4 and decision h | Verification withdrew the proposed number change. Slide 8 still shows 0.519 and 0.655 at rank five, with the citation corrected to Chapter 4 line 795. Backup 42 identifies rank seven. |
| MUST-FIX 5 and decision b | Archived backup 43 in `archive/2026-11-28-coefficient-coverage-slide.qmd`. The 6/30 and 0/30 counts do trace to the November 4 fixed-weight grid metrics, but its runner uses the historical rank seven. The rank-five simulation results do not contain equivalent interval coverage. |
| MUST-FIX 6 and author note 9 | Slide 18 labels the slopes and wₛ = 1 and defines its calibration reference. The SSBMF slopes come from the separate fixed-weight study. The EBMF slopes come from the cross-validated-weight study with the same generator. |
| SHOULD-FIX A, simulation bridge and timing | Slides 14 and 29 connect realistic survival to PDAC. Slides 11, 18 and 27 remain in the main talk for rehearsal. |
| SHOULD-FIX B, slides 16, 29 and 31 | Distinguished Cox standard errors from posterior SDs. Scoped Program 2 to point estimates in five series and intervals excluding one in three, identified both fits beside their mean C, and quantified the faint-program comparison. The methylation slide leads with shared and assay-specific variation and distinguishes the prediction runs that gave 0.591 and 0.582. |
| SHOULD-FIX C, slide 34 and take-home | Gave the advisors' full names, cited Young's dissertation as single-author work, and expanded the take-home with the PDAC context and the supervision-weight next step. |
| SHOULD-FIX D, B46 | Replaced the correspondence PDF with a single rank-five SSBMF–EBMF loading matrix. The historical comparison is omitted from this exhibit. |
| SHOULD-FIX E, language and timing of evidence | Defined C, loading precision, true-risk C, NES and ADEX. Explained EBMF followed by Cox on slide 6 and named the fits throughout the main comparison. Consolidated the spoken post-submission flag on slide 15. |
| Author notes 1–7 | Added citations and the study aims, explained the basis for the schematics, moved new-patient scoring into a callout, expanded the preprocessing sequence, labeled the one-SE rank threshold and added SE bars, explained true-risk C, and made the recovery table order explicit. |
| Author note 8 and decision d | Added the absolute-correlation reference and the activity and sign conditions. Separated the three variance-share panels. The optional threshold-sensitivity backup remains out: the saved SIM5 metrics contain absolute correlation and the combined recovery flag at 0.7. The fit files contain loadings and coefficients, but lack the posterior SDs and Cox SEs needed to verify the activity condition independently at 0.5 and 0.8 without reconstructing fits. |
| Author notes 10–13 and decisions d–e | Labeled external validation, added the donor overlap and repeat, marked the active and zero-coefficient programs, defined both prediction metrics and their dashed references, and added the SSBMF reference row and comparator fitting details. |
| Author notes 15–18 and decisions f–g | Named the gene-set families, explained enrichment and the Program 2 poles, added loading bars, labeled both heatmap axes, and showed both external HR estimates where their rounded values differ. |
| Author notes 19–23 | Quantified the take-home card, set the multimodal equations in LaTeX, described separate loading priors and feature counts, reframed the matched TCGA comparison, and revised limitations and next steps. The highest-methylation joint program is left unnamed as a match to the methylation-specific program because the chapter does not establish that correspondence. |
| NITs and follow-up | Added short menu labels, reduced schematic label collisions, labeled the rank-seven reference line, and cleaned up the card and title wording. Kept the Program 4-only and Program 4/5 backups available for their different audiences. Centered the two tables on rendered slides 50 and 51. |

## Numbers and sources

- Rank selection and SE bars use the Chapter 4 rank table (lines 750–765), with a check that the one-SE rule selects rank five. The signed versus nonnegative card cites line 795. The archived coverage values come from `results/benchmark_sim/outputs/yfb_survival_weight_2026-11-04/grid/metrics.csv`.
- True-risk concordance, recovery, and rank-five loading correlations use `yfb_near_threshold_k5_2026-11-19/metrics.csv` and `cell_summary.csv` under `results/benchmark_sim/outputs/`. Rank-seven panel ranges use the corresponding `yfb_near_threshold_2026-11-05/metrics.csv`.
- Cohort and donor counts, risk cutoff and calibration use Chapter 4 lines 229–246, 298–340, 375 and 646. Comparator inputs and reference C use the saved `s12/` and `prompt6_comparators/` tables. Published program enrichment and loadings use `prelim_ch4/programs_enrichment.csv`, `gene_lists_k5.csv`, and the SSBMF full fit. Multimodal numbers come from Chapter 4 lines 453–482.
- `rashid_program_hr_comparison.csv` contains the 15 per-series, per-SD point estimates and Wald intervals for both methods. The script matches signed columns using loading correlations, checks SSBMF projections against the frozen score cache, and fits a separate Cox model for each oriented EBMF score. The maximum absolute HR difference is 0.006042 for Program 5 in PACA-AU RNA-seq. Program 5 also differs at two decimals in PACA-AU array. The plot uses separate markers and intervals for the two fits.

| External series | Program 2 SSBMF / EBMF | Program 4 SSBMF / EBMF | Program 5 SSBMF / EBMF |
|---|---:|---:|---:|
| Dijk | 0.6379 / 0.6379 | 1.1521 / 1.1507 | 0.7515 / 0.7514 |
| Moffitt | 0.9047 / 0.9047 | 1.0223 / 1.0216 | 0.8960 / 0.8954 |
| PACA-AU array | 0.8034 / 0.8033 | 1.5015 / 1.5002 | 1.1165 / 1.1148 |
| PACA-AU RNA-seq | 0.7207 / 0.7205 | 1.7626 / 1.7576 | 1.4286 / 1.4225 |
| Puleo | 0.7163 / 0.7163 | 1.2119 / 1.2094 | 0.9599 / 0.9587 |

## Figure scripts and checks

- `make_rashid_survival_exhibits.R` draws the four landscape Kaplan–Meier exhibits, signed Program 2 loading bars, loading correspondence matrix and the external forest plot. It writes an aggregate table and does not export patient-level scores.
- `make_chapter_exhibits.R` draws the rank, cohort, loading-precision, prediction and comparator panels and tables and the rank-seven comparison. `make_fig_near_threshold_gain.R` draws the paired validation C, recovery and loading-correlation figures. `make_schematics.R` draws the preprocessing, program, workflow and simulation schematics. `make_part3_saved_exhibits.R` draws the signed loading heatmap from the fitted rank-five loading matrix and verifies selected genes against the ranked lists.
- The main deck retains 34 timed slides totaling 34.5 minutes. Archiving the coverage exhibit leaves 17 backups, for 51 slides in the HTML. The chapter source and prelim Part III deck are outside this revision.
- Rendered with RStudio Quarto and captured all 51 slides at 1920 × 1080 in headless Chrome after the equations finished typesetting. Inspected each slide and confirmed the centered tables on 50 and 51. The final render has no visible clipping. Several short method and backup slides remain sparse, and the smallest labels in the paired-concordance and enrichment exhibits fall below the approximate 20 px target. Those are the remaining layout issues for rehearsal.
