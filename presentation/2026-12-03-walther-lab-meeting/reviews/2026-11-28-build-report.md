# December 3 Rashid Lab deck build

Author: Andrew Walther

2026-11-28

The Quarto deck contains 34 timed slides and 18 backups. The slide timings allot 34 minutes 30 seconds, including time to talk
through the exhibits.

## Slide list

| Slide | Title | Minutes | Running minutes |
|---:|---|---:|---:|
| 1 | Title | 0.5 | 0.5 |
| 2 | Outline | 0.75 | 1.25 |
| 3 | Pancreatic cancer has poor survival, and its expression subtypes disagree | 1.25 | 2.5 |
| 4 | Bulk expression combines signals from different cells in a tumor | 0.75 | 3.25 |
| 5 | Gene loadings define a program, and patient scores describe its expression | 0.75 | 4 |
| 6 | A two-step pipeline can miss a program that explains little expression variance | 1.25 | 5.25 |
| 7 | The model writes expression as patient scores times gene loadings | 1.25 | 6.5 |
| 8 | Point-Laplace priors let loadings take either sign and shrink to zero | 1 | 7.5 |
| 9 | Survival enters through a Cox model on expression projected onto the loadings | 1 | 8.5 |
| 10 | The survival weight sets how much the Cox term contributes | 1.25 | 9.75 |
| 11 | Coordinate ascent carries loading uncertainty into the coefficient update | 1.25 | 11 |
| 12 | Expression is screened and standardized within each cohort before fitting | 1 | 12 |
| 13 | Training cross-validation chose five programs on a concordance plateau | 1.25 | 13.25 |
| 14 | The simulation varies a faint program's variance share and its survival strength | 1.25 | 14.5 |
| 15 | The largest concordance gains occur with strong survival | 1.5 | 16 |
| 16 | Joint fitting recovers the faintest program in some strong-survival datasets | 1 | 17 |
| 17 | Supervision moves the fitted loadings toward the faint program as survival strengthens | 1 | 18 |
| 18 | At unit weight the joint risk scores are shrunk toward zero | 0.75 | 18.75 |
| 19 | Two cohorts train the model and five external series test it | 0.75 | 19.5 |
| 20 | Survival contributed little to the PDAC loadings at unit weight | 1 | 20.5 |
| 21 | The joint and two-step fits rank survival similarly in external PDAC series | 1.25 | 21.75 |
| 22 | DeSurv, elastic-net Cox and PurIST score close to the joint fit | 1 | 22.75 |
| 23 | A training cutpoint separates external risk groups in most series | 1 | 23.75 |
| 24 | Program 2 risk groups use each external series’ median | 1 | 24.75 |
| 25 | Program loadings are enriched for known pancreatic cancer expression signatures | 1 | 25.75 |
| 26 | Program 2 contrasts classical-like and basal-like expression | 1 | 26.75 |
| 27 | Signed loadings show how selected genes contribute across programs | 0.75 | 27.5 |
| 28 | Program 2 hazard ratios were below one in all five external series | 1 | 28.5 |
| 29 | Survival supervision helped in the strongest simulation settings | 1.25 | 29.75 |
| 30 | The proposed extension shares patient scores across expression and methylation | 1 | 30.75 |
| 31 | In matched TCGA data, methylation alone and the joint fits predict worse than expression | 1 | 31.75 |
| 32 | Methylation supplied over 80% of shared-score precision in three programs | 1 | 32.75 |
| 33 | Limitations and next steps | 1.25 | 34 |
| 34 | Thank you! | 0.5 | 34.5 |
| 35 | Backup · Questions for the lab | Backup |  |
| 36 | Backup · The coefficient update uses the loading second moment | Backup |  |
| 37 | Backup · Large fixed weights reach the sweep limit | Backup |  |
| 38 | Backup · Survival contributes different shares of loading precision | Backup |  |
| 39 | Backup · Training cross-validation gives similar concordance | Backup |  |
| 40 | Backup · External concordance by cohort | Backup |  |
| 41 | Backup · Program 4 has an acinar pole | Backup |  |
| 42 | Backup · Nonnegative priors lowered cross-validated concordance | Backup |  |
| 43 | Backup · Coefficient intervals undercover at unit weight | Backup |  |
| 44 | Backup · Paired gains by survival setting | Backup |  |
| 45 | Backup · Program 2 risk groups by external series | Backup |  |
| 46 | Backup · Joint and two-step programs correspond one to one | Backup |  |
| 47 | Backup · Cohort preprocessing and the shared baseline hazard | Backup |  |
| 48 | Backup · The submitted seven-program simulation shows the same pattern | Backup |  |
| 49 | Backup · Program 4 and 5 survival by external series | Backup |  |
| 50 | Backup · Enrichment for survival-active programs | Backup |  |
| 51 | Backup · Program scores correlate with published subtype signatures | Backup |  |
| 52 | Backup · Programs 4 and 5 have distinct gene poles | Backup |  |

## Source checks and map decisions

- The title and methods follow submitted Chapter 4 at `prelim-submitted-2026-11-15`.
  Slides 3–13 cover topics from the August lab talk using the November literature
  review and Chapter 4 lines 47–178, 556–636 and 791–836. The 0.519 versus 0.655
  prior comparison is training cross-validation at rank five. The notes
  distinguish simulation checks and training cross-validation from external
  scoring. The stopping rule applies after more than five sweeps.
- The simulation exhibits and notes on slides 14–17 use the November 20 progress
  chapter and `results/benchmark_sim/outputs/yfb_near_threshold_k5_2026-11-19/`.
  They identify the rank-five rerun as post-submission. The realistic setting's
  mean true-risk C is 0.689, rounded to 0.69. The submitted rank-seven study
  is a backup. The calibration comparison comes from a separate study in
  submitted Chapter 4.
- Slides 19–28 use Chapter 4 lines 170–174, 286–449, 646 and 882–929 for
  the cohort counts, survival precision, external concordance, comparators,
  risk groups, and gene programs. The main deck includes the median-split
  Program 2 curves, enrichment, and a landscape loading heatmap. The selected
  enrichment exhibit covers survival-active Programs 2, 4, and 5. The full
  reported enrichment table, signature correlations, and other gene poles
  are backups.
- The extension, comparison, and limitations use Chapter 4 lines 193–213
  and 453–515. The 0.591 expression result includes three nonconverged
  fits out of six. The 0.582 value is from a separate restarted
  comparison. The immune-like program was observed in methylation-only
  fits. The 80% precision result refers to the joint fit.
- The advisor and lab acknowledgements follow the December overnight draft
  and use the SUDDEN layout. A funding source for this talk was not identified.
- The interval-coverage backup uses the November 4 study listed in the
  previous review. The notes identify it as separate from Chapter 4. No
  results were taken from the August talk.

## Figures and scripts

| Script in `prelim-slides/tools/` | Slide outputs |
|---|---|
| `make_schematics.R` | Preprocessing schematic and relabeled simulation design |
| `make_fig_near_threshold_gain.R` | Loading correlations and relabeled paired concordance and recovery figures |
| `make_part3_saved_exhibits.R` | Landscape scaled loadings, selected enrichment, external Program 2/4/5 curves, and correspondence |

The preprocessing schematic reverses two steps from the map to match
`code/preprocess_desurv.R`. Log-scale mean and variance screening precede
within-cohort standardization. The schematic checks the saved 3,000-gene set size and the match between the
2,218 D4 genes and the fitted model. It does not reconstruct the two
cohort-specific screens. The correlation builder checks 240 rows, ten
replicates per arm and cell, and the four faint-program medians. The saved
exhibit builder checks the 30 heatmap genes and reads the existing enrichment
CSV. The Kaplan–Meier panels are conversions of aggregate Chapter 4 PDFs.

## Verification

Independent review checked the title and theme, running totals, numerical
claims against Chapter 4 and the simulation results, and plot labels. The
review corrected the claim titles for concordance and enrichment, made the
rank selection rule explicit, and aligned the Kaplan–Meier backup notes
with the within-series risk tertiles.

RStudio Quarto rendered the deck with no warnings. The rendered HTML has
52 slide sections and 36 embedded exhibit images. The 34 note timings sum
to 34.5 minutes. Title, Outline, take-home and thank-you HTML classes match
the corresponding SUDDEN patterns, the limitations use the same column
structure, and the four local theme files match the reference byte for byte.

The in-app browser rejected the local reference HTML. The visual comparison
and slide-by-slide clipping, whitespace, and text-size checks at 1920 × 1080
remain open.

The repository suite passed 879 tests. It reported a bounded β optimizer
profile-likelihood fallback during its diagnostic fixtures.

## Open for review

Check whether the 34.5-minute script leaves enough time for lab discussion.
On the paired external curves in the backups, check the readability of the
at-risk counts from the room.
