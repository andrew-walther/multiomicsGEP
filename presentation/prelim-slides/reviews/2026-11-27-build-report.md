# Part III and Rashid Lab build report

Author: Andrew Walther

## Part III build

Built 12 main slides, a backup divider, and 14 supported backups. The last main note ends at 16.0 minutes. Quarto rendered without a warning. Chrome at 1920 × 1080 found no missing exhibits or content bounds below the footer. The three shared theme files match the dissertation scaffold byte for byte.

The build adds the expression-program, two-step versus joint, and simulation-design schematics. The simulation figure script pairs saved fits by seed, expression-variance share, and survival strength. It verifies all 120 pairs, the ten pairs per cell, and the reported gains and recovery counts against the saved summary before exporting the gain figure and a paired-concordance companion. No fits were run. The chapter exhibit script exports the external cohort figure, the Program 2 gene display, and the panel and table graphics from saved chapter inputs.

The coefficient-interval coverage backup remains open. Its cited chapter section compares coefficient priors without providing coverage estimates. The permission profile blocked the first local Quarto cache attempt. Quarto rendered with access to its macOS Sass cache. The installed R cannot load Cairo's XQuartz libraries. The figure scripts report their native PDF fallback. An initial R device attempt overwrote the Git-ignored repository-root `Rplots.pdf`. The schematic script now verifies that a graphics device is open before drawing.

| Slide | Words in title and slide text, excluding exhibit labels and display math |
|---|---:|
| III.0 | 15 |
| III.1 | 11 |
| III.2 | 9 |
| III.3 | 29 |
| III.4 | 16 |
| III.5 | 19 |
| III.6 | 10 |
| III.7 | 11 |
| III.8 | 26 |
| III.9 | 26 |
| III.10 | 21 |
| III.11 | 47 |

## Review and polish

Applied all 10 MUST and six SHOULD findings. The review confirmed the previously missing interval-coverage source and the new backup shows coverage of the projected true-risk coefficient in the fixed-weight study. The source script verifies every saved coverage indicator from the posterior mean and standard deviation. The polished deck has 12 main slides, the backup divider, and 15 backups, for 28 slides.

The notes now introduce PDAC and concordance, describe the axes before reading the simulation result, identify the loading-correlation statistic as a cell median, separate training from external scoring, and scope the methylation comparison to matched TCGA cross-validation. Backup notes explain convergence at the selected rank and distinguish coefficient calibration from changing the loadings. The writing pass shortened titles, varied sentence openings, replaced causal wording for the Program 2 contrast, and rewrote the notes for reading aloud.

One SHOULD remains open on III.11. The author-specified three rows and full project title are both present, and together they exceed the approximate 25-word text guide. A shorter footer title or moving the title to notes would change the approved slide.

The final render had no warnings. At 1920 × 1080, all exhibit images loaded and text and images fit above the footer. All required entries appeared in order, including III-B14, and all note increments summed to 16.0 minutes.

| Slide | Final words in title and slide text, excluding exhibit labels and display math |
|---|---:|
| III.0 | 15 |
| III.1 | 7 |
| III.2 | 9 |
| III.3 | 21 |
| III.4 | 16 |
| III.5 | 21 |
| III.6 | 10 |
| III.7 | 11 |
| III.8 | 24 |
| III.9 | 19 |
| III.10 | 21 |
| III.11 | 35 |

Run Quarto from this directory to rebuild the deck. The exhibit scripts are in `tools/` and keep their PDF and PNG outputs in `figures/`. The chapter and the simulation result files are read-only inputs.

## Rashid Lab build

Built 21 slides with 20.0 minutes of notes. The opening includes the standalone title and requested agenda. The model retains the three equation slides and adds the working Cox update. The results include the simulation design, gain, paired scatter, seven-program replication, calibration, external pancreatic cancer validation, Program 2, and survival precision. The discussion covers matched methylation and expression comparisons, precision imbalance, weighting options, next steps, and the two lab questions. Acknowledgments name Dr. Liu, Dr. Rashid, and the Rashid Lab.

The lab deck uses its own copies of the referenced exhibit PDFs and PNGs and the shared theme. The exhibit scripts live with their primary outputs in the Part III deck. Render `rashid_lab_talk.qmd` with RStudio Quarto from the lab directory. The HTML render reported no warnings, the 1920 × 1080 check found no clipped content or missing exhibits, and note increments match the outline's session blocks.

| Slide | Words in title and slide text, excluding exhibit labels and display math |
|---|---:|
| Lab 01 | 25 |
| Lab 02 | 6 |
| Lab 03 | 8 |
| Lab 04 | 21 |
| Lab 05 | 16 |
| Lab 06 | 21 |
| Lab 07 | 7 |
| Lab 08 | 10 |
| Lab 09 | 11 |
| Lab 10 | 9 |
| Lab 11 | 7 |
| Lab 12 | 10 |
| Lab 13 | 24 |
| Lab 14 | 19 |
| Lab 15 | 9 |
| Lab 16 | 9 |
| Lab 17 | 8 |
| Lab 18 | 20 |
| Lab 19 | 27 |
| Lab 20 | 23 |
| Lab 21 | 10 |

### Review and polish

Applied both MUST findings and all six SHOULD findings. The final calibration slide names its separate simulation studies. The precision slide now distinguishes the five plotted programs from the within-fit active-program summary in Chapter 4. The writing pass clarified the working Cox update, simulation concordance and recovery, the methylation cross-validation and precision results, and the discussion wording. No review findings remain open for the lab talk.

Quarto rendered without warnings. The 1920 × 1080 check found no clipped text or missing exhibits. The deck retains 21 slides and the timing increments sum to 20.0 minutes. Word counts include titles and slide text. Axis labels and data annotations inside the exhibits are additional.

| Slide | Final words |
|---|---:|
| Lab 01 | 27 |
| Lab 02 | 10 |
| Lab 03 | 8 |
| Lab 04 | 21 |
| Lab 05 | 16 |
| Lab 06 | 21 |
| Lab 07 | 7 |
| Lab 08 | 10 |
| Lab 09 | 9 |
| Lab 10 | 9 |
| Lab 11 | 7 |
| Lab 12 | 16 |
| Lab 13 | 24 |
| Lab 14 | 19 |
| Lab 15 | 9 |
| Lab 16 | 9 |
| Lab 17 | 10 |
| Lab 18 | 21 |
| Lab 19 | 26 |
| Lab 20 | 24 |
| Lab 21 | 10 |

## Expanded Part III main deck

The approved follow-up expands the main sequence from 13 to 21 slides and
keeps the notes at 16.00 minutes. There are 38 slides including the backup
divider and 16 backup slides. The November 19 rank-five scatterplots and
recovery counts are in the main deck, the paired-gain line chart is in III-B16,
and the submitted rank-seven simulation stays in III-B4 with a larger figure.
The PDAC sequence introduces cohort roles before external scoring, then shows
loading precision, Program 2 genes, the signed-loading heatmap and external
hazard ratios. The proposed multimodal model precedes its preliminary result.

### Review and polish

| Finding | Disposition |
|---|---|
| III.10 stated a posterior SD threshold for both arms. The simulation runner uses Cox standard errors in the two-step arm. | Clarified both thresholds and defined correct direction after aligning the loadings. |
| III.16 could read as though every Program 2 interval excluded one. | The title now states the direction of the estimates. Notes give the interval result, three excluding one and two including it. |
| III.13 described the slide mean as part of the image and needed to distinguish external discrimination and calibration. | Edited the alt text and notes. The caption reports the equal-weight mean. Notes distinguish per-fit intervals from the paired donor bootstrap. |
| III.15 retained a portrait heatmap with dense gene labels. | Preserved the saved rank-five heatmap at slide height and added a short reading guide beside it. The gene-by-gene discussion can use the separate Program 2 slide. |
| III.20's original notes required about 149 words per minute. | Shortened the notes and kept the planned 0.80 minutes. The full main script is 1,779 words, about 111 words per minute before pauses. Rehearsal should check time needed to orient to the figures. |
| III.3 and III.6 pointed to the external comparator section for how the two-step fit uses the projection. | Corrected those source references to the model and comparator definition. |

The expanded exhibits read the saved simulation metrics, rank-five aggregate
results and Chapter 4. The simulated gain and recovery counts are checked
against all 12 saved cell summaries. The main slides label the simulation as
post-submission in the notes. Chapter sources and results were read only. The
plain-language pass covered the revised titles, on-screen text and speaker notes.

Quarto rendered without warnings. The 1920 × 1080 browser pass verified that
all 38 slides and their exhibits loaded with no flagged overflow. Full-size
screen captures were used to inspect the model, figure and closing slides.
The notes sum and each running total were checked, and the regenerated
outline indexes 38 slides. The figure scripts used Quartz for vector output
on this machine. A timed rehearsal and committee interpretation of the
external evidence remain open for review.
