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
