# Rashid Lab and prelim presentations

| Folder | Talk | Date | Status and render source |
|---|---|---|---|
| [2026-04-09-walther-lab-meeting/](2026-04-09-walther-lab-meeting/) | Rashid Lab meeting | 2026-04-09 | Past talk. The final deck is `V3/lab_meeting_april9_V3.qmd`. |
| [2026-06-18-walther-lab-meeting/](2026-06-18-walther-lab-meeting/) | Rashid Lab meeting | 2026-06-18 | Past talk. Deck source is `lab_meeting_june18.qmd`. |
| [2026-08-27-walther-lab-meeting/](2026-08-27-walther-lab-meeting/) | Rashid Lab meeting | 2026-08-27 | Past talk. Deck source is `lab_meeting_aug27.qmd`. |
| [2026-12-03-walther-lab-meeting/](2026-12-03-walther-lab-meeting/) | Standalone SSBMF talk for the Rashid Lab | 2026-12-03 | Standalone deck for rehearsal, with the signed-prior comparison and slide-size validation figures. Render `rashid_lab_talk.qmd`. |
| [prelim-slides/](prelim-slides/) | Prelim Part III | 2026-12-07 | Working deck. Render `ssbmf_talk.qmd`. The trim follows standalone review. |
| [2027-03-25-walther-lab-meeting/](2027-03-25-walther-lab-meeting/) | Rashid Lab meeting | 2027-03-25 | Not started. |
| [resources/](resources/) | Quarto template and assets for the earlier lab talks | 2026 | Shared by the earlier decks. |

From the folder containing the source, use RStudio's Quarto with the source
filename. The existing renders open directly in a browser.

```sh
PATH="$HOME/Library/TinyTeX/bin/universal-darwin:$PATH" \
  /Applications/RStudio.app/Contents/Resources/app/quarto/bin/quarto render ssbmf_talk.qmd
```

The December and prelim decks use the figures and build scripts in
`prelim-slides/`. See the [prelim deck guide](prelim-slides/README.md) for the
rebuild and sync commands.

## December 3 figures

From the repository root, run the following commands before rendering the
December deck. The loading and enrichment exhibits use saved results, and
the fixed-cutpoint curves use saved aggregate results. The program curves use frozen external program scores.

```sh
Rscript presentation/prelim-slides/tools/make_schematics.R --expanded-only --base-devices
Rscript presentation/prelim-slides/tools/make_fig_near_threshold_gain.R
Rscript presentation/prelim-slides/tools/make_chapter_exhibits.R
Rscript presentation/prelim-slides/tools/make_part3_saved_exhibits.R
Rscript presentation/prelim-slides/tools/make_rashid_survival_exhibits.R
```

The preprocessing schematic checks the local saved training gene list.
The saved exhibit script requires `ggplot2` and Poppler's `pdftoppm`.

The survival exhibit script uses the saved rank-five program scores and loadings.
It checks the external projections against the score cache and writes the
series-level hazard ratios to the figures folder. Use `--curves-only` to skip
the external cohort reload and Cox comparisons. See the [fix report](2026-12-03-walther-lab-meeting/reviews/2026-11-28-fix-report.md).
