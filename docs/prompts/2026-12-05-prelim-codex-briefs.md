# Codex briefs for the 12/7 prelim

Written 2026-12-05, revised 2026-12-06. The plan they carry out is
[`docs/plans/2026-12-04-lab-meeting-issues-plan.md`](../plans/2026-12-04-lab-meeting-issues-plan.md).
Read its Sections 1–4 first.

Run the briefs **one at a time, in order**: A, then B, then C only if B qualifies.
Within Brief A, do the items one at a time as well.

## Rules for every brief

- Read `AGENTS.md` in each repository you touch and follow it.
- **Prose:** plain and literal, no semicolons or dashes as punctuation, American
  English, "fit" (not "fitted") as a participle.
- **Wording fixed by Andrew:** "patient weights" for L, "gene loadings" for F, "score"
  for YF. External SSBMF and EBMF concordance is "similar".
- **Commits:** no tool-attribution or Co-Authored-By lines. The author is Andrew
  Walther. Commit each accepted change with a detailed message, and push at the end of
  a brief.
- Stop and report instead of working around a blocker.

---

## Brief A: prelim deck edits, previewed one at a time

**The presented deck is `bios-dissertation/slides/prelim/draft/prelim_deck.qmd`**, which
renders to `prelim_deck.html`. Edit it directly. **Never run `assemble_prelim.py` or
`make_prelim_part3.py`**, because they regenerate Part III and would erase these edits.
Edit only Part III: main slides 43–61 and the "Backup - Part III" section. Slide numbers
count the title slide as 1.

Before starting, run `git status` in bios-dissertation and confirm that the working tree
is clean.

**Preview protocol, for every item:**

1. Draft the change.
2. Build a preview without touching the deck. Copy `prelim_deck.qmd` to
   `slides/prelim/draft/preview/preview.qmd`, a folder that must be git-ignored (add it
   to `.gitignore` if it is not). Apply the change there and render it with
   `/Applications/RStudio.app/Contents/Resources/app/quarto/bin/quarto render`.
3. Save a PNG thumbnail of each changed slide with headless Chrome at 1920×1080, using a
   `#/<slide-index>` URL. Use the `--print-to-pdf` page approach only if screenshots
   fail.
4. **Stop and show Andrew:** the slide text (old → new), the thumbnail paths and any
   notes changes. Wait for "accept", "edit: …" or "reject".
5. On accept, apply the change to `prelim_deck.qmd`, re-render and commit. On edit,
   revise and preview again.

**Items, in order:**

**A1. Slide 51 (rank selection): EBMF card (#10).**
- Add a short card under the figure: "EBMF under the same cross-validation also selects
  K = 5."
- Add one notes bullet before `-----` and a `**Question: EBMF rank.**` item after it.
  The item gives:
  - K = 5 in 4 of 5 partitions for the repository fit and 3 of 5 for flashier
  - K = 5 on the averaged curve for both
  - flashier's own greedy rank is at least 50
  - at unit weight SSBMF is effectively EBMF, so it does not pick a smaller K, unlike
    DeSurv against NMF
- Sources: `multiomicsGEP/docs/findings/2026-12-04-ebmf-rank-cv-findings.md` and
  `multiomicsGEP/docs/notes/2026-12-04-ebmf-rank-issue-reply-and-slide-draft.md`.

**A2. External-scoring wording (#12).**
- Replace every "scored once" phrasing in the Part III slides and notes with: **"All
  settings of the final model were selected by cross-validation in the training
  cohorts."** These phrasings include "held out and scored once" and "froze the fits and
  scored ... once", on the data slide (47) and the moved external-performance slide.
- Add a `**Question: external scoring history.**` item to slide 47. It says that the
  external cohorts were scored during earlier development, and that the 2026-11-12
  training-only redo re-chose K (7 → 5). It also says every alternative screen or
  scaling had lower training-CV C than the one kept. Source:
  `multiomicsGEP/results/benchmark_sim/outputs/training_cv_redo_2026-11-12/paired.csv`.

**A3. Slide 40 (aims), item 1 (#13).**
- Proposed text: "Model molecular data and survival together, with posterior
  uncertainty for the survival associations."
- Add a notes item saying interval calibration is still being checked: in simulation at
  p = 2,000 and w_S = 1, the 95% intervals covered the true coefficient in 0 of 30 fits.
- Check the slide's notes and the spoken script for "quantify", and propose matching
  edits.

**A4. New proposal slide after slide 52.**
- **Only start after Andrew confirms the content in plan Section 3.6.**
- Start from the reviewed preview
  `bios-dissertation/slides/prelim/draft/preview/proposal_preview.qmd`, plus any edits
  Andrew gives. Insert that slide, with its notes, after slide 52. The preview file
  also holds a backup slide, "From the likelihood to the weighted ELBO". Insert it at
  the start of "Backup - Part III", after the five moved real-data slides from A5 if
  those are already in.
- Keep the text short. Let the equation and its notation carry the slide (issue #7).
  Set its footer part to match the neighboring slide.

**A5. Move slides 53–57 to backup, and revise slides 58 and 60.**
- Move the five real-data result slides, with their notes and unchanged, to the start
  of "Backup - Part III". Use that section's backup format: the `Backup &middot;` title
  prefix, the `.backup-slide` class, and a footer and menu title like their neighbors'.
- Preview revised versions of slide 58 (take-home) and slide 60 (limitations and future
  work):
  - Keep the simulation findings and the limitations.
  - Replace the PDAC external numbers with the problem stated plainly. At unit weight,
    survival supplied under three parts per million of loading precision and the PDAC
    loadings matched EBMF.
  - Point to the proposal slide.
- Make sure no main slide or note cites a moved result as if it were shown.

**A6. Slide 50 (#8): distribution variants.**
- In `multiomicsGEP/presentation/prelim-slides/tools/make_fig_near_threshold_gain.R`,
  add two extra outputs from the same data and checks:
  - `rashid_faint_recovery_loading_violin.png`: SSBMF and EBMF violins side by side in
    each survival panel, with the 10 dataset points jittered on top, median marks, the
    0.7 line and the recovery counts
  - `..._box.png`: the same layout with boxplots
- Keep the current figure. Show all three to Andrew. Swap the slide only if he picks a
  new one (copy it to `bios-dissertation/slides/prelim/draft/figures/part3/`).
- Commit the script change in multiomicsGEP on `main`.

**A7. Final check.**
- Render the deck.
- Check every changed slide and its neighbors at 1920×1080: no overflow, math renders,
  backups display.
- Recompute the Part III running-time markers (about 145 words per minute) if slides
  were added or moved.
- Commit and push bios-dissertation. Report a per-slide summary.

**Optional, only if Andrew asks afterward:** port the accepted edits to
`multiomicsGEP/presentation/2026-12-03-walther-lab-meeting/rashid_lab_talk.qmd` and/or
`multiomicsGEP/presentation/prelim-slides/ssbmf_talk.qmd`.

---

## Brief B: derivation check, then the ω experiment (multiomicsGEP)

**Runs in Codex alongside Brief A, in its own git worktree** (Andrew approved the
worktree on 2026-12-06). Brief A's session edits `bios-dissertation` and commits one
figure script to multiomicsGEP `main` in the main checkout, so leave that checkout on
`main` and never switch its branch. Set up:

```bash
cd /Users/ajwalther/GithubProjects/multiomicsGEP
git worktree add -b ssbmf/omega-weight ../multiomicsGEP-omega-weight ssbmf/survival-supervision-yfb
cd ../multiomicsGEP-omega-weight
ln -s /Users/ajwalther/GithubProjects/multiomicsGEP/data data
echo "/data" >> "$(git rev-parse --git-common-dir)/info/exclude"
git status --short   # must not list data
```

The ignored `data/` folder (patient-level inputs) is not copied into a worktree, so it
is linked from the main checkout. `.gitignore` ignores `/data/` only as a directory, and
git sees the link as a file, hence the exclude line. Do all Brief B work, commits and the
branch push from `../multiomicsGEP-omega-weight`. Patient-level
inputs and fits stay under the ignored `data/` and are never committed. Do not touch the
external cohorts. Remind Andrew that the registered recovery, false-active and
convergence gate governs adoption. This screen does not adopt anything.

**B0. Derivation note.** Write
`derivations/SSBMF-YFB-model-derivations/components/omega_weight/2026-12-06-omega-weight-note.qmd`
(and render it to PDF). It covers, following plan Section 3.2:

1. The exact joint likelihood. The weighted, normalized ELBO_ω, with (1 − ω)/(NP) on
   the expression term and ω/d on the Cox term (and the N alternative).
2. Why the KL terms keep their form, and why their scale relative to the likelihood
   still matters. The KL terms are divided by NP, which is the same as multiplying only
   the likelihoods by NP. Multiplying the whole objective by a constant would not change
   the maximizer. Show that this gives expr_weight = 1 − ω and w_S = ω · NP/d with KL
   unchanged, and that the w_S-only form (expression weight 1) is
   w_S = ω/(1 − ω) · NP/d.
3. Which precision and mean terms take the weights in the L, F, β and τ updates (the
   F-combination equation A_F = A_gen + w_S A_surv, B_F = B_gen + w_S B_surv), and
   whether the τ update changes under the c = NP choice.
4. A cross-check against:
   - `SSBMF-YFB-model-derivation-full.pdf`, the ELBO and the F update
   - `derivations/SSBMF-LB-model-derivations/MF_Derivations_UpdateAlgo_REVISED.pdf`,
     eq. 6, page 4
   - DeSurv `src/functions.cpp`: `calc_loss_cpp` (normalization by ‖X‖² and events) and
     `update_W_damped_backtrack` (gradient share)
   The DeSurv source and papers are also in
   `~/Library/CloudStorage/OneDrive-UniversityofNorthCarolinaatChapelHill/UNC Dissertation (Liu)/papers/DeSurv`.
5. A code check that `w_S` in `code/fit_ssbmf_yfb.R` enters the F update, the β update
   and the ELBO trace exactly as the note says. State the `survival_block_weight`
   setting to use, and whether KL(q(β)) is weighted.
6. A small numeric check, in the style of `verify_derivation.R`: on a tiny problem, the
   coordinate update under the weighted ELBO matches a brute-force maximization.
7. The ω → w_S table for the training data (N = 273, P = 2,218, d = 139).
8. Three caveats from the 12/6 review, stated in the note:
   - ω is a larger survival weight on a bounded scale (ω = 0.025 ≈ w_S 110,
     ω = 0.3 ≈ w_S 1,870), so the grid is dense near 0.
   - Survival's per-gene precision share still falls roughly as 1/P, so ω is not fully
     dataset-invariant.
   - E[ℓ_Cox] is the existing quadratic surrogate, so the objective is the surrogate
     bound the fitter already uses. With survival at power ωNP/d and KL(q(β)) at weight
     1, watch for separation (large E[β], training C near 1).
   ω ranges over [0, 1). ω = 1 is excluded.

**This brief runs overnight while Andrew sleeps.** Do not stop for review after B0.
Stop only if the numeric check (item 6) or the code check (item 5) fails. Claude
reviews the note and the results in the morning, before anything reaches the deck.

**B0b. Opt-in expression weight (after B0's checks pass).** Add an argument to
`fit_ssbmf_yfb()` (for example `expr_weight`, default 1, which leaves the fit unchanged)
that multiplies the expression precision and mean contributions in the L and F updates,
as derived in B0. Write tests first:
- the default reproduces the current fit exactly
- expr_weight = 1 with w_S = 0 reproduces EBMF
- the c = NP form at ω reproduces the hand-computed update on a tiny problem

Run `Rscript tests/run_tests.R`. All tests must pass.

**B0c. Opt-in fixed τ (decided 2026-12-06).** The canonical fitter had no fixed-τ
option. Add `tau_fixed = FALSE` and `tau_init = NULL` to `fit_ssbmf_yfb()`. When
`tau_fixed = TRUE`, skip the τ update, keep `Tau = tau_init`, and compute the expression
term of the objective trace at that τ (times `expr_weight`). Stop with an error unless
`tau_init` is a positive vector of length P. Tests first: the default reproduces the
current fit exactly, and Tau equals `tau_init` at every iteration. Guarded updates are
not implemented. Instead, every B2 and B3 fit records the iterations in which the
objective fell by more than the tolerance, and a falling trace counts as non-converged.

**B1. Register** `docs/plans/2026-12-06-omega-weight-screen-plan.md`, with a README row
and an attempts-log line. It records:
- the mapping and the grids
- the τ arms
- the metrics
- the layered criteria (plan Section 3.5)
- the results-slide criteria (plan Section 4)

**B2. Full-data fits at K = 5** on the 273 training patients
(`data/training_cv_redo_inputs_2026-11-12.rds`, D4 per-cohort z-scored input).
- **Grid:** ω ∈ {0, 0.005, 0.01, 0.02, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9} (dense near 0, where w_S passes the values that failed before). The primary form is
  c = NP: expr_weight = 1 − ω and w_S = ω · NP/d, with d = 139 deaths. Cross it with τ
  per gene (default) versus τ fixed at the ω = 0 fit's values. Also run the w_S-only form
  (expr_weight = 1, w_S = ω/(1 − ω) · NP/d) at ω = 0.1 and 0.3 as a check.
- **Settings:** `canonicalize = TRUE`, point-Laplace priors, no pruning, max_iter 300,
  and the existing guarded updates if they apply. Read the code for the argument names.
  Add no new model code beyond B0b.
- **Report for each fit:**
  - convergence
  - the objective trace
  - survival share of loading precision per program (median, p90, directional)
  - matched |r| with the ω = 0 fit
  - E[β] and SD(β)
  - min τ
  - training C (a jump toward 1 signals separation)
  - expression log likelihood and reconstruction RMSE
  - loading norms

**B3. Overnight joint CV** over K ∈ {3, 4, 5, 6, 7} × the ω values whose full fit
converged in B2. Use the better τ arm, the seed-2026 folds from
`results/benchmark_sim/run_training_cv_redo.R` and held-out within-cohort C
(`lfp_concordance`). Run in the background with several cores. Non-converged folds stay
in the denominators.

**B4. Findings note**, `docs/findings/2026-12-06-omega-weight-screen-findings.md`.
- Tables for B2 and B3.
- The layered verdict (engagement, movement, generalization), stated literally.
- Whether any ω meets the results-slide criteria.

A null result is a valid result. Commit on `ssbmf/omega-weight` and push the branch.
Do not merge it.

---

## Brief C: results slide (only if B4 meets the criteria and Andrew approves)

- Build one figure in `multiomicsGEP/presentation/prelim-slides/tools/` from the B
  CSVs: survival share and matched |r| against ω, and held-out C against ω with SEs.
- Preview a slide after the proposal slide, titled "Preliminary: …", with the note
  "training data only, simulation gate not yet run". Use the Brief A preview protocol.
- No external-cohort results.

---

## Brief D: top-r survival screen (12/7 morning, paste as written)

```text
New registered screen in the same worktree (../multiomicsGEP-omega-weight). Cut branch ssbmf/omega-topr from ssbmf/omega-weight. Same rules: training cohorts only, patient-level fits under ignored data/, no external cohorts, do not merge.

Motivation: docs/findings/2026-12-07-omega-separation-screen-findings.md shows that restraining β does not move the separation cliff at ω ≈ 0.10, which suggests separation runs through low-variance gene directions in the scores (p > n), not through β's size.

1. Add an opt-in argument survival_rank = NULL to fit_ssbmf_yfb(). When set to r, compute the rank-r SVD of the training Y (Y = U D Vᵀ) and use Y_r = Y V_r V_rᵀ in place of Y in every survival term: the Cox score η = Y_r F β, the survival contributions to the F and β updates, and the Cox term of the objective trace. The expression term keeps the full Y. Store V_r in the fit. For held-out scoring, use η_test = Y_test V_r V_rᵀ F β with the training V_r. Derive the changed F and β survival terms in a short addendum to the omega-weight derivation note, and extend the numeric check to cover survival_rank.
2. Tests first: survival_rank = NULL reproduces the current fit exactly; survival_rank = min(N, P) reproduces the same fit as NULL to numerical tolerance; with survival_rank = r, η lies in the span of Y V_r; held-out scoring uses the training V_r. Run tests/run_tests.R, which must pass.
3. Register docs/plans/2026-12-07-omega-topr-screen-plan.md (README row, attempts-log line) before fitting. Grid at K = 5, estimated τ, the B2 settings: r ∈ {10, 25, 50} × ω ∈ {0.05, 0.08, 0.10, 0.15, 0.20, 0.30}. Report the B2 metrics: convergence, objective drops, training C, directional share, min matched |r|, E[β], SD(β), reconstruction RMSE.
4. Joint CV over K ∈ {3,…,7}, seed-2026 folds, two-step reference, for fits that converge with training C < 1 and min |r| < 0.95. Recompute V_r on each fold's training rows. Non-converged folds stay in the denominators.
5. Findings note docs/findings/2026-12-07-omega-topr-screen-findings.md with a literal layered verdict. Commit and push the branch.
```

---

## Shared settings for Briefs E and F (decided 2026-12-07)

- **Configuration, fixed before any external scoring:** K = 5, estimated τ, the c = NP
  objective (expr_weight = 1 − ω, w_S = ω · NP/d), `survival_rank` r = 50, ω = 0.15,
  and otherwise the B2 settings. This is the plateau rule: the smallest ω at r = 50
  where program 5's movement levels off (matched |r| 0.155, directional share 94%,
  RMSE +3%, held-out C 0.641 vs 0.644). K stays 5 (the 11/12 training CV and EBMF both
  choose it). The top-r CV over K = 3–7 was flat within one fold SE. A full joint
  (K, r, ω) CV is post-prelim work.
- **Wording on slides and in notes:** "survival restricted to the leading expression
  directions", never "top-r". Plain words a committee reads cold.
- **Label every new result** "Preliminary: training cohorts only, simulation gate
  pending". The code on `ssbmf/omega-*` has not had its independent review yet.
- **Work in the worktree** `../multiomicsGEP-omega-weight` on a new branch
  `ssbmf/omega-exhibits` cut from `ssbmf/omega-topr`. Keep the main checkout on `main`.
  Patient-level inputs, scores and fits stay under ignored `data/`. Commit only
  aggregate outputs. Do not merge. Do not edit `bios-dissertation` (deck edits run in a
  separate session with previews). Write finished PNGs to
  `results/benchmark_sim/outputs/omega_exhibits_2026-12-07/` and copy them to
  `bios-dissertation/slides/prelim/draft/figures/part3/` with an `_omega` suffix.
- **Match the existing figure style** in
  `presentation/prelim-slides/tools/make_rashid_survival_exhibits.R` (fonts, colors,
  sizes for 1920×1080 slides).

## Brief E: main-deck figures from existing aggregates (no new fits)

Read the three omega findings notes (`docs/findings/2026-12-06-omega-weight-screen-findings.md`,
`2026-12-07-omega-separation-screen-findings.md`, `2026-12-07-omega-topr-screen-findings.md`)
and their aggregate CSVs. Write one script,
`presentation/prelim-slides/tools/make_omega_exhibits.R`, that builds:

1. **`rashid_omega_rank_omega.png`**, the counterpart of slide 51's `rashid_rank.png`:
   held-out within-cohort C by K = 3–7 for the fixed configuration (r = 50, ω = 0.15),
   with fold SE bars, beside the two-step EBMF reference by K. Same layout as the
   original.
2. **`rashid_pdac_precision_omega.png`**, the counterpart of slide 52's
   `rashid_pdac_precision.png`: survival's directional share of loading precision per
   program, unit weight (old fit) vs the fixed configuration.
3. **`rashid_program_correspondence_omega.png`**, the counterpart of
   `rashid_program_correspondence.png`: matched |r| between each program's loadings and
   EBMF, unit weight vs the fixed configuration.
4. **`rashid_omega_path_omega.png`**, for backup: x = ω. Left panel: program 5's
   matched |r| with EBMF and its directional share, for weighting alone and for survival
   restricted to the leading directions (r = 10, 25, 50), with the separated region of
   weighting alone shaded. Right panel: held-out C at K = 5 with the two-step reference
   band.
5. A one-page table, `omega_steps_table.md`, for a "what we tried" backup slide (its content also goes into the script of the new main-deck results slides): four rows
   (weighting alone; restraining the coefficients; survival restricted to the leading
   directions; cost to reconstruction and concordance). Each row gives the change, the
   reason for it, and the observed result with its numbers, sourced from the findings.

Check every number on each figure against the CSVs. Write a source ledger,
`results/benchmark_sim/outputs/omega_exhibits_2026-12-07/NUMBER-SOURCES.md`. Commit,
push the branch, and report the PNG paths and the ledger.

## Brief F: backup real-data replication with the fixed configuration

Run after Brief E, on the same branch.

1. **Freeze first.** Commit `results/benchmark_sim/outputs/omega_exhibits_2026-12-07/config.yml`
   with the shared settings above **before** loading any external cohort. Reuse the
   saved B2 full-data fit for r = 50, ω = 0.15 if its checkpoint matches the
   configuration exactly. Otherwise refit on the 273 training patients.
2. **Program labels.** Match the new fit's programs to the K = 5 working fit's
   programs by loading correlation (as `results/benchmark_sim/k5_program_correspondence.R`
   does), and use the matched labels everywhere, so "Program 2" and "Program 4" mean
   the same programs as in the existing backup slides. Report the mapping.
3. **Score the five external cohorts once,** with η_test = Y_test V_r V_rᵀ F β (the
   training V_r stored in the fit), following
   `results/benchmark_sim/score_yfb_supervised_external.R` and its preprocessing,
   `frozen_reverse_cindex()` and the S-12 donor rules for PACA-AU. Patient-level
   scores go under `data/` only.
4. **Rebuild the five backup exhibits** with the new fit, using the existing builders
   (`paper/prelim/make_figures_supervised_external_km.R`,
   `paper/prelim/make_figures_supervised_programs.R`,
   `presentation/prelim-slides/tools/make_rashid_survival_exhibits.R`,
   `code/pathway_enrichment.R`) with `_omega` outputs:
   - external concordance in all five cohorts, SSBMF vs EBMF
   - pooled external KM curves by program
   - per-cohort hazard ratios by program
   - gene-set enrichment of the program loadings
   - the signed-pole gene sets for programs 2, 4 and 5
   Also build a top-gene heatmap for program 5 (training expression, top genes by
   |loading| at each pole).
5. **Findings note** `docs/findings/2026-12-07-omega-exhibits-findings.md`: the frozen
   configuration, the program mapping, every exhibit with its numbers, and how each
   compares with the unit-weight version, stated literally. Then a draft title and fig-note
   for each backup slide, in the deck's style. A result that looks wrong is reported as
   wrong, not smoothed over.
6. Commit aggregate outputs, push the branch, and report.
