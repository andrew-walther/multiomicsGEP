# Plan: respond to the 12/3 lab-meeting issues, before and after the 12/7 prelim

Written 2026-12-04, updated 2026-12-05. Status: Phases 1 and 2 done (EBMF rank,
12/4 chapter live). The pre-Monday sub-plan below supersedes Phase 3 for the order of
work. Phases 0, 4 and 5 stand.

## Update 2026-12-05 (afternoon): Andrew's decisions and the revised pre-Monday plan

This section supersedes the M1–M10 table below wherever they conflict. Codex runs
the work from the briefs in
[`docs/prompts/2026-12-05-prelim-codex-briefs.md`](../prompts/2026-12-05-prelim-codex-briefs.md).
Claude reviews each result before it goes in the deck.

### Decisions (Andrew, 12/5)

- **No real-data results that are known to be wrong.** Prelim slides 53–57 move to
  Part III backup: external concordance, pooled program KM, external hazard ratios,
  enrichment, signed loadings. These are lab slides 16–20. Slides 51 (rank selection)
  and 52 (survival share of loading precision) stay, and 52 sets up the problem.
- **A proposal slide goes in after slide 52.** It puts the expression and Cox terms on
  a common scale, with a weight ω ∈ [0, 1] chosen by cross-validation. This follows
  the 12/4 advisor meeting.
- **If time allows, there's a quick experiment on an isolated branch.** Its results
  replace the moved slides only if they pass the gate in Brief B.
- **Deferred until after the prelim:**
  - the timeline slide (M4)
  - the go/no-go date
  - the aim tags (M2)
  - the coverage backup slide (M6)
  - issue #7
  - a fallback-plan backup slide (only if absolutely needed)
- **Defense dates:** abstract by 2027-03-04, thesis to the committee by 2027-03-18,
  defense on 2027-04-09.
- **Priority order:**
  1. Loose ends: #10 callout, #15 check, #12 wording, #8 variants.
  2. Move the real-data slides to backup.
  3. The proposal slide.
  4. The experiment, if time allows.

### Answers to Andrew's questions

- **#12, would a training-only refresh change any decision? No.** In the 11/12 redo
  (`training_cv_redo_2026-11-12/paired.csv`), every alternative had *lower* training-CV
  C than the incumbent:
  - D2 screen: −0.012
  - per-sample scaling: −0.020
  - rank-z scaling: −0.017

  So the incumbents win even without the one-SE bias toward them. K was re-chosen on
  training data alone (7 → 5). No refit is needed. The accurate wording is that no
  setting of the final model was chosen with external data, although the external
  cohorts were scored during earlier development.
- **#15, why overlap matters.** K = 5 and the gene screen were chosen by
  cross-validation on all 273 TCGA + CPTAC patients, which includes those patients'
  survival. If the 144 methylation patients are among them, the joint-model CV on the
  144 reuses outcomes that already helped pick K and the genes. Each fold still holds
  its patients out of the fit, but the settings were not chosen independently of them.
  The bias is probably small. It favors the expression-only arm, because those settings
  were tuned on expression, so it doesn't change the "methylation did not improve"
  conclusion. A barcode check confirms the overlap.

### The proposal, and two caveats to settle before the slide is final

The advisors' form, with N patients, P genes and d events, normalizes each term to a
per-element average:

ELBO_ω = (1 − ω)/(NP) · E_q[log p(Y | L, F, τ)] + ω/d · E_q[log PL(β; YF)] − KL terms.

- ω = 0 is EBMF. ω does not depend on N or P. ω is chosen jointly with K by training
  CV, using a grid such as 0, 0.1, …, 0.5. DeSurv normalizes the same way: it divides
  by ‖X‖², which is about NP for z-scored data, and by the number of events. Amber's
  selected α was 0.3–0.4.
- **Caveat 1: the KL terms (Andrew's question).** The KL terms do not involve the
  likelihood, so their form does not change. But their *scale relative to the
  likelihoods* does. Dividing the expression term by NP while keeping the KL at full
  weight lets the priors swamp the data, and the loadings shrink toward zero. This
  happened when the multimodal fit tempered a likelihood. The fix is to multiply the
  whole objective by NP/(1 − ω), so expression keeps unit weight. The model then is
  the existing fit with **w_S = ω/(1 − ω) · NP/d**, the same balance, with the priors
  unchanged. This needs no new model code. A literal (1 − ω) tempering of the
  expression term is a separate code change for after the prelim.
- **Caveat 2: ω alone does not fix the overfitting.** With NP/d in the thousands here,
  ω = 0.1 already means w_S of a few hundred. Past the break-even of about
  w_S = 110, earlier fits overfit through low-variance expression directions (p > n)
  and stopped converging (11/20 findings). The proposal therefore pairs ω with the
  safeguards the earlier work identified:
  - noise precision held fixed at the EBMF values
  - guarded updates
  - restricting survival to the leading expression directions

  Success is judged by training-CV C and the registered simulation gate, not by how
  far the loadings move from EBMF.
- **N or d for the Cox term.** The notes say divide by N, and also "divide by the
  number of elements summed over". The Cox partial likelihood sums over the d events,
  as DeSurv's does, so d is the recommendation. The two differ by a factor of N/d.

## Update 2026-12-05 (morning): new issues and the pre-Monday sub-plan

### Done since 12/4

- **Phase 1 (#10):** EBMF selects K = 5 under the same training CV: 4 of 5 partitions
  (repository fit), 3 of 5 (flashier), K = 5 on the averaged curve for both, the same as
  SSBMF. Flashier's own greedy rank is at least 50. See
  `docs/findings/2026-12-04-ebmf-rank-cv-findings.md`. The issue reply and slide 14 edit
  are drafted in `docs/notes/2026-12-04-ebmf-rank-issue-reply-and-slide-draft.md`,
  not posted.
- **Phase 2:** the 12/4 chapter is live on the progress-book site.
- **Phase 0, in part:** `origin/main` now carries the lab-deck and Part III commits. What
  remains is to check what is left only on the supervision branch.

### New issues (from Naim's review of the chapter and deck, lab-meetings#5 comment)

| Issue | Ask | When |
|---|---|---|
| #11 comment | The plan slide covers all three dissertation parts through a June or July 2027 defense, with a **dated go/no-go on the supervision weight** and **what Chapter 4 becomes if no weight passes**. The aims slide (Part III deck lines 30–35, lab deck line 82) marks each aim **done, preliminary or proposed**. | before 12/7 |
| #12 | "Scored once" overstates the external validation. The D4 screen and per-cohort z-scoring were first picked with external C in view, the training-only redo kept incumbents unless beaten by more than one SE, and the external series were scored on 10-14, 10-30, 11-05 and 11-12. | wording before 12/7, chapter and held-out cohort after |
| #13 | Coefficient intervals cover the truth in 0 of 30 fits at p = 2,000 (1–3 of 10 at p = 50), and the chapter does not say so. | backup slide and "assess" wording before 12/7, cause after |
| #14 | The near-threshold scorer undercounts false-active programs. It drops the best-correlated program even when \|r\| < 0.7 (`run_yfb_near_threshold.R:80`, `run_yfb_supervision_strength.R:198`). | after |
| #15 | Are the 144 methylation patients the TCGA training patients? If so, K and the gene screen were tuned on their outcomes, and the joint TCGA held-out C is mildly optimistic. | ID check can be done before 12/7, wording after |

Two clarifications on Andrew's notes:

- **#15.** Naim isn't asking whether the patients have matched expression and
  methylation; that is the design. He is asking whether those 144 are the **same
  patients whose survival was used to choose K = 5 and the gene screen**. If they are,
  the joint-model held-out C reuses outcomes that already shaped the model.
- **#14.** The 0.7 match rule stays. The fix is mechanical: exclude the best-matched
  program from the false-active count only when \|r\| ≥ 0.7, as the fixed-weight scorer
  already does (`run_yfb_survival_weight_p2000.R:169`). The supervised arms must be refit
  to save E[β²] before they can be rescored.

On #12, the selections were redone on the TCGA and CPTAC training patients. But the redo
kept the external-informed choice unless an alternative beat it by more than one SE, so
some optimism of unknown size remains. The honest wording is "evaluated in five external
series after the model was fixed on training data. Some preprocessing choices were first
made with external C in view."

### Pre-Monday sub-plan (Sat 12/5 – Mon 12/7 1pm), in priority order

Every deck change is made in `rashid_lab_talk.qmd` and then ported (the Phase 3 rebuild
step). Andrew is still finishing the Part II script, so the spoken script changes only
where an issue requires it.

| # | Item | Issue | Size | Who |
|---|---|---|---|---|
| M1 | Replace "scored once" (lab deck lines 358 and 559, and any slide text), with the wording above | #12 | 15 min | Codex |
| M2 | Aims slide (lab line 82): tag each aim **done / preliminary / proposed**, and change "quantify" to "assess" for aim 1 | #11, #13 | 20 min | Codex, Andrew sets tags |
| M3 | **Plan slide** after "Limitations and future work". Diagnosis: the imbalance is technical. Three candidate fixes (β-decoupled share, top-r restriction, both with fixed τ), the evaluation gate, and the real-data results marked pending. | #11, #9 | 1–2 h | Codex drafts, Claude reviews |
| M4 | **Timeline slide** to a June/July 2027 defense covering Parts I–III. It has a dated supervision go/no-go and the fallback chapter. It probably belongs in the generic part of the prelim deck (bios-dissertation), not Part III. | #11 comment | 1 h | Andrew sets dates, Codex builds |
| M5 | Real-data results shown as pending (slides 15, 16, 21) | #11 | 15 min | Codex |
| M6 | Coefficient-coverage backup slide from the 11-04 p = 2,000 metrics (coverage 0/30, median ratio 0.29–0.51, p = 50 for contrast) | #13 | 45 min | Codex |
| M7 | Slide 14: EBMF callout card and one notes bullet (text already drafted) | #10 | 15 min | Codex |
| M8 | Slide 13: build violin and boxplot variants, Andrew picks one | #8 | 45 min | Codex |
| M9 | #15 ID check: compare barcodes in `data/methylation_single_modality_2026-11-12/design.rds` with the TCGA rows of the training folds. Add one notes line to the multimodal slide. | #15 | 15 min | Codex (local data) |
| M10 | Rebuild and port: render, update markers, notes view and PDF, fix `build_companion.py` GUIDE keys, `make_prelim_part3.py`, `assemble_prelim.py` in bios-dissertation, then commit both repos | all | 30 min | Codex, Claude checks slides |

If time runs short, cut from the bottom: M8, then M6. M1–M5 answer what Naim asked for
by Monday. Issue #7 stays deferred.

**Decisions Andrew needs to make for M2–M4:**

1. Aim tags. Proposal: aim 1 (joint model) **done**, with uncertainty "assessed,
   undercovers". Aim 2 (supervision weight and rank) **preliminary**. Aim 3 (expression
   plus methylation) **preliminary**. Aim 4 (comparison) **done** for the current model.
2. Go/no-go date for the supervision weight. Proposal: **2027-02-28**, judged by the
   registered recovery, false-active and convergence gate in simulation and then PDAC
   training CV.
3. Fallback if no weight passes. Proposal: Chapter 4 reports the two-step EBMF + Bayesian
   Cox model as the delivered method. It also reports the diagnosis of why joint
   supervision cannot move the loadings when p > n (a reportable negative result), plus
   the multimodal extension.
4. Defense month (June or July 2027) and the Part I and II milestones for the timeline.

### Execution: plan and review here, execute in Codex

The weekly usage is at 77%, so for the pre-Monday items Claude writes a short Codex brief
per item: the files, the exact change and the check. Codex does the edit and rebuild,
and Claude reviews the diff and the rendered slides. Briefs go in
`docs/prompts/2026-12-05-prelim-fixes-codex-briefs.md`, one section per M item, written
after Andrew settles the decisions above.

### After the prelim (added to Phase 4 order)

1. Supervision weight and scaling, #9 and #11 (the handoff prompt), up to the go/no-go date.
2. #14: fix both scorers, refit the supervised near-threshold arms with E[β²] saved, and
   rescore. This folds into the supervision evaluation, which uses the same runner.
3. #13: find why the intervals undercover (variational shrinkage, plug-in prior variances
   or the fixed weight). This is coupled to the supervision fix.
4. #12: list in the chapter which choices external C informed. For the paper, hold out one
   never-scored cohort.
5. #15: chapter wording, depending on M9.
6. The M-modality extension.

## Context

At the 12/3 Rashid Lab meeting, Naim filed five issues against
`presentation/2026-12-03-walther-lab-meeting/rashid_lab_talk.qmd`, plus a checklist
(rashidlab/lab-meetings#5). Part III of the prelim deck is generated from this talk:
lab slides 3–23 become prelim slides 44–64. So every deck fix is made once in the lab
.qmd and then ported.

| Issue | Ask | When |
|---|---|---|
| #10 | Does EBMF also select K = 5 under the same training CV? Is SSBMF any better than EBMF on real data (slides 15–16)? | today |
| #8 | Slide 13: show the per-dataset distributions (overlaid boxplots or violins) | before 12/7 |
| #11 | A plan slide near the end for the supervision weight and scaling problem, saying whether it is technical or biological. Show the real-data results as pending. | before 12/7 |
| #7 | Fewer words per slide, equation slides, click reveals | deferred (see Phase 3) |
| #9 | Put the expression and Cox terms on a common scale, as DeSurv does with n and p | top priority after the prelim |
| #12–#15 | See the 2026-12-05 update above | mixed |

Deadlines are today 2pm ET (the 12/4 progress chapter and the EBMF rank) and Monday
12/7 1pm ET (the prelim). The Part II script is not finished yet, so any deck change
must be small and must leave the practiced script intact.

What the exploration found:

- **Nothing saved answers #10.** K = 5 came from `results/benchmark_sim/run_training_cv_redo.R`:
  K grid 2–12, five folds balanced by cohort and event with seed 2026, repeat partitions
  with seeds 2027–2030, held-out within-cohort C (`lfp_concordance`), and the one-SE
  rule. The outputs are in `outputs/training_cv_redo_2026-11-12/`. The only saved EBMF
  results are external C at fixed ranks 5, 15 and 40
  (`k5_working_2026-11-12/prompt7_desurv_style/`). Flashier's own greedy rank has never
  stopped short of its ceiling, which was 20 in `ebmf_cox_external/run_log.txt`.
- **Slide 13** is built by `presentation/prelim-slides/tools/make_fig_near_threshold_gain.R`
  from `results/benchmark_sim/outputs/yfb_near_threshold_k5_2026-11-19/metrics.csv`
  (`abs_r`, arms `A1_w1` and `twostep`). It shows jittered points with median diamonds,
  and the medians are hard-coded as checks (lines 200–201).
- **Slide 14's figure** values are hard-coded in `make_chapter_exhibits.R` (lines 275–302).
- **The deck has no fragments.** The word "pending" does not appear in it. The supervision
  item appears only as the amber "Open item" card (slide 21) and in the future-work column
  (slide 23).
- **`tools/build_companion.py`** keys its `GUIDE` dict by slide number (lines 77–100). A
  new slide shifts the numbers after it.
- **Branch policy (from Andrew):** progress-book and deck work belongs on `main`.
  `ssbmf/survival-supervision-yfb` is only for the supervision experiments. That branch
  is 112 commits ahead of `main`, and they mix deck and notebook work with supervision
  code. The supervision commits include c2fb4102, f2573836, c2d64360, 4243e15f and the
  11/28 screen code and tests.

## Phase 0: move the deck and notebook work to main (today, first)

1. List the commits in `main..ssbmf/survival-supervision-yfb` and put each into one of
   three groups:
   - **Main:** touches only `presentation/`, `docs/progress_book/`, `docs/` notes or the
     status docs.
   - **Branch:** touches `code/`, `results/`, `tests/` or `derivations/`.
   - **Mixed:** touches both.
   Show Andrew the grouping before any cherry-pick. Mixed commits get split: the
   documentation half goes to `main` and the code half stays on the branch.
2. Check the 11/30 chapter's links to findings and plans that live only on the branch.
   Those docs are documentation, so they move to `main` with it. Code, results and
   tests stay on the branch.
3. Cherry-pick onto `main` in order and run `quarto render docs/progress_book` to check.
   Push `main`, which publishes the book through the gh-pages workflow. Then rebase or
   merge `main` back into the branch so the two don't diverge.
4. From now on, deck and notebook commits go straight to `main`, and supervision code
   goes on the branch. Save this as a feedback memory.

Verify: the book renders, and `git diff main...branch --stat` shows only code, results,
tests and their findings.

## Phase 1: EBMF rank under the same CV (issue #10, today, before 2pm)

1. Before fitting, register a short entry. Use `docs/plans/2026-12-04-ebmf-rank-cv-plan.md`
   plus a row in `docs/plans/README.md` and the attempts-log line the runner's header
   asks for. The entry states the question, the arms and the rule. It also says the fits
   use training data only and never touch the external cohorts.
2. Add a `rank_ebmf` part to `run_training_cv_redo.R`. It reuses `f_folds`, the prepared
   input `data/training_cv_redo_inputs_2026-11-12.rds`, `K_GRID = 2:12`,
   `lfp_concordance` and the one-SE summary. It writes to a new output directory, and
   the runner refuses to overwrite one that exists. Two arms:
   - **A, the repo's EBMF:** `fit_ssbmf_yfb(..., w_S = 0)` with the same settings as the
     SSBMF grid. First check in the code whether β is still updated at w_S = 0. If it is
     not, score with a training-fold `coxph` on `Y_tr %*% EF`.
   - **B, the package itself, as Andrew asked:** `flashier::flash(Y_tr, var_type = 2,
     greedy_Kmax = K, backfit = TRUE)`, then a training-fold `coxph` on the scores, as in
     `run_prompt7_ebmf.R` lines 17–19. Record the rank flashier actually reaches at
     each K.
3. Fit the seed-2026 partition first (fits up to K = 12 take about 20 minutes per K, so
   run on several cores in the background). Then fit the four repeat partitions.
4. **Flashier's own greedy rank:** one fit on all 273 training patients with
   `greedy_Kmax = 50`, reporting where greedy fitting stops. If it again reaches the
   ceiling, report that as the answer: "at least 50".
5. Use `summary` to write `choices.csv` with K by partition for each arm, next to SSBMF's
   (K = 5 in four of five partitions).
6. Write a short findings note in `docs/findings/`. Then reply to Naim's question on
   slides 15–16 using the matched-K comparison already on file (mean external C 0.630
   vs 0.631 at K = 5): at unit weight SSBMF is effectively EBMF, so it does not yet beat
   EBMF on real data. Like Amber's NMF comparison, the selected K is reported for both
   methods.

Verify: arms A and B agree on the selected K, or the disagreement is explained. The
SSBMF row in the same summary reproduces K = 5 for seed 2026.

## Phase 2: 12/4 progress-book chapter (today, before 2pm, on main)

`docs/progress_book/chapters/2026-12-04.qmd`, with a line added to `_quarto.yml`. It
follows the 11/30 template: a one-sentence lede, an executive summary, the lab-meeting
update, open items and recent decisions, with `<!-- Sources -->` comments. The tone is
plain, with no semicolons or dashes as punctuation (`human-writer` skill). Sections:

1. **Executive summary.** No new method results since 11/30. The deck and prelim Part III
   were finished and practiced. The EBMF rank was checked.
2. **Rashid Lab meeting, 12/3.** A table of issues #7–#11 with links: the ask, the plan
   and the timing.
3. **EBMF rank under training CV.** The Phase 1 table and one figure, or "running" with
   the seed-2026 result if the repeat partitions aren't done.
4. **Survival supervision: diagnosis and proposed solutions.** Summarized from the
   handoff prompt. Supervision is weak for technical reasons: p Gaussian gene terms
   against one Cox term, with survival supplying at most about 1.5×10⁻⁴ of loading
   precision. Simple scaling by n and p puts the weight in the thousands, which overfits
   through low-variance directions when p > n (the break-even is about w_S = 110).
   DeSurv's working mechanism is a gradient share, plus nonnegativity and a fixed noise
   level. The candidates:
   - **C1:** a survival share decoupled from β, at a target set by the weight.
   - **C2:** a hard top-r restriction of the survival term.
   - **C3:** C1 + C2 with fixed τ.
   - **C4:** an optional nonnegative variant.
   The section also covers the entangled-program test bed and the registered gate.
5. **Open items and the order after the prelim.** Supervision first, then the M-modality
   extension.

The current-state chapter gets a new date and an EBMF-rank item if it's on the
checklist. The checklist count stays at 16/27 unless an item changes, and the count is
shown in two places, lines 246 and 248.

Verify: `quarto render docs/progress_book` with no errors and links resolve. Push `main`,
then check the published page.

## Phase 3: deck changes before 12/7 (lab .qmd first, then the prelim port)

Edit only `rashid_lab_talk.qmd` and the figure scripts. Never hand-edit
`prelim/part3_ssbmf.qmd`.

1. **Slide 13 (#8): build both versions and pick one.** Add two outputs to
   `make_fig_near_threshold_gain.R` from the same data and checks:
   - `rashid_faint_recovery_loading_violin.png`: SSBMF and EBMF violins side by side in
     each survival panel, the 10 dataset points on top, median marks, the 0.7 line and
     the recovery counts.
   - `..._box.png`: the same layout with overlaid boxplots.
   The current file stays unchanged until Andrew chooses. Both are shown to him in the
   preview.
2. **Slide 14 (#10):** add a short callout card ("EBMF under the same CV selected K = …;
   flashier's greedy rank ≥ …"). Add the numbers to the notes, with a new
   `**Question: EBMF rank.**` item below the `-----` divider.
3. **Show the real-data results as pending (#11):** add one line each to slide 15's
   take-home and slide 16's note ("unit-weight fit; supervised refit pending"). Slide
   21's amber card points to the plan slide.
4. **New plan slide (#11), after slide 23 and before the Thank you slide.** Its heading
   is written so the slide could stand alone, for example "The supervision imbalance is
   technical, and the plan tests three fixes". Two columns of short phrases:
   - **Diagnosis:** the scale (p gene terms against one Cox term), why n·p parity alone
     overfits, and that DeSurv's working mechanism is a gradient share.
   - **Plan:**
     1. Share-controlled survival update, decoupled from β (DeSurv-style parity).
     2. Restrict survival to the leading expression directions.
     3. Both together, with fixed noise precision.
     4. Evaluate with the recovery, false-active and convergence gate and a new
        entangled-program simulation, then on PDAC training CV, re-selecting K.
   About 1 minute of notes, with Question items on the break-even weight, DeSurv and
   the timeline (supervision first, then the M-modality extension).
5. **Rebuild:**
   1. Render the deck.
   2. Run `tools/update_markers.py` and `tools/build_notes_view.py`, then print
      `notes/speaker_notes.pdf`.
   3. Update the `GUIDE` keys in `build_companion.py` for the new slide, and rebuild
      the companion PDF if it is still used.
   4. Run `python3 tools/make_prelim_part3.py`.
   5. Run `slides/prelim/tools/assemble_prelim.py` in bios-dissertation and commit
      there.
6. **Issue #7 is deferred.** Andrew wants to finish the Part II script first. If time
   allows on Sat/Sun, do only the three named items: the signed-priors box on slide 7
   moved to the notes, and click reveals on slides 10 and 11. Keep the definition cards
   that help the three committee members from outside this area. Record #7's guidance
   for later talks and the defense.

Verify: render the lab and prelim decks and check slides 13, 14, 15, 16 and the new
slide in the browser preview at deck size (no overflow). The total running time stays
within the Part III budget. A slide-map diff shows only the intended changes.

## Phase 4: after the prelim (#9 and #11, top priority, on the supervision branch)

Run `docs/prompts/2026-12-04-survival-supervision-handoff-prompt.md` phase by phase,
stopping at each STOP checkpoint:

1. **Phase 0:** check the tests (879 expected) and the `canonicalize = FALSE` hazard.
2. **Phase 1:** the share trace. Include an explicit "n,p-parity" weight, w_S ∝ np/d,
   to answer #9 directly with numbers.
3. **Phase 2:** register the entangled-program test bed.
4. **Phase 3:** C1–C4, with tests written first.
5. **Phase 4:** factorial evaluation under the gate.
6. **Phase 5:** report, then independent review before merging.

Decisions 1–5 in the handoff's Section 11 are taken with Andrew before their phases.
The M-modality extension follows.

## Phase 5: housekeeping

- **Each phase:** update `PROJECT_STATUS.qmd`, `DECISIONS.md`, `ROADMAP.md`, the
  current-state chapter and `README.md`. Commit daily (lab action item).
- **Lab-meetings #5:** draft a reply with links for each item. Andrew approves or
  posts it, because it is outward-facing. Tick boxes only after he says so.
- **Review:** before Phase 1's findings and the new plan slide are called done, a fresh
  subagent reviews them independently.

## Critical files

- `results/benchmark_sim/run_training_cv_redo.R` (new `rank_ebmf` part) and
  `run_prompt7_ebmf.R` (flashier pattern)
- `presentation/2026-12-03-walther-lab-meeting/rashid_lab_talk.qmd`, `tools/*.py`
- `presentation/prelim-slides/tools/make_fig_near_threshold_gain.R` and
  `make_chapter_exhibits.R`
- `docs/progress_book/chapters/2026-12-04.qmd`, `_quarto.yml` and `current-state.qmd`
- `bios-dissertation/slides/prelim/tools/assemble_prelim.py` (rerun only)
