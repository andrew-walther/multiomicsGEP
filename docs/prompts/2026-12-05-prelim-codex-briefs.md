# Codex briefs for the 12/7 prelim fixes

Written 2026-12-05. Run one brief per Codex session, in the order below. Brief A and
Brief B can run at the same time because they use different checkouts. Brief C runs only
if B passes its gate. Claude reviews each result before it is presented.

Plan and decisions: [`docs/plans/2026-12-04-lab-meeting-issues-plan.md`](../plans/2026-12-04-lab-meeting-issues-plan.md),
section "Update 2026-12-05 (afternoon)". Read it first.

## Rules for every brief

- Read `AGENTS.md` in each repository you touch, and follow it. Prose rules: plain,
  literal wording, no semicolons or dashes as punctuation, American English, "fit" and
  not "fitted" as a participle. Use "patient weights" for L, "gene loadings" for F and
  "score" for YF. External SSBMF and EBMF concordance is "similar".
- No tool-attribution or Co-Authored-By lines in commits or deliverables. The author is
  Andrew Walther.
- Commit small, logical steps with detailed messages. Push when a brief is done.
- Stop and report instead of working around a blocker.

---

## Brief A: prelim deck edits (bios-dissertation, main)

**The presented deck is `bios-dissertation/slides/prelim/draft/prelim_deck.qmd`, rendered
to `prelim_deck.html`. Edit it directly.** Do **not** run
`slides/prelim/tools/assemble_prelim.py` or multiomicsGEP's `make_prelim_part3.py`,
because both regenerate Part III and would overwrite these edits. Edit only the Part III
region: main slides 43–61 and the "Backup - Part III" section. Andrew is writing the
Part II script in the same repository, so first run `git status`. If `prelim_deck.qmd`
has uncommitted changes, stop and ask Andrew to commit them.

Slide numbers count the title slide as 1. Each slide is a `## ` heading. Current Part III
main slides: 49 concordance gains, 50 faint-program recovery, 51 rank selection,
52 loading precision, 53–57 real-data results, 58 take-home, 59 multimodal,
60 limitations and future work, 61 thank you.

A1. **Slide 51, EBMF rank (issue #10).** Add one short card under the figure, in the
  style of the existing cards: "EBMF under the same cross-validation also selects K = 5."
  Add one notes bullet before the `-----` divider and one `**Question: EBMF rank.**` item
  after it. Take the text and numbers from
  `multiomicsGEP/docs/notes/2026-12-04-ebmf-rank-issue-reply-and-slide-draft.md` and
  `multiomicsGEP/docs/findings/2026-12-04-ebmf-rank-cv-findings.md`:
  - K = 5 in 4/5 partitions for the repository fit and 3/5 for flashier
  - K = 5 on the averaged curve for both
  - flashier's own greedy rank is at least 50

A2. **Issue #15 check, read-only, local data.** Compare the 12-character TCGA barcodes in
  `multiomicsGEP/data/methylation_single_modality_2026-11-12/design.rds` with the
  TCGA_PAAD rows of the training folds
  (`multiomicsGEP/results/benchmark_sim/outputs/yfb_supervised_real_2026-11-04/folds.csv`,
  or the training-CV redo input if that file holds IDs). Report the overlap count. Write
  only aggregate counts to `multiomicsGEP/docs/notes/2026-12-05-methylation-patient-overlap-note.md`,
  with no barcodes, and add its README row. If they overlap, add one
  `**Question: patient overlap.**` item to slide 59's notes. It says the 144 patients are
  among the 273 used to choose K and the gene screen, so the joint held-out C is mildly
  optimistic. That bias favors expression alone and does not change the conclusion.

A3. **Issue #12 wording.** Find every "scored once", "held out and scored once" and
  "froze the fits and scored ... once" in the Part III slides and notes (they appeared at
  lab lines 358 and 559). Replace them with: "No setting of the final model was chosen
  with the external cohorts." Add one `**Question: external scoring history.**` item to
  the data slide (47). It says:
  - the cohorts were scored during earlier development
  - the training-only redo of 2026-11-12 re-chose K (7 → 5)
  - every alternative screen and scaling had lower training-CV C than the incumbent

  The source is `multiomicsGEP/results/benchmark_sim/outputs/training_cv_redo_2026-11-12/paired.csv`.

A4. **Move slides 53–57 to backup.** Cut the five slides, with their notes, and paste
  them at the start of the "Backup - Part III" section. Turn each into a backup slide in
  that section's format (the `Backup &middot;` title prefix, the `.backup-slide` class,
  footer and menu title as in neighboring backups). Do not change their figures or
  numbers. Then:
  - **Slide 58 (take-home):** remove the PDAC card's external numbers. Replace them with
    the problem in two short lines: at unit weight survival supplied under three parts
    per million of loading precision, and the PDAC loadings matched EBMF. Point the amber
    card to the next slide's proposal. Fix the notes to match.
  - **Slide 60 (limitations and future work):** remove what the proposal slide now
    covers, and keep the text short.
  - Make sure no remaining main slide or note cites a moved result as if it were shown.

A5. **New proposal slide, after slide 52.** Title: "Proposed fix: put expression and
  survival on a common scale, and choose the weight by cross-validation". Two columns.
  - **Left, "Why survival has no influence":** p = 2,218 genes over N = 273 patients
    give about 600,000 Gaussian terms against d Cox terms (one per event). At w_S = 1,
    survival supplies at most about 1.5 × 10⁻⁴ of loading precision. The problem is
    technical, not biological.
  - **Right, "Proposed objective"**, centered, with the equation (MathJax):
    $\text{ELBO}_\omega = \frac{1-\omega}{NP}\,\mathbb E_q\log p(\mathbf Y\mid \mathbf L,\mathbf F,\boldsymbol\tau) + \frac{\omega}{d}\,\mathbb E_q\log \mathrm{PL}(\boldsymbol\beta;\mathbf{YF}) - \text{KL}$,
    with ω ∈ [0, 1], ω = 0 gives EBMF, and it is independent of N and P.
    Then three short cues:
    - choose (K, ω) jointly by training CV
    - fix the noise precision and guard the updates, because large weights overfit
      through low-variance directions when p > n
    - judge it by the simulation recovery gate and held-out C
  - **Notes (about 1.25 min):** the analogy to DeSurv's α (after its normalization the
    selected α was 0.3–0.4), and that the next step is implementation. Questions after
    `-----`:
    - **KL terms:** they do not involve the likelihood, so their form is unchanged. The
      objective is rescaled so expression keeps unit weight, which is the existing fit
      with w_S = ω/(1 − ω) · NP/d.
    - **why not just a large w_S:** the 11/20 break-even was about w_S = 110, and w_S = 10
      lost a weak program in simulation.
    - **technical or biological:** technical.

  Use the numbers in `multiomicsGEP/docs/findings/2026-11-20-supervision-influence-brainstorm-findings.md`.
  Get d (training events) from the training-CV redo input or findings and state it.
  Keep words few. Issue #7 asks for fewer words and the equation as the focus.

A6. **Slide 50, issue #8 variants.** In
  `multiomicsGEP/presentation/prelim-slides/tools/make_fig_near_threshold_gain.R`, add
  two extra outputs from the same data and checks:
  - `rashid_faint_recovery_loading_violin.png`: per survival panel, side-by-side SSBMF
    and EBMF violins, the 10 dataset points jittered on top, median marks, the 0.7 line
    and the recovery counts
  - `rashid_faint_recovery_loading_box.png`: the same layout with boxplots

  Keep the current figure unchanged. Copy both PNGs into
  `bios-dissertation/slides/prelim/draft/figures/part3/`, but do **not** swap the slide.
  Andrew chooses. Commit the script change in multiomicsGEP on `main`.

A7. **Render and check.** Render `prelim_deck.qmd` with
  `/Applications/RStudio.app/Contents/Resources/app/quarto/bin/quarto render`. Then check:
  - slides 50–53, the new slide and the take-home at 1920×1080: no overflow, the math
    renders
  - the moved backups display
  - the running-time markers on Part III main slides are still sensible (recompute by
    hand if needed, about 145 words per minute)

  Commit in bios-dissertation and push. Report slide numbers and a short diff summary.

**Optional, only if Andrew asks:** port the same edits back to
`multiomicsGEP/presentation/2026-12-03-walther-lab-meeting/rashid_lab_talk.qmd`. Do not
regenerate Part III from it.

Done means: A1–A7 committed, the deck renders, and a list of what changed per slide.

---

## Brief B: quick ω experiment (multiomicsGEP, isolated branch)

**Goal.** By Sunday 12/6 at 6pm ET, find out whether the reparametrized weight gives
real-data fits where survival has real influence without breaking the factorization.
If not, the deck shows the proposal only. This is an exploratory screen, not adoption.
Remind Andrew that the registered recovery, false-active and convergence gate governs
adoption.

**Checkout.** Work in a separate checkout so the deck work on `main` is not disturbed.
Create a git worktree at `../multiomicsGEP-omega` on a new branch
`ssbmf/omega-weight`, cut from `ssbmf/survival-supervision-yfb`. That branch has the
11/28 guard and spectral code. Patient data stay in the main checkout's ignored `data/`.
Read them by absolute path, write new ones under ignored `data/` there, and never commit
them.

B1. **Register before fitting.** Write `docs/plans/2026-12-05-omega-weight-screen-plan.md`
  and add a README row and an attempts-log line. It records:
  - the mapping w_S = ω/(1 − ω) · NP/d, expression at unit weight, KL unchanged
  - the ω grid
  - the guards
  - the metrics and gate below
  - training data only, external cohorts untouched

  Read `derivations/SSBMF-YFB-model-derivations/SSBMF-YFB-model-derivation-full.pdf`
  (the ELBO and the F-combination equation). Add a half-page note there or in the plan
  showing that weighting the two likelihood terms leaves the KL terms' form unchanged.
  Show also that rescaling the objective so expression has weight 1 gives the mapping
  above. Note that `survival_block_weight = TRUE` also weights KL(q(β)), and state which
  setting is used. Check the arithmetic with numbers from the training data (N, P, d).

B2. **Fits at K = 5 on the 273 training patients**, using
  `data/training_cv_redo_inputs_2026-11-12.rds` and the D4 per-cohort z-scored input.
  - **Grid:** ω ∈ {0, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3}. Print the w_S for each.
    Expect the break-even (about w_S = 110) near ω ≈ 0.03 to 0.05.
  - **Settings:** `canonicalize = TRUE`, point-Laplace priors, no pruning.
  - **Guards, from the 10/30 and 11/28 work:** noise precision fixed at the ω = 0 fit's
    values (`tau_fixed`/`tau_init` or the repo's equivalent), guarded or damped updates
    if available, max_iter 300. Read the code for the exact argument names, and do not
    add new model code for this screen.
  - **Report for each ω:**
    - convergence
    - final objective
    - survival share of loading precision: median, p90 and directional, per program
    - E[β] and SD(β)
    - matched loading |r| with the ω = 0 fit, per program
    - min τ
    - training C (descriptive)

B3. **Training-CV C at K = 5** for each ω that converged in B2. Use the same seed-2026
  folds and `lfp_concordance` as `run_training_cv_redo.R`. Report paired differences from
  ω = 0 with fold SEs.

B4. **Gate for putting results in the deck.** All four must hold at one ω:
  1. The full fit and at least 4 of 5 folds converged.
  2. The survival share of loading precision is at least 5% on at least one
     survival-active program.
  3. The matched loading |r| with EBMF is below 0.95 for that program.
  4. Training-CV C is not lower than ω = 0 by more than one fold SE.

  Write `docs/findings/2026-12-05-omega-weight-screen-findings.md` with tables and the
  gate verdict, stated literally. Earlier evidence predicts the gate may fail, because
  large weights overfit before. A failed gate is a valid result. Commit on
  `ssbmf/omega-weight` and push the branch. Do not merge it.

---

## Brief C: results slide (only if Brief B passes its gate and Andrew approves)

Add one slide after the proposal slide in `prelim_deck.qmd`: "Preliminary: at ω = …,
survival shapes the loadings without lowering training concordance". It holds one
figure, built in `multiomicsGEP/presentation/prelim-slides/tools/` from the B findings
CSVs: survival share and matched |r| against ω, plus training-CV C against ω with SEs.
It also carries a "preliminary, training data only, not yet through the simulation gate"
note. Do not show external cohort results. Render and check as in A7.
