# Survival supervision review follow-up: analyses, reporting and the November 30 chapter (for Codex)

Author: Andrew Walther. Written 2026-11-29. Responds to the review handoff for the
November 28 YFB survival supervision screen and follow-up (commits `c2fb4102`,
`f2573836`, `c2d64360`; report
`docs/findings/2026-11-28-survival-supervision-evaluation-report.qmd`).

Run this **after** `2026-11-29-progress-chapter-11-30-fixes-prompt.md` has finished.
One item here replaces part of that prompt: its executive-summary item A1.3 ("12
against 3 at a cutoff of 0.25") should be restated as described in Part C1 below. If
the fixes prompt has not run yet, Andrew may edit A1.3 there instead.

Paste the fenced block into a Codex session started in `~/GithubProjects/multiomicsGEP`.

## Why this follow-up

The review agreed with the handoff's interpretation: unit-weight YFB partly aligns
with the weak planted program in simulation, and PDAC shows no reproducible new
program. It found that the report leads with the weaker evidence. The "12 vs 3 at
|r| ≥ 0.25" count and the 0.2989 breakpoint use a cutoff chosen after seeing the fits.
The saved tables already contain stronger evidence that needs no cutoff. Each method
can be compared with its own permuted-survival cell, which keeps the same expression
matrices:

| Primary cell vs permuted survival | EBMF + Cox | Unit-weight YFB |
|---|---|---|
| Mean best-match \|r\| (`gene_precision.csv`) | 0.140 vs 0.140 | 0.226 vs 0.141 |
| Top-50 planted-gene precision | 0.203 vs 0.203 | 0.292 vs 0.207 |
| Loading \|r\| ≥ 0.25, ignoring activity (`alignment_only` in `recovery_thresholds.csv`) | 3 vs 3 | 12 vs 4 |

EBMF does no better with real survival than with permuted survival. YFB moves toward
the planted loading only when the survival is real. That is a paired change in the
loadings caused by survival. Four other points came out of the review:

1. Correlation near 0.23 is about 5% shared variance. Say "partial alignment" or
   "tilted toward," not "recovered."
2. The primary cell's log-hazard SD of 0.8 (about HR 2.2 per SD) may be stronger
   than PDAC. This could explain why simulation shows a tilt while the PDAC
   loadings agree to 0.999996. The missing bridge is the survival share of loading
   precision in the simulation cells, set against PDAC's 0.015%.
3. In PDAC, YFB's +0.009 CV C over EBMF + Cox comes with loadings that are
   identical to six decimals. The gain must come from how the Cox coefficients are
   estimated, not from supervision of the loadings. The report should say so.
4. The ridge-direction stability numbers compare each fold with the full fit. Those
   share about 80% of patients, which overstates agreement. The novelty check uses
   the closest single EBMF column instead of the EBMF span, and the incremental-value
   check deletes the term at fixed coefficients instead of refitting a four-program
   Cox model.

```text
New task: add the review's analyses to the November 28 survival supervision
follow-up using only saved fits, revise how the results are reported, update the
November 30 progress book chapter to match, and draft (do not run) a registration
for a fresh simulation. Work in this repo (multiomicsGEP) on the checked-out branch
ssbmf/survival-supervision-yfb.

Rules: stage only files you change, by path; never `git commit -a` or `git add -A`.
Author is Andrew Walther; never name an AI tool in a file or commit message. Apply
~/.claude/skills/human-writer/SKILL.md and the prose rules in AGENTS.md to all
reported text. Every number must come from a saved output or a script you add and
run here. Never invent or round-trip a number from memory. Keep patient-level
inputs and outputs under ignored data/. Commit only aggregate CSVs.

Do NOT run new simulations or new YFB fits. Do NOT change the registered screen
verdict: no candidate advanced under the registered rule, and that stays the
headline result of the screen. Everything in Part A is a descriptive or
exploratory addition and must be labeled that way.

Model routing: do the derivation-level checks (A3 share computation, the
difference-in-differences estimand in Part D) yourself on the strongest model.
Bounded scripting, table building and rendering can go to a smaller model.
Check its output before using it.

Part A. Analyses from saved fits
Extend results/benchmark_sim/summarize_survival_gate_sensitivity.R (and
run_survival_gate_pdac.R for A4) through new functions with roxygen headers and
tests in tests/. Write outputs to
results/benchmark_sim/outputs/survival_gate_followup_2026-11-28/ beside the
existing files. The 90 checkpoints are in data/survival_candidate_fits/evaluate/.

A1. Paired permutation contrast (the new primary descriptive result).
  For each of the 30 seeds, compute for EBMF + Cox (two_step), unit-weight YFB
  (canonical), the separate ridge-Cox arm and the Cox screen:
    - Fisher z of the best-match absolute loading correlation,
    - top-50 planted-gene precision,
  in the primary cell and in the permuted cell. First confirm that the primary
  and permuted cells share each seed's expression matrix (the identical EBMF r
  in both cells suggests they do). Stop and report if they do not.
  Report per method: the mean primary-minus-permuted difference and a paired
  bootstrap 95% interval over seeds. Then report the difference-in-differences
  (method − EBMF) × (primary − permuted), with its interval. Save the per-seed
  paired SDs. Part D uses them for power. Output: permutation_contrast.csv.

A2. Matching robustness.
  Repeat A1's loading measure with two matching rules that avoid best-of-five
  selection: (i) the one-to-one assignment already in ss_aligned_loading, and
  (ii) the R² from regressing the planted loading on all fitted structural
  loadings (span recovery). Output: matching_robustness.csv.

A3. Is the "realistic" cell realistic?
  For the primary, preservation and very-strong-signal cells, compute the
  survival share of loading precision along the survival-active program at
  w_S = 1. Use the same directional definition as the PDAC 0.015% figure: share
  = ρ/(1 + ρ) with ρ = w_S · A_surv / A_gen, defined in section 1 of
  docs/findings/2026-11-20-supervision-influence-brainstorm-findings.md and
  computed in code/share_targeted_ws.R (see also
  docs/findings/2026-11-13-share-targeted-weight-findings.md). Reuse that code
  rather than writing a second version. Also report the true single-program C implied by the simulated log
  hazard in each cell, next to the PDAC within-cohort CV C (about 0.645 to 0.655).
  If the checkpoints lack the moments needed, say exactly which ones and skip
  A3. Do not refit. Output: share_bridge.csv.

A4. PDAC ridge direction: reproducibility, novelty and incremental value.
  Using the saved fold fits in data/:
    - pairwise |r| and top-50 overlap between fold-specific fifth directions
      (fold vs fold, 10 pairs), replacing fold-vs-full as the stability measure.
      The random top-50 overlap expectation at 2,218 genes is about 1.1.
    - R² of each fifth direction on the span of that fold's four expression-only
      loadings and on the full EBMF span.
    - a survival-permutation null for the same procedure: within each training
      fold, permute time/event pairs 20 times, re-estimate only the ridge-Cox
      direction at lambda 10,000 on the fixed expression residual, and recompute
      the fold-vs-fold |r| and top-50 overlap. This is a ridge fit, not a YFB
      fit, so it is allowed. Report where the observed values fall in this null.
    - a refit four-program Cox comparator in training CV (fold C, paired with
      the five-program arm), replacing deletion at fixed coefficients as the
      main incremental-value estimate. Keep the deletion numbers as a secondary
      row. Do not rescore the external series for this. They have been used
      repeatedly, and the existing external result is enough.
  Output: pdac_direction_stability.csv. Patient-level scores stay in data/.

Run the full test suite (Rscript tests/run_tests.R) and the new tests. Commit
Part A: "Add permutation-paired and stability diagnostics to the supervision
follow-up". In the body, list the new outputs and say that no new model fits
were run.

Part B. Reporting changes in
docs/findings/2026-11-28-survival-supervision-evaluation-report.qmd
(render HTML and PDF afterward), and consistent one-line edits to
2026-11-28-survival-supervision-screen-findings.md, PROJECT_STATUS.qmd and
docs/progress_book/current-state.qmd where they repeat the same claims.
B1. Summary: lead with the registered result (no recoveries at 0.70), then the
    A1 permutation contrast as the main evidence that unit-weight YFB's loadings
    respond to survival. Mention the threshold curve after that, as description.
B2. "Sensitivity to the recovery definition": state that the 0.25 cutoff and
    the 0.2989 breakpoint were chosen after seeing the fits. Move the post hoc
    separate-arm rules (margin two at 0.173, activity dropped at 0.203) into one
    short paragraph labeled post hoc, or an appendix table. Drop them from any
    summary.
B3. Use "partial alignment" for r ≈ 0.2 to 0.3, and say once that r = 0.23 is
    about 5% shared variance.
B4. Add a short subsection with A2 (does the result survive non-maximum
    matching?) and A3 (survival share in simulation vs PDAC). Interpret A3
    plainly: if the simulation share is far above 0.015%, the simulated tilt is
    weak evidence about PDAC.
B5. PDAC section: add the sentence that YFB's CV gain over EBMF + Cox comes with
    loadings that agree to 0.999996, so it reflects coefficient estimation. Replace
    the fold-vs-full stability numbers with A4's fold-vs-fold numbers and their
    permutation null. Add the span R² and the refit four-program comparator.
B6. Interpretation: the three questions in the handoff now have answers. Partial
    alignment is supported by the permutation contrast. A fresh simulation is
    registered in draft (Part D). Reproducibility against a permutation null,
    novelty against the EBMF span and refit incremental value are the
    diagnostics for a new program.
Commit Part B: "Lead the supervision follow-up with the permutation contrast".

Part C. docs/progress_book/chapters/2026-11-30.qmd
Keep the structure and the fixes already made. Change only:
C1. Executive summary item about lower cutoffs (fixes-prompt A1.3): restate it
    as the permutation contrast. With real survival, unit-weight YFB's loadings
    moved toward the planted program (mean best-match r 0.226 vs 0.141 with
    permuted survival, top-50 precision 0.292 vs 0.207). EBMF + Cox did not move
    (0.140 vs 0.140). Use the A1 intervals. Keep "descriptive, outside the
    study's recovery rule."
C2. "Recovery cutoff sensitivity": add one paragraph and a small table (or a
    figure built from A1 with a script under docs/progress_book/figures/, same
    conventions as the existing November 30 figures) with the permutation
    contrast. Add one sentence that the 0.25 and 0.299 cutoffs were chosen after
    seeing the fits.
C3. "Exploratory PDAC follow-up": add the coefficient-estimation sentence (B5)
    and A4's fold-vs-fold stability against its permutation null in one or two
    sentences.
C4. Rashid Lab update, "Open issues": the current text asks the lab for a
    defensible 0.7 cutoff. Replace it with the proposal from Part D: use the
    paired real-vs-permuted difference in loading correlation and top-gene
    precision as the primary simulation endpoint, report activity and direction
    separately, and calibrate one cell to PDAC's survival share. Ask the lab
    whether that endpoint is convincing and what effect size would matter. Keep
    it short and plain.
C5. "Open items": replace the item about choosing a minimum correlation cutoff
    with (i) the fresh-simulation registration awaiting Andrew's approval and
    (ii) the A3 result, if it shows the primary cell is stronger than PDAC.
C6. "Recent decisions": add nothing unless Andrew has recorded a decision in
    DECISIONS.md. Do not invent decisions.
Source comments under each changed paragraph, as in the rest of the chapter.
Render the book with the RStudio Quarto
(/Applications/RStudio.app/Contents/Resources/app/quarto/bin/quarto render from
docs/progress_book, TinyTeX on PATH), check the chapter page, commit sources and
changed _book files ("Report the permutation contrast in the November 30
chapter"), redeploy with docs/progress_book/publish_gh_pages.sh, and confirm the
live page. Then repeat the fixes prompt's Part E2 port of docs/progress_book/ and
the linked findings files to main, using the same temporary worktree procedure
(Andrew approves that worktree for this step only). Push main and the working
branch.

Part D. Draft registration (do not run)
Write docs/plans/2026-11-29-supervision-fresh-simulation-plan.md, status "draft,
awaiting Andrew's approval", and add its row to docs/plans/README.md. Contents:
  - Primary estimand: paired difference-in-differences on fresh seeds,
    (YFB − EBMF) × (real survival − permuted survival), on Fisher z of the
    matched loading correlation, using the matching rule A2 supports best (span
    R² or one-to-one, not best-of-five). Fix a one-sided margin and interval rule
    in advance.
  - Co-primary: the same contrast on top-k planted-gene precision, k = 50 and
    k = 300 (the planted-set size), random baseline 0.15.
  - Grid: log-hazard SD in {0.4, 0.6, 0.8} × planted variance share in {0.05%,
    0.1%, 0.5%}, plus one cell calibrated to PDAC (single-program C about 0.62 to
    0.65 and the survival precision share nearest 0.015% from A3). The evidence
    sought is a shift that grows with signal and vanishes under permutation.
  - Secondary outcomes reported separately, not combined into one pass/fail
    rule: coefficient activity and direction, false-active rate in permuted
    cells, convergence, held-out C non-inferiority (margin 0.01 to 0.02), and
    calibration slope. The count-by-cutoff curve is description only, with no
    breakpoint selection.
  - Sample size from A1's per-seed paired SDs. State the target power and the
    resulting seeds per cell. Seeds come from a range not used before.
  - The A4 stability diagnostic (fold-vs-fold reproducibility against a
    survival-permutation null, span novelty, refit incremental value),
    calibrated in simulation before it is applied to PDAC.
  - Arms: EBMF + Cox, unit-weight YFB, and only those candidates whose A1
    difference-in-differences interval excludes zero. Say which those are.
Commit Part D: "Draft the fresh supervision simulation registration".

Part E. Review handoff
Write docs/reviews/2026-11-29-supervision-review-followup-handoff.md (add its
row to docs/reviews/README.md) for an independent reviewer: what changed, the
A1–A4 numbers, any result that contradicts the review's reading (report it
prominently if A1's intervals include zero, or if A2 erases the YFB shift), and
the open questions for the draft registration. Push the working branch.

Report back: the A1 table (per-method contrasts and difference-in-differences
with intervals), the A2 and A3 results, the A4 stability numbers against their
null, the revised chapter executive-summary item and lab-update text, the
commits on each branch, and the live page check.
```
