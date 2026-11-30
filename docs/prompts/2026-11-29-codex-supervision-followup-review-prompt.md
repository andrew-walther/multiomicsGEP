# Independent review and fixes for the supervision follow-up (for Codex)

Author: Andrew Walther. Written 2026-11-29. Follows
`2026-11-29-codex-supervision-review-followup-prompt.md` (commits `4243e15f`,
`756d1a53`, `a5c9f7fe`, `4f734b17`, `e4d1d346`). AGENTS.md requires an independent
review of supervision work before merging. Run Part 1 in a fresh Codex session that
did not write the follow-up, on the strongest model.

```text
New task: independently review the November 29 survival supervision follow-up,
then fix what the review finds plus five known reporting items. Repo multiomicsGEP,
branch ssbmf/survival-supervision-yfb. Rules: stage only files you change, by
path; author Andrew Walther; never name an AI tool in a file or commit; apply
~/.claude/skills/human-writer/SKILL.md and the AGENTS.md prose rules; every
number comes from a saved CSV or a script run here. No new simulations, YFB fits
or external scoring.

Part 1. Review (read-only until written up)
Read the task spec docs/prompts/2026-11-29-codex-supervision-review-followup-prompt.md,
the handoff docs/reviews/2026-11-29-supervision-review-followup-handoff.md, the
code in `git show 4243e15f`, the CSVs in
results/benchmark_sim/outputs/survival_gate_followup_2026-11-28/
(permutation_contrast, matching_robustness, share_bridge,
pdac_direction_stability, pdac_structure), the evaluation report .qmd, the
November 30 chapter and docs/plans/2026-11-29-supervision-fresh-simulation-plan.md.
Check: seed pairing, bootstrap, Fisher z, span R², one-to-one matching, the PDAC
fold-vs-fold stability and its permutation null, the refit four-program
comparator, leakage, and any reported number that does not match its CSV.
Specifically confirm or explain why the mean fold-vs-fold |r| for the ridge
direction (0.514) exceeds the earlier fold-vs-full mean (about 0.45, from
pdac_structure.csv). Write findings ranked by severity, with file:line, to the
end of the handoff under "Independent review (2026-11-29)".

Part 2. Fixes
Fix every confirmed bug and mismatch from Part 1 and rerun what it affects. Then
make these reporting changes in the evaluation report, the November 30 chapter
and current-state.qmd where they apply:
 a. Frame the YFB shift against the comparison arms. Any survival-using method
    should move toward a planted program that drives survival. The Cox screen
    moved more than twice as far (Fisher z +0.214 vs +0.093). State that YFB's
    supervision effect is real but small, and give it in shared variance
    (r 0.141 → 0.226 is about 2% → 5%). Revise executive summary item 3 to match.
 b. Report the fifth term's refit CV gain (+0.0099, SE 0.0054) next to its
    external deletion result (−0.0205), so the CV number is not read alone.
 c. Describe the 20-draw permutation results with their resolution: the smallest
    attainable p is about 0.05, so 1 of 20 is roughly p ≈ 0.1.
 d. Say that A3 is unanswered (moments not saved) and that the oracle C of
    0.680 suggests the primary cell is not far stronger than PDAC by concordance,
    while noting the two C values estimate different quantities.
 e. Registration: raise the permutation draws for the stability diagnostic to at
    least 200, and add a short compute estimate for 132 seeds per cell across the
    grid. Add a reduced-grid option (for example the PDAC-calibrated cell plus
    one weaker and one stronger cell) for Andrew to choose. Keep status "draft,
    awaiting Andrew's approval".
Run Rscript tests/run_tests.R. Render the report and the book, redeploy with
docs/progress_book/publish_gh_pages.sh, port docs/progress_book/ and the changed
findings to main with the same temporary-worktree procedure as before (approved
for this step only), and push both branches. Commit in logical pieces with
detailed messages.

Report: the review findings and what was fixed, the revised item 3 text, the
compute estimate and grid options, commits, and the live page check.
```
