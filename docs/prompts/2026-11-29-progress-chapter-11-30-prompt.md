# Progress book chapter for 2026-11-30 (for Codex)

Author: Andrew Walther. Written 2026-11-29. Paste the fenced block into a Codex
session started in `~/GithubProjects/multiomicsGEP`. Roadmap item: "Progress book
chapter for Monday 2026-11-30" in `ROADMAP.md`.

```text
New task: write the progress book chapter for the advisor meeting on Monday,
November 30, 2026, in this repo (multiomicsGEP). It covers November 20 to 29.
Most of that time went to preparing the oral prelim (December 7), which means the
chapter is short: one main research section and brief notes on the rest.

Other sessions commit here. Stage only the files you change, by path; never
`git commit -a` or `git add -A`. Do not push and do not run publish_gh_pages.sh.
Do not edit presentation/, paper/, results/ or code/, or any earlier chapter
(the November 20 chapter keeps its "To be filled in" placeholders).

Read first:
1. AGENTS.md (progress-book rules: human-writer skill, punctuation in prose).
2. ~/.claude/skills/human-writer/SKILL.md.
3. docs/progress_book/chapters/2026-11-06.qmd (executive summary format) and
   2026-11-20.qmd (Rashid Lab update section, the filled-in November 19 one) for
   structure and tone.
4. Sources for this week (the only sources for numbers):
   - docs/findings/2026-11-20-supervision-influence-brainstorm-findings.md
     (diagnosis, candidate list, and the success definition added 2026-11-23)
   - docs/plans/2026-11-28-survival-supervision-screen-plan.md (registered design)
   - docs/findings/2026-11-28-survival-supervision-screen-findings.md
   - docs/findings/2026-11-28-survival-supervision-evaluation-report.qmd
     (recovery-definition sensitivity, exploratory PDAC follow-up)
   - the saved CSVs those documents cite
   - git log --since=2026-11-20 for what was done and when (commits c2fb4102,
     f2573836, c2d64360, a126bc47, 55393659)
   - docs/progress_book/current-state.qmd (already updated 2026-11-28)

Write docs/progress_book/chapters/2026-11-30.qmd with these sections:

# November 30, 2026

One or two sentences on what the chapter covers (prelim preparation took most of
the period; one registered simulation screen and its follow-up ran on November 28).

## Executive summary
Follow the November 6 chapter: a short "Where things stand" paragraph, then a
numbered "Key progress" list of three or four items, each a bold one-line finding
followed by one or two sentences with its main number.

## Rashid Lab Meeting Update (December 3rd, 2026)
Follow the filled-in November 19 section of the November 20 chapter: a short
"Progress" subsection on what changed since that meeting (the candidate screen
and its follow-up, in plain terms for the lab), and an "Open issues and where
feedback would help" subsection. Include the recovery cutoff there: the 0.7
correlation rule has no recorded rationale, the counts at lower cutoffs are in
the evaluation report, and guidance from the lab or the literature on a
defensible cutoff would help. Keep this section to what the lab needs; the
tables go in the next section.

## Survival supervision: the November 28 candidate screen
- Problem in two or three sentences: at w_S = 1 the expression likelihood
  supplies almost all the loading precision, and raising w_S earlier erased a
  prognostic program and lowered held-out C.
- Design: the registered screen (datasets, the realistic-signal cell, the
  recovery rule of |r| >= 0.7 with an active, correctly oriented coefficient,
  the six-dataset margin, comparators).
- The eight candidates in one table with a one-line definition each and their
  result (converged, recovered, mean structural |r|, mean held-out C), copied
  from the findings note. Say plainly that share targeting could not compute a
  weight from its pilot.
- The separate ridge-Cox program: the C gain and its interval, and the deletion
  check showing the gain is incremental prediction, not a recovered program.
- Sensitivity to the recovery cutoff: the table of counts by cutoff and the
  breakpoints, described as descriptive and outside the registered rule.
- Exploratory PDAC follow-up: training CV and external scoring of the frozen
  fits, labeled exploratory.
- What this means for the method: w_S = 1 stays; the next step is the stronger
  loading supervision listed in current-state.qmd.

## Prelim preparation
Three to five bullets only: the Chapter 4 clarifications committed 2026-11-27,
the rebuilt Part III and Rashid Lab decks for December 3, and the updated
committee question bank. No slide-by-slide detail.

## Recent decisions
Only decisions that appear in the sources or in DECISIONS.md dated 2026-11-20 or
later, each with its reason in one sentence.

## Open items
Carry the November 20 open items forward, updated: stronger loading supervision
first, multimodal balance paused, and anything new the findings list.

Rules:
- Keep the chapter concise. State each finding and number plainly, once. No
  scene-setting, no restating a point in different words, no rhetorical
  questions, no contrast framings ("not X, but Y"), no lists of three for
  rhythm, no closing summary lines that repeat the section.
- Every number comes from the sources above, with the file named in a comment or
  footnote the way earlier chapters cite sources. Never invent a number; if a
  value you want is not in a saved file, leave it out and list it in your report.
- Use the progress book's own terms (YFB, EBMF plus Cox, K = 5, w_S), as in
  current-state.qmd and the November 20 chapter. Mention once that the prelim
  documents call the YFB fit SSBMF.
- No mannered prose, no sentence-initial "Because", no "whereas", no ", so" as a
  connective, no runs of sentences with the same opener. Author Andrew Walther;
  never name an AI tool in a file or commit message.

Then:
1. Add chapters/2026-11-30.qmd to docs/progress_book/_quarto.yml after 2026-11-20.
2. In current-state.qmd, point "reports the current evidence" to the new chapter
   only if that sentence still names November 13; change nothing else there.
3. Render the book from docs/progress_book with
   /Applications/RStudio.app/Contents/Resources/app/quarto/bin/quarto render
   (TinyTeX on PATH: ~/Library/TinyTeX/bin/universal-darwin). Fix any render
   error you caused; report any you did not.
4. Mark the ROADMAP.md item done with the commit hash.
5. Commit the chapter, _quarto.yml, current-state.qmd (if changed), the rendered
   _book files that the repo already tracks, and ROADMAP.md:
   "Add the November 30 progress book chapter".

Report: the sections written, every number with its source file, anything left
out because it could not be traced, and the render result.
```
