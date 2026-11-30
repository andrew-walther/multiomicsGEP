# November 30 chapter fixes, architecture backup, and branch housekeeping (for Codex)

Author: Andrew Walther. Written 2026-11-29. Follows
`2026-11-29-progress-chapter-11-30-prompt.md` (chapter commits `538f058d`, `b988ef48`;
deck commit `cc1fa3dc`; deployed from `e7d98ff4` on `codex/progress-book-2026-11-30`).
Paste the fenced block into a Codex session started in `~/GithubProjects/multiomicsGEP`.

```text
New task: fix four items in the November 30 progress book chapter and the
current-state page, move the architecture backup slide into the current Part III
standalone deck, redeploy the book, push the working branch, and put the updated
notebook on main. Work in this repo (multiomicsGEP), on the checked-out branch
ssbmf/survival-supervision-yfb unless a step says otherwise.

Rules: stage only files you change, by path; never `git commit -a` or `git add -A`.
Author is Andrew Walther; never name an AI tool in a file or commit message. Apply
~/.claude/skills/human-writer/SKILL.md and the progress-book rules in AGENTS.md. No
sentence-initial "Because", no "whereas", no ", so" as a connective, no runs of
sentences with the same opener, no contrast framings ("not X, but Y"). Every number
comes from the sources the chapter already cites (docs/findings/2026-11-28-*.{md,qmd}
and the saved CSVs); never invent one. Keep the prelim preparation section out (author
decision) and leave the titles inside the three November 30 figures as they are.

Part A. docs/progress_book/chapters/2026-11-30.qmd

A1. Rewrite the executive summary so it leads with the main result.
  - "Where things stand": the working model (signed YFB, K = 5, w_S = 1; the prelim
    documents call it SSBMF), that no tested change gave survival enough influence to
    recover a weak prognostic program at realistic signal, that w_S = 1 stays, and
    that stronger loading supervision is the next step. Three or four sentences.
  - "Key progress": four numbered items, each a bold one-line finding plus one or two
    sentences with its numbers:
    1. No candidate recovered the weak program at realistic survival signal: each of
       the seven fitted candidates recovered 0 of 30 at the 0.7 cutoff, and share
       targeting could not compute a weight. Under much stronger survival signal,
       unit-weight YFB recovered 11 of 30 and EBMF plus Cox none (positive control).
    2. The separate ridge-Cox direction improved simulated prediction without
       recovering the program: +0.016 mean held-out C over unit-weight YFB (0.001 to
       0.030), mean loading correlation 0.230, and in the exploratory PDAC scoring it
       had the lowest external C (0.617 against 0.633 for EBMF plus Cox).
    3. At lower cutoffs, unit-weight YFB aligns with the planted program more often
       than EBMF plus Cox: 12 against 3 at a cutoff of 0.25. Descriptive, outside the
       study's recovery rule.
    4. The PDAC programs still match the unsupervised ones: mean aligned loading
       correlation 0.999996 between YFB and EBMF in the full training fits.
  - Drop the current item about convergence with revised survival updates from the
    summary. Keep that detail where it already appears in the candidate section.

A2. Rashid Lab Meeting Update, "Progress" bullets: replace "Its stability and
  performance in PDAC gave little evidence of a reproducible prognostic program" with
  the numbers: the added ridge-Cox coefficient was active in 2 of 5 training folds,
  and its pair-weighted external C was 0.0161 below EBMF plus Cox (95% paired
  donor-bootstrap interval −0.0301 to −0.0015). Keep the bullets plain and short for
  the lab.

A3. Candidate table, share-targeted row: Converged "Not fit", Recovered "–", and "–"
  for both means. Keep the sentence under the table that explains why.

Part B. docs/progress_book/current-state.qmd
  Restore a dated first line: "Updated November 30, 2026." before "The working model
  is ...". Change nothing else.

Part C. Render, check and deploy the book
  1. Render from docs/progress_book with
     /Applications/RStudio.app/Contents/Resources/app/quarto/bin/quarto render
     (TinyTeX on PATH: ~/Library/TinyTeX/bin/universal-darwin).
  2. Open the rendered chapter and current-state pages and confirm the changes.
  3. Commit on ssbmf/survival-supervision-yfb: the chapter, current-state.qmd, and
     the rendered _book files that changed, including the currently untracked
     _book/chapters/2026-11-30.html, _book/figures/2026-11-30/ and the new
     site_libs CSS file ("Lead the November 30 summary with the screen result").
  4. Redeploy with docs/progress_book/publish_gh_pages.sh and confirm the live
     chapter shows the new executive summary.

Part D. Architecture backup in the current Part III standalone deck
  The current standalone Part III deck is
  presentation/2026-12-03-walther-lab-meeting/rashid_lab_talk.qmd. The prelim Part III
  will be trimmed from it. presentation/prelim-slides/ssbmf_talk.qmd is the older
  prelim copy; do not develop it further.
  1. Copy docs/progress_book/figures/supervision-states.svg to
     presentation/prelim-slides/figures/supervision-states.svg (the one home of Part
     III figures; the mirror into bios-dissertation copies only prelim-slides/).
  2. In rashid_lab_talk.qmd add one backup slide AFTER the current last backup
     ("Backup · Programs 4 and 5 have distinct gene poles"), so no existing backup
     number changes:
     ## Backup &middot; Where survival enters the factorization {.backup-slide data-menu-title="B: Model architecture" data-footer-part="Backup"}
     with the figure from ../prelim-slides/figures/supervision-states.svg filling the
     slide height (same img style as the other backups), one short caption line in
     the deck's terms (EBMF followed by Cox, SSBMF; in the working fit at unit weight
     survival has little influence on the loadings), and speaker notes that explain
     the three panels in plain words: the historical two-step benchmark with no
     survival feedback to the loadings, the working single-modality SSBMF fit where
     the Cox term can enter the loading update through YF, and the proposed
     multimodal extension with shared patient scores and separate loadings for each
     data type. Use the deck's names (SSBMF, EBMF) on the slide; "YFB" may appear in
     the notes once, as the code name.
  3. In ssbmf_talk.qmd change only the image path of the slide "Where survival enters
     the factorization" to figures/supervision-states.svg, which keeps the mirrored
     copy self-contained. Do not change anything else in that deck.
  4. Render both decks with the RStudio Quarto. Screenshot the new backup slide at
     1920 × 1080 with headless Chrome
     ("/Applications/Google Chrome.app/Contents/MacOS/Google Chrome" --headless=new
     --hide-scrollbars --window-size=1920,1080 --virtual-time-budget=4000
     --screenshot=<out>.png "file://<absolute path to html>#/<index>")
     and check that the diagram is legible (text about 20 px or more) and fills the
     slide.
  5. Commit the SVG copy, both decks' .qmd and .html: "Add the model architecture
     backup to the Rashid Lab deck". Let the post-commit hook run this time (it
     mirrors prelim-slides/ into bios-dissertation, including the six figures redrawn
     on 2026-11-28, which is expected). Afterward check
     paper/prelim/tools/sync.log and report the bios-dissertation commit it made.

Part E. Branches
  1. Push ssbmf/survival-supervision-yfb to origin.
  2. Put the updated notebook on main without merging the branch. Main
     (origin/main = 55393659) is an ancestor of the working branch. Do not switch
     branches in this checkout: other sessions use it. Create a temporary git
     worktree of main under /tmp (Andrew approves this one worktree for this step),
     and in it check out from ssbmf/survival-supervision-yfb only:
       - docs/progress_book/ (sources, figures, figure scripts, _book, _quarto.yml)
       - the findings files the book links to: docs/findings/2026-11-20-supervision-
         influence-brainstorm-findings.md and docs/findings/2026-11-28-survival-
         supervision-*.{md,qmd,html,pdf}, and docs/findings/README.md
     Commit them on main ("Bring the progress book up to November 30"), push main,
     then remove the worktree. Before committing, list any relative link in the
     ported files that points to a path missing on main (for example results/ CSVs)
     and report them; do not port code or results.
  3. Leave codex/progress-book-2026-11-30 as is and report whether it can be deleted
     (its book content should now match main).

Report: the summary and lab-update text as written, the deck screenshot path and the
smallest text size on the new backup, the commits on each branch, the sync.log result,
the live page check, and any broken links on main.
```
