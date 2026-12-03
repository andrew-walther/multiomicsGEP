# Notes for the 2026-12-03 Rashid Lab talk

Author: Andrew Walther

The speaker notes live in `../rashid_lab_talk.qmd` (the `::: {.notes}` block under each slide).
Each block has a `[x min | running y]` line, the spoken script, a `-----` divider, then
`**Question: ...**` items that are used only if asked. Nothing below the divider is spoken.

| File | What it is | How to refresh |
|---|---|---|
| `notes_view.html` | Slide thumbnails beside the notes, with word counts and timing (generated, untracked) | `python3 tools/build_notes_view.py` after re-rendering the deck |
| `speaker_notes.pdf` | The same view as a printable PDF in slide order | `"/Applications/Google Chrome.app/Contents/MacOS/Google Chrome" --headless=new --no-pdf-header-footer --print-to-pdf=notes/speaker_notes.pdf file://$PWD/notes/notes_view.html` |
| `lab_meeting_dec3_companion.tex/.pdf` | Companion document: summary, per-slide guide, script, likely questions, glossary, number sources | `PATH="$HOME/Library/TinyTeX/bin/universal-darwin:$PATH" python3 tools/build_companion.py` |
| `2026-12-02-revision-plan.md`, `2026-12-02-trimmed-material.md` | Earlier planning notes and cut material | |

Markers: `python3 tools/update_markers.py` rewrites the minute markers from the spoken word count
(145 words per minute, nearest quarter minute). Render the deck with RStudio's Quarto
(`/Applications/RStudio.app/Contents/Resources/app/quarto/bin/quarto render rashid_lab_talk.qmd`).
