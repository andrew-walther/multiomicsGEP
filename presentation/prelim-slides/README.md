# Prelim Part III

This folder holds the final Part III deck for December 7, 2026. As of
2026-12-07 `ssbmf_talk.qmd` is the Part III region of the presented prelim
deck (`bios-dissertation/slides/prelim/draft/prelim_deck.qmd`) after the Brief A
edits and the restricted-survival (omega) slides, with the same content as the standalone
`2026-12-03-walther-lab-meeting/prelim/part3_ssbmf.qmd` (the two differ only in
figure and theme paths). The earlier working deck, theme and outline are in
`archive/` (`*_2026-12-06_pre-brief-a.*`). Build scripts and shared figures live
here, and the deck has a local copy of its theme (`theme/deck.css` is the
December 3 deck's version).

From the repository root, run the figure or outline builder that matches the
change. Render `ssbmf_talk.qmd` from this folder using the Quarto command in
the [presentation index](../README.md).

```sh
Rscript presentation/prelim-slides/tools/make_figures.R
python3 presentation/prelim-slides/tools/make_diagrams.py
python3 presentation/prelim-slides/tools/outline_from_deck.py
python3 presentation/prelim-slides/tools/build_outline_html.py
```

A commit touching this folder triggers
`tools/sync_slides_to_prelim.sh` through the post-commit hook. It mirrors
the source, outline, theme, and figures to
`bios-dissertation/slides/prelim/part-3/`. The hook logs to
`paper/prelim/tools/sync.log` in this repository.
