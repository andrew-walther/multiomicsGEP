# Prelim Part III

This folder holds the working Part III deck for December 7, 2026. The next
trim will use the December 3 standalone talk after review. Build scripts
and shared figures live here, and the deck has a local copy of its theme.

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
