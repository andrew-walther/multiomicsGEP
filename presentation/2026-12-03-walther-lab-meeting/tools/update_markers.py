#!/usr/bin/env python3
# ============================================================
# Script: update_markers.py
# Purpose: Rewrite each main slide's "[x min | running y]" line in
#          rashid_lab_talk.qmd from the spoken word count of its notes.
# Author: Andrew Walther
# Created: 2026-12-03
# Dependencies: python3 standard library; tools/build_notes_view.py (same folder)
# ============================================================
"""Usage: python3 tools/update_markers.py [--dry-run]

Spoken text is everything in a slide's notes above the '-----' divider (HTML
comments excluded), counted at WPM words per minute and rounded to the nearest
quarter minute (minimum 0.25). Running totals are cumulative over the main
slides. Backup slides carry no marker and are left alone.
"""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_notes_view as b  # noqa: E402


def fmt(x):
    """Format minutes without trailing zeros: 1.0 -> '1', 1.25 -> '1.25'."""
    return f"{x:.2f}".rstrip("0").rstrip(".")


def main():
    dry = "--dry-run" in sys.argv
    slides = [s for s in b.parse_slides() if s["min"] is not None]
    new, run = [], 0.0
    for s in slides:
        words = len(b.spoken_text(s["notes"]).split())
        m = max(0.25, round(words / b.WPM * 4) / 4)
        run += m
        new.append((m, run, words))
    out, i = [], 0
    for line in b.QMD.read_text().split("\n"):
        if re.match(r"\[[\d.]+ min \| running [\d.]+\]$", line.strip()):
            m, r, _ = new[i]
            line = f"[{fmt(m)} min | running {fmt(r)}]"
            i += 1
        out.append(line)
    assert i == len(slides), (i, len(slides))
    for s, (m, r, w) in zip(slides, new):
        print(f"{s['idx'] + 1:>2} {s['min']:>5} -> {fmt(m):>5} running {fmt(r):>6}  {w:>4} words  {s['title'][:45]}")
    print(f"Total {fmt(run)} min")
    if not dry:
        b.QMD.write_text("\n".join(out))


if __name__ == "__main__":
    main()
