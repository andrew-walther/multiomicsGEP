#!/usr/bin/env python3
# ============================================================
# Script: build_notes_view.py
# Purpose: Build notes/notes_view.html, a refreshable list of every slide's
#          speaker notes with a thumbnail of the rendered slide beside them.
# Author: Andrew Walther
# Created: 2026-12-02
# Dependencies: python3 standard library; Google Chrome (headless, for thumbnails)
# ============================================================
"""Usage (from anywhere):

    python3 tools/build_notes_view.py            # notes from the .qmd; thumbnails refreshed
                                                 # only if the rendered .html is newer
    python3 tools/build_notes_view.py --no-thumbs  # notes only (fast)

The notes are read straight from rashid_lab_talk.qmd, so they are current even
before the deck is re-rendered. Thumbnails come from the rendered .html, so
re-render the deck first when slide content changed. Reload notes_view.html in
the browser after each run.
"""
import html
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
QMD = HERE / "rashid_lab_talk.qmd"
DECK = HERE / "rashid_lab_talk.html"
OUT = HERE / "notes" / "notes_view.html"
THUMBS = HERE / "notes" / "thumbs"
CHROME = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
WPM = 145  # spoken words per minute used for the timing check


def parse_slides():
    """Return a list of dicts: index, title, marker minutes, running, notes lines."""
    slides, cur, in_notes = [], None, False
    for line in QMD.read_text().split("\n"):
        if line.startswith("## "):
            title = re.sub(r"\s*\{.*\}\s*$", "", line[3:]).strip()
            m = re.search(r'data-menu-title="([^"]*)"', line)
            cur = {"idx": len(slides), "title": title or (m.group(1) if m else ""),
                   "menu": m.group(1) if m else "", "notes": [], "min": None,
                   "run": None, "backup": "backup-slide" in line}
            slides.append(cur)
            in_notes = False
        elif line.startswith("::: {.notes}"):
            in_notes = True
        elif in_notes and line.strip() == ":::":
            in_notes = False
        elif in_notes and cur is not None:
            m = re.match(r"\[([\d.]+) min \| running ([\d.]+)\]", line.strip())
            if m:
                cur["min"], cur["run"] = float(m.group(1)), float(m.group(2))
            else:
                cur["notes"].append(line)
    return slides


def split_asked(txt):
    """Split notes text at the first '-----' line: (spoken script, if-asked material)."""
    parts = re.split(r"(?m)^\s*-{5,}\s*$", txt, maxsplit=1)
    return parts[0], (parts[1] if len(parts) > 1 else "")


def spoken_text(lines):
    """Spoken script only: no HTML comments, nothing after the '-----' separator."""
    txt = re.sub(r"<!--.*?-->", "", "\n".join(lines), flags=re.S)
    return split_asked(txt)[0]


def md_lines(txt):
    """Render the small Markdown subset used in the notes as list items and paragraphs."""
    out = []
    for raw in txt.split("\n"):
        s = raw.strip()
        if not s:
            continue
        bullet = s.startswith("- ")
        s = s[2:] if bullet else s
        s = html.escape(s, quote=False)
        s = re.sub(r"&lt;(/?su[bp])&gt;", r"<\1>", s)  # keep <sub>/<sup>
        s = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", s)
        s = re.sub(r"`([^`]+)`", r"<code>\1</code>", s)
        out.append(f"<li>{s}</li>" if bullet else f"<p>{s}</p>")
    return out


def notes_html(lines):
    """Spoken script, then (after a divider) the optional if-asked material."""
    txt = "\n".join(lines)
    comments = re.findall(r"<!--(.*?)-->", txt, flags=re.S)
    txt = re.sub(r"<!--.*?-->", "", txt, flags=re.S)
    script, asked = split_asked(txt)
    body = "<ul>" + "".join(md_lines(script)) + "</ul>" if script.strip() else "<p class='none'>(no notes)</p>"
    if asked.strip():
        body += ("<div class='askdiv'>If asked only &mdash; not part of the script</div>"
                 "<ul class='asked'>" + "".join(md_lines(asked)) + "</ul>")
    src = "".join(f"<div class='src'>{html.escape(c.strip())}</div>" for c in comments)
    return body + src


def make_thumb(i):
    """Screenshot slide i (0-based) of the rendered deck with headless Chrome."""
    out = THUMBS / f"s{i:02d}.png"
    subprocess.run([CHROME, "--headless=new", "--disable-gpu", "--hide-scrollbars",
                    "--window-size=1920,1080", "--virtual-time-budget=8000",
                    f"--screenshot={out}", f"file://{DECK}#/{i}"],
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)


def refresh_thumbs(n):
    THUMBS.mkdir(parents=True, exist_ok=True)
    stale = [i for i in range(n)
             if not (THUMBS / f"s{i:02d}.png").exists()
             or (THUMBS / f"s{i:02d}.png").stat().st_mtime < DECK.stat().st_mtime]
    if stale:
        print(f"Rendering {len(stale)} thumbnails ...")
        with ThreadPoolExecutor(max_workers=4) as ex:
            list(ex.map(make_thumb, stale))


CSS = """
body{font:17px/1.5 'Source Sans 3',Helvetica,Arial,sans-serif;margin:0;color:#222;background:#f4f6f8}
header{position:sticky;top:0;background:#13294B;color:#fff;padding:.6em 1.2em;z-index:9}
header span{opacity:.8;font-size:.85em;margin-left:1.2em}
.slide{display:flex;gap:1.4em;background:#fff;margin:1em auto;max-width:1400px;padding:1em 1.2em;
border-radius:6px;box-shadow:0 1px 3px #0002}
.thumb{flex:0 0 440px}.thumb img{width:440px;border:1px solid #ccd;display:block}
.body{flex:1;min-width:0}
h2{margin:.1em 0 .2em;font-size:1.1em;color:#13294B}
.meta{font-size:.8em;color:#555;margin-bottom:.5em}
.meta .over{color:#b34226;font-weight:700}
ul{padding-left:1.2em;margin:.3em 0}li{margin:.5em 0}
.src{font-size:.75em;color:#777;margin-top:.5em;border-top:1px dashed #ddd;padding-top:.3em}
.asked{color:#555;background:#fffbe6;padding:.3em .6em .3em 1.6em;border-radius:4px}.askdiv{margin-top:.8em;border-top:3px double #b34226;padding-top:.3em;color:#b34226;font-size:.8em;font-weight:700;text-transform:uppercase}.none{color:#999}code{background:#eef;padding:0 .2em}
h1{font-size:1.1em;margin:1.4em auto .2em;max-width:1400px;color:#13294B}
@media print{
@page{size:letter landscape;margin:.4in}
body{background:#fff;font-size:12.5px;-webkit-print-color-adjust:exact;print-color-adjust:exact}
header{position:static}
.slide{break-inside:avoid;box-shadow:none;border:1px solid #ccd;margin:.5em 0;max-width:none}
.thumb{flex:0 0 300px}.thumb img{width:300px}
}
"""


def main():
    thumbs = "--no-thumbs" not in sys.argv
    slides = parse_slides()
    if thumbs:
        refresh_thumbs(len(slides))
    main_n = sum(1 for s in slides if s["min"] is not None)
    tot_words = tot_min = 0
    cards = []
    for s in slides:
        words = len(spoken_text(s["notes"]).split())
        spoken = words / WPM
        if s["min"] is not None:
            tot_words += words
            tot_min += s["min"]
        flag = ""
        if s["min"] is not None and spoken > s["min"] * 1.1:
            flag = " <span class='over'>over marker</span>"
        timing = (f"marker {s['min']} min &middot; running {s['run']} &middot; " if s["min"] is not None else "")
        label = "Backup" if s["backup"] else f"Slide {s['idx'] + 1}"
        img = f"thumbs/s{s['idx']:02d}.png"
        cards.append(
            f"<section class='slide' id='s{s['idx'] + 1}'><div class='thumb'><img src='{img}' loading='lazy'></div>"
            f"<div class='body'><h2>{label} {s['idx'] + 1 if s['backup'] else ''} &middot; {html.escape(s['title'] or s['menu'])}</h2>"
            f"<div class='meta'>{timing}{words} words &asymp; {spoken:.2f} min at {WPM} wpm{flag}</div>"
            f"{notes_html(s['notes'])}</div></section>")
    # The main/backup boundary is the first slide without a time marker.
    head = (f"<header><b>Speaker notes</b><span>Main talk: {main_n} slides, markers {tot_min:.2f} min, "
            f"notes {tot_words} words &asymp; {tot_words / WPM:.1f} min at {WPM} wpm &middot; "
            f"generated from rashid_lab_talk.qmd</span></header>")
    OUT.write_text("<!doctype html><meta charset='utf-8'><title>Speaker notes</title>"
                   f"<style>{CSS}</style>{head}" + "".join(cards))
    print(f"Wrote {OUT} ({len(slides)} slides; main {main_n}, {tot_words} words, {tot_words / WPM:.1f} min)")


if __name__ == "__main__":
    main()
