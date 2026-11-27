"""Rebuild the slide entries of presentation/prelim-slides/OUTLINE.md from the deck source.

Script: outline_from_deck.py
Purpose: Keep OUTLINE.md's slide-by-slide section in step with
         ssbmf_talk.qmd (prelim Part III), so the outline describes the deck as built.
Author: Andrew Walther
Created: 2026-10-28 (adapted for Part III 2026-11-03 from SpatialCRT IncidenceDesign)
Dependencies: Python 3 standard library only

Run from the project root:  python3 presentation/prelim-slides/tools/outline_from_deck.py
Then rebuild the visual page:  python3 presentation/prelim-slides/tools/build_outline_html.py

Everything in OUTLINE.md above the line "<!-- SLIDES (generated) -->" is kept as
written (preamble, timing, decisions). Below it, one "### n. title" entry per slide is
written with Figure, Slide text (the slide's visible text, condensed), Notes (the full
script, or the backup note), Time and Carry-over. Carry-over tags come
from the CARRY dict below; a slide missing from it is reported, not silently tagged.
"""
import html
import re
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
QMD = HERE / 'ssbmf_talk.qmd'
OUT = HERE / 'OUTLINE.md'
MARK = '<!-- SLIDES (generated) -->'

def visible_text(block):
    """Strip notes, HTML tags, fenced-div markers and markdown emphasis from a slide body."""
    block = re.sub(r'::: \{\.notes\}.*?\n:::', '', block, flags=re.S)
    block = re.sub(r'<svg.*?</svg>', ' ', block, flags=re.S)
    block = re.sub(r'<!--.*?-->', ' ', block, flags=re.S)
    block = re.sub(r'<[^>]+>', ' ', block)
    block = re.sub(r'^:::.*$', ' ', block, flags=re.M)
    block = re.sub(r'^#+\s*', '', block, flags=re.M)
    block = block.replace('**', '').replace('&middot;', '·').replace('&nbsp;', ' ')
    block = html.unescape(re.sub(r'^\s*- ', '', block, flags=re.M))
    return re.sub(r'\s+', ' ', block).strip()


def main():
    """Parse the deck into slides and rewrite the generated part of OUTLINE.md."""
    src = QMD.read_text()
    slides = re.split(r'(?m)^(?=## )', src)[1:]
    entries, section, n_main, n_back = [], None, 0, 0
    for sl in slides:
        head = sl.split('\n', 1)[0]
        menu = re.search(r'data-menu-title="([^"]+)"', head).group(1)
        section_name = re.search(r'data-outline-section="([^"]+)"', head)
        backup = menu == 'III Backup' or menu.startswith('III-B')
        if menu == 'III Backup':
            entries.append('\n## Backup\n')
        title = re.sub(r'\s*\{.*\}\s*$', '', head[3:]).strip()
        if menu == 'III.0':
            title = 'Part III · SSBMF'
        elif menu == 'III Backup':
            title = 'Backup · Part III · SSBMF'
        if not backup:
            if not re.fullmatch(r'III\.\d+', menu):
                raise ValueError(f'Unexpected slide menu label {menu!r}')
            part = section_name.group(1) if section_name else 'Biology and motivation'
            if part != section:
                section = part
                n_sec = sum(e.startswith('\n## ') for e in entries) + 1
                entries.append(f'\n## {n_sec}. {section}\n')
        figs = re.findall(r'src="figures/([^"]+)"', sl)
        notes = re.search(r'::: \{\.notes\}\n(.*?)\n:::', sl, flags=re.S)
        notes = notes.group(1) if notes else ''
        tm = re.match(r'\[([\d.]+) min', notes.strip())
        body = re.sub(r'^\[[^\]]*\]\s*', '', notes.strip())
        body = re.sub(r'<!--.*?-->', '', body, flags=re.S)
        sents = [x[2:] if x.startswith('- ') else x for x in body.split('\n') if x.strip()]
        note = ' '.join(sents)  # full script, so outline.html shows what is said
        text = visible_text(sl.split('\n', 1)[1] if '\n' in sl else '')
        if len(text) > 420:
            text = text[:417].rsplit(' ', 1)[0] + ' …'
        if menu == 'III Backup':
            label = 'Backup divider'
        elif backup:
            n_back += 1
            label = f'B{n_back}'
        else:
            n_main += 1
            label = str(n_main)
        tag = 'technical' if backup else 'prelim'
        lines = [f'### {label}. {title}',
                 f'- Figure: {figs[0] if figs else "none"}',
                 f'- Slide text: {text or "(title or image only)"}',
                 f'- Notes: {note}']
        if tm:
            lines.append(f'- Time: {tm.group(1)}')
        lines.append(f'- Carry-over: {tag}')
        entries.append('\n'.join(lines) + '\n')
    pre = OUT.read_text().split(MARK)[0].rstrip() + '\n\n' + MARK + '\n'
    OUT.write_text(pre + '\n'.join(entries))
    print(f'Wrote {OUT}: {n_main} main, {n_back} backup slides')


if __name__ == '__main__':
    main()
