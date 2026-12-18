#!/usr/bin/env python3
"""
Put every summary figure into one PowerPoint deck.

Reads the figures.json each plot script writes next to its PNGs
(<plots>/qc, <plots>/haplotypes, <plots>/modifier) and builds one 16:9 deck:
a title slide, a section divider per report, then one slide per figure with
the figure's title as the slide title, the PNG scaled to fit, and the figure's
note in the speaker notes. Slides use the standard "Title Only" layout, so
titles stay editable and restyle with the deck's theme.

Needs python-pptx (pip install --user python-pptx).

    make_summary_pptx.py <results>/summary_plots [-o deck.pptx] [--title "..."]
"""
import argparse
import datetime
import json
import os
import sys

SECTIONS = [("qc", "Reads and alignment"), ("haplotypes", "Haplotypes"), ("modifier", "Modifier evidence")]
W, H = 13.333, 7.5            # 16:9, inches
MARGIN = 0.4
TITLE_H = 0.85


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("plots", help="summary_plots directory (holds qc/, haplotypes/, modifier/)")
    ap.add_argument("-o", "--out", help="default: <plots>/summary_plots.pptx")
    ap.add_argument("--title", default="Haplotype-aware long-read analysis: summary figures")
    ap.add_argument("--source", help="results directory named on the title slide (default: the plots directory)")
    args = ap.parse_args()
    try:
        from pptx import Presentation
        from pptx.util import Inches, Pt
    except ImportError:
        sys.exit("[make_summary_pptx] python-pptx is not installed: pip install --user python-pptx")

    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(W), Inches(H)
    L_TITLE, L_SECTION, L_TITLE_ONLY = prs.slide_layouts[0], prs.slide_layouts[2], prs.slide_layouts[5]

    def place(ph, x, y, w, h):
        ph.left, ph.top, ph.width, ph.height = Inches(x), Inches(y), Inches(w), Inches(h)

    s = prs.slides.add_slide(L_TITLE)
    s.shapes.title.text = args.title
    place(s.shapes.title, MARGIN + 0.5, 2.2, W - 2 * MARGIN - 1, 1.5)
    sub = s.placeholders[1]
    sub.text = "Generated %s from %s" % (datetime.date.today().isoformat(), args.source or os.path.abspath(args.plots))
    place(sub, MARGIN + 0.5, 3.9, W - 2 * MARGIN - 1, 1.0)
    for p in sub.text_frame.paragraphs:
        for r in p.runs:
            r.font.size = Pt(14)

    n = 0
    for key, label in SECTIONS:
        man = os.path.join(args.plots, key, "figures.json")
        if not os.path.exists(man):
            sys.stderr.write("[make_summary_pptx] no %s -- skipping %s\n" % (man, label))
            continue
        with open(man) as fh:
            figs = json.load(fh)["figures"]
        d = prs.slides.add_slide(L_SECTION)
        d.shapes.title.text = label
        place(d.shapes.title, MARGIN + 0.5, 2.6, W - 2 * MARGIN - 1, 1.4)
        if len(d.placeholders) > 1:
            d.placeholders[1].text = "%d figures" % len(figs)
            place(d.placeholders[1], MARGIN + 0.5, 4.0, W - 2 * MARGIN - 1, 0.8)
        for f in figs:
            png = os.path.join(args.plots, key, f["png"])
            if not os.path.exists(png):
                continue
            s = prs.slides.add_slide(L_TITLE_ONLY)
            s.shapes.title.text = f["title"]
            place(s.shapes.title, MARGIN, 0.25, W - 2 * MARGIN, TITLE_H)
            # long titles (per-pair / per-family figures) get a smaller size so they stay on one line
            size = 28 if len(f["title"]) <= 55 else (22 if len(f["title"]) <= 75 else 18)
            for p in s.shapes.title.text_frame.paragraphs:
                for r in p.runs:
                    r.font.size = Pt(size)
            # fit the image in the area below the title, keeping its aspect ratio
            box_w, box_h = W - 2 * MARGIN, H - (0.25 + TITLE_H + 0.15) - MARGIN
            pic = s.shapes.add_picture(png, Inches(MARGIN), Inches(0.25 + TITLE_H + 0.15))
            ar = pic.width / float(pic.height)
            w = min(box_w, box_h * ar)
            h = w / ar
            pic.width, pic.height = Inches(w), Inches(h)
            pic.left = Inches(MARGIN + (box_w - w) / 2)
            pic.top = Inches(0.25 + TITLE_H + 0.15 + (box_h - h) / 2)
            pic._element.nvPicPr.cNvPr.set("descr", f["title"])      # alt text
            notes = f.get("note") or ""
            s.notes_slide.notes_text_frame.text = (notes + "\n\n" if notes else "") + "Figure file: %s/%s" % (key, f["png"])
            n += 1
    out = args.out or os.path.join(args.plots, "summary_plots.pptx")
    prs.save(out)
    sys.stderr.write("[make_summary_pptx] %d figure slides -> %s\n" % (n, out))


if __name__ == "__main__":
    main()
