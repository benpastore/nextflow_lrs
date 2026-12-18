"""
Shared style + helpers for the summary plot scripts in this folder.

Static print figures, light surface only. Colours come from the dataviz
reference palette: categorical hues in a fixed order (never cycled), one
sequential blue ramp for ordered values (IBD0 -> IBD2), neutral grey for
missing / unknown.
"""
import glob
import gzip
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                       # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402

# categorical slots, fixed order
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
# sequential blue (light -> dark), from step 250 so the lightest still clears 2:1 on white
SEQ = ["#84b9f3", "#519ced", "#2370cd", "#1757ac", "#0e3d7e"]
NEUTRAL = "#c2c2c2"      # missing / unknown
SURFACE = "#ffffff"
INK = "#191919"
INK2 = "#666666"
GRID = "#e7e7e7"
AXIS = "#c2c2c2"

# ordered IBD states -> sequential ramp; unknown -> neutral
IBD_COLORS = {"IBD0": SEQ[0], "IBD1": SEQ[2], "IBD2": SEQ[4], ".": NEUTRAL}
IBD_ORDER = ["IBD0", "IBD1", "IBD2", "."]
IBD_LABEL = {"IBD0": "IBD0 (no copy shared)", "IBD1": "IBD1 (one copy shared)",
             "IBD2": "IBD2 (both copies shared)", ".": "unknown"}

AUTOSOMES = ["chr%d" % i for i in range(1, 23)]


def setup():
    plt.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
        "font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlelocation": "left",
        "axes.labelcolor": INK2, "axes.edgecolor": AXIS, "axes.linewidth": 0.8,
        "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
        "legend.frameon": False, "legend.fontsize": 8,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def log(tag, msg):
    sys.stderr.write("[%s] %s\n" % (tag, msg))


def find(root, *patterns):
    """Sorted files under root matching any glob pattern (relative to root)."""
    out = []
    for p in patterns:
        out += glob.glob(os.path.join(root, p), recursive=True)
    return sorted(set(out))


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def sample_of(path):
    """Sample ID from a pipeline file name: text before the first '.'."""
    return os.path.basename(path).split(".")[0]


def color_map(keys):
    """Fixed categorical colour per key, in first-seen order (max 8, then grey)."""
    keys = list(dict.fromkeys(keys))
    return {k: (SERIES[i] if i < len(SERIES) else NEUTRAL) for i, k in enumerate(keys)}


def chrom_key(c):
    x = c[3:] if c.startswith("chr") else c
    return (0, int(x)) if x.isdigit() else (1, {"X": 23, "Y": 24, "M": 25}.get(x, 99), x)


def empty_note(ax, text):
    ax.text(0.5, 0.5, text, ha="center", va="center", color=INK2, transform=ax.transAxes)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(False)


def bar_end_labels(ax, bars, fmt="{:,.0f}", horizontal=False):
    """Value at the end of each bar (selective use: few bars only)."""
    for b in bars:
        v = b.get_width() if horizontal else b.get_height()
        if v == 0:
            continue
        if horizontal:
            ax.annotate(fmt.format(v), (v, b.get_y() + b.get_height() / 2), xytext=(3, 0),
                        textcoords="offset points", va="center", fontsize=7, color=INK2)
        else:
            ax.annotate(fmt.format(v), (b.get_x() + b.get_width() / 2, v), xytext=(0, 2),
                        textcoords="offset points", ha="center", fontsize=7, color=INK2)


class Report:
    """Collects figures: each saved as PNG, all of them in one PDF, plus the
    data behind each figure as TSV (the table view)."""

    def __init__(self, outdir, name):
        self.outdir = outdir
        os.makedirs(os.path.join(outdir, "png"), exist_ok=True)
        os.makedirs(os.path.join(outdir, "tables"), exist_ok=True)
        self.pdf = PdfPages(os.path.join(outdir, name + ".pdf"))
        self.n = 0
        self.name = name
        self.manifest = []      # (png, title, note) per figure, for make_summary_pptx.py

    def save(self, fig, stem, title=None, note=None):
        # place title / note from the axes' real extent (ticks, labels, legends
        # included), so neither overlaps nor leaves a gap on tall figures
        r = fig.canvas.get_renderer()
        boxes = [a.get_tightbbox(r) for a in fig.axes if a.get_visible()]
        h = fig.bbox.height
        top = max(b.y1 for b in boxes) / h if boxes else 0.95
        bottom = min(b.y0 for b in boxes) / h if boxes else 0.05
        pad = 0.12 * fig.dpi / h
        if title:
            fig.suptitle(title, x=0.01, y=top + pad, ha="left", va="bottom", fontsize=12,
                         fontweight="bold", color=INK)
        if note:
            fig.text(0.01, bottom - pad, note, ha="left", va="top", fontsize=7, color=INK2)
        self.n += 1
        fn = "%s_%02d_%s.png" % (self.name, self.n, stem)
        fig.savefig(os.path.join(self.outdir, "png", fn), dpi=200, bbox_inches="tight")
        self.manifest.append({"png": os.path.join("png", fn), "title": title or stem, "note": note or ""})
        self.pdf.savefig(fig, bbox_inches="tight")
        plt.close(fig)

    def table(self, df, stem):
        df.to_csv(os.path.join(self.outdir, "tables", "%s_%s.tsv" % (self.name, stem)), sep="\t", index=False)

    def close(self):
        self.pdf.close()
        with open(os.path.join(self.outdir, "figures.json"), "w") as fh:
            json.dump({"report": self.name, "figures": self.manifest}, fh, indent=1)
        return self.n
