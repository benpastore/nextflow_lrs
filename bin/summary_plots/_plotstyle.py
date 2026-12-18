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

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                       # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
import matplotlib.patches                             # noqa: E402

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


def lighten(hex_color, amount=0.55):
    """Blend a colour toward white (amount 0 = unchanged, 1 = white)."""
    h = hex_color.lstrip("#")
    rgb = [int(h[i:i + 2], 16) for i in (0, 2, 4)]
    return "#%02x%02x%02x" % tuple(int(c + (255 - c) * amount) for c in rgb)


def shades(hex_color, n):
    """n shades of one hue, the hue itself first, lighter after."""
    if n <= 1:
        return [hex_color]
    return [lighten(hex_color, 0.62 * i / (n - 1)) for i in range(n)]


LINESTYLES = ["-", "--", ":", "-."]
UNASSIGNED = "(no family)"


class Families:
    """Sample -> family, with one fixed colour per family.

    Every figure keeps families apart: when families share an axis, each has
    its own colour (paternal = the family colour, maternal = a lighter, hatched
    shade of it); when colour already encodes something else, the figure gets
    one panel per family instead."""

    def __init__(self, members):
        # members: {family_id: [samples]} (parents first when known)
        self.members = {f: list(dict.fromkeys(s)) for f, s in members.items() if s}
        self._of = {}
        for f, ss in self.members.items():
            for s in ss:
                self._of.setdefault(s, f)
        self._labels = {f: self._make_label(f) for f in self.members}
        self.ids = sorted(self.members, key=lambda f: self._labels[f])
        self._colors = {f: (SERIES[i] if i < len(SERIES) else NEUTRAL) for i, f in enumerate(self.ids)}

    def _make_label(self, f):
        toks = {s.split("_")[0] for s in self.members[f]}
        if len(toks) == 1:
            tok = toks.pop()
            others = [s for g, ss in self.members.items() if g != f for s in ss]
            if tok and not any(o.split("_")[0] == tok for o in others):
                return "family %s" % tok
        return f

    def of(self, sample):
        """Family of a sample; unknown samples go by the text before the first
        '_' when that names exactly one family (A_mild113 -> family A)."""
        if sample in self._of:
            return self._of[sample]
        tok = str(sample).split("_")[0]
        hits = [f for f in self.ids if self._labels[f] == "family %s" % tok]
        return hits[0] if len(hits) == 1 else UNASSIGNED

    def label(self, f):
        return self._labels.get(f, f)

    def color(self, f):
        return self._colors.get(f, NEUTRAL)

    def light(self, f):
        return lighten(self.color(f), 0.55)

    def index(self, f):
        return self.ids.index(f) if f in self.ids else len(self.ids)

    def present(self, samples):
        """Families of these samples, in the fixed family order."""
        fs = {self.of(s) for s in samples}
        return [f for f in self.ids if f in fs] + ([UNASSIGNED] if UNASSIGNED in fs else [])

    def sort(self, samples):
        return sorted(dict.fromkeys(samples), key=lambda s: (self.index(self.of(s)), s))

    def sample_colors(self, samples):
        """{sample: (colour, linestyle)}: the family hue in shades, plus a
        line style, so samples of one family stay distinguishable."""
        out = {}
        for f in self.present(samples):
            ss = [s for s in self.sort(samples) if self.of(s) == f]
            for i, (s, c) in enumerate(zip(ss, shades(self.color(f), len(ss)))):
                out[s] = (c, LINESTYLES[i % len(LINESTYLES)])
        return out

    def handles(self, fams):
        from matplotlib.patches import Patch
        return [Patch(facecolor=self.color(f), label=self.label(f)) for f in fams]


def load_families(results, family_json=None):
    """Families from (in order) the pipeline's family JSON, the transmission
    tables (07_haplotypes/transmission/<father>_<mother>.*) and the cohort
    tables with a family column. Family ID = <father>_<mother>, as in the pipeline."""
    members = {}

    def add(f, *samples):
        members.setdefault(f, [])
        for s in samples:
            if isinstance(s, str) and s and s != "." and s not in members[f]:
                members[f].append(s)

    if family_json and os.path.exists(family_json):
        with open(family_json) as fh:
            js = json.load(fh)
        for child, p in js.items():
            if isinstance(p, dict) and p.get("father") and p.get("mother"):
                add("%s_%s" % (p["father"], p["mother"]), str(p["father"]), str(p["mother"]), str(child))
    for p in find(results, "07_haplotypes/transmission/*.transmission_summary.tsv"):
        f = os.path.basename(p).replace(".transmission_summary.tsv", "")
        try:
            with open(p) as fh:
                head = fh.readline().rstrip("\n").split("\t")
                ci, pi = head.index("child"), head.index("parent")
                for line in fh:
                    x = line.rstrip("\n").split("\t")
                    add(f, x[pi], x[ci])
        except (ValueError, IndexError):
            pass
    for rel in ("07_haplotypes/sharing/cohort.sib_ibd_summary.tsv",
                "10_modifier_analysis/variants/cohort.passing_genes.tsv"):
        p = os.path.join(results, rel)
        if not os.path.exists(p):
            continue
        with open(p) as fh:
            head = fh.readline().rstrip("\n").split("\t")
            if not {"family", "mild", "severe"} <= set(head):
                continue
            fi, mi, si = head.index("family"), head.index("mild"), head.index("severe")
            for line in fh:
                x = line.rstrip("\n").split("\t")
                if len(x) > max(fi, mi, si):
                    add(x[fi], x[mi], x[si])
    return Families(members)


HATCH = "////"


def grouped_bars(ax, cats, series, horizontal=False, labels=True, fmt="{:,.0f}", width=0.8):
    """One bar per series in each category. series: [(label, values, colour, hatch)]
    (hatch None or HATCH). Returns the bar containers."""
    n = max(len(series), 1)
    w = width / n
    x = np.arange(len(cats))
    out = []
    for i, (lab, vals, col, hatch) in enumerate(series):
        off = x - width / 2 + w * (i + 0.5)
        kw = dict(color=col, hatch=hatch, edgecolor=SURFACE, linewidth=0.6, label=lab)
        bars = ax.barh(off, vals, height=w * 0.92, **kw) if horizontal else ax.bar(off, vals, width=w * 0.92, **kw)
        if labels:
            bar_end_labels(ax, bars, fmt=fmt, horizontal=horizontal)
        out.append(bars)
    if horizontal:
        ax.set_yticks(x)
        ax.set_yticklabels(cats)
        ax.grid(axis="y", visible=False)
    else:
        ax.set_xticks(x)
        ax.set_xticklabels(cats)
    return out


def role_handles(paternal="paternal", maternal="maternal"):
    """Legend entries for the paternal (solid) / maternal (light, hatched) encoding."""
    from matplotlib.patches import Patch
    return [Patch(facecolor=INK2, edgecolor=SURFACE, label=paternal),
            Patch(facecolor=lighten(INK2, 0.55), hatch=HATCH, edgecolor=SURFACE, label=maternal)]


def family_strip(ax, fam, rows):
    """Colour square left of each heatmap row: which family the row belongs to."""
    for i, s in enumerate(rows):
        ax.add_patch(matplotlib.patches.Rectangle((-0.5 - 0.45, i - 0.4), 0.32, 0.8, color=fam.color(fam.of(s)),
                                                  clip_on=False, transform=ax.transData))
    ax.tick_params(axis="y", pad=14)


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
