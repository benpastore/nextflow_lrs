#!/usr/bin/env python3
"""
Read and alignment QC plots across samples, from a pipeline results directory.

Reads:
  00_qc/read_length/<sample>.read_length.stats.tsv       reads, bases, mean, median, N50
  00_qc/read_length/<sample>.read_length.counts.tsv.gz   exact length -> count (every read)
  00_qc/nanoplot_raw/<sample>*/NanoStats.txt             mean / median read quality
  03_prep/samtools_convert_bam_to_fastq/<sample>*.fastq.gz
        raw reads (after dorado trim, before HERRO): a sample of reads for
        per-read length vs quality (--reads per sample, read from the start
        of the file, so it over-represents the first flow cell / run)
  05_alignment/minimap2/<sample>*.minimap2.sorted.10pct.bam (or the full BAM)
        HERRO-corrected reads aligned with minimap2: a random subsample
        (--aln-frac of the file) for mapping rate, MAPQ, identity, clipping;
        samtools idxstats on the full BAM for per-chromosome depth
  (samtools must be on PATH for the alignment figures)

Figures (PNG each + one PDF; the numbers behind each in tables/):
  1  per sample: yield, estimated depth, N50, median length, mean quality
  2  N50 vs read quality, one point per sample
  3  read length distributions: share of bases in reads >= length, N50 marked
  4  per-read length vs quality (density), N50 marked, one panel per sample
  5  mapping: mapped / unmapped / supplementary, MAPQ classes
  6  alignment identity and aligned fraction of each read
  7  relative depth per chromosome (idxstats; sex chromosomes as a sanity check)

    plot_read_alignment_qc.py <results_dir> -o <results_dir>/summary_plots/qc
"""
import argparse
import gzip
import math
import os
import re
import shutil
import subprocess
from collections import Counter

import numpy as np
import pandas as pd

import _plotstyle as S
from _plotstyle import plt

TAG = "plot_read_alignment_qc"
GENOME = 3.1e9
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
MAPQ_BINS = [("MAPQ 0", 0, 0), ("MAPQ 1-19", 1, 19), ("MAPQ 20-59", 20, 59), ("MAPQ 60", 60, 255)]


def fmt_len(v):
    return "%.1f kb" % (v / 1e3) if v >= 1e3 else "%d bp" % v


# ------------------------------------------------------------------ reads

def read_length_stats(root):
    rows = []
    for p in S.find(root, "00_qc/read_length/*.read_length.stats.tsv"):
        d = pd.read_csv(p, sep="\t")
        rows.append(d)
    return pd.concat(rows, ignore_index=True) if rows else None


def nanostats(root):
    """{sample: {metric: value}} from NanoPlot's NanoStats.txt (tsv or text)."""
    out = {}
    for p in S.find(root, "00_qc/nanoplot_raw/**/NanoStats.txt"):
        s = S.sample_of(os.path.dirname(p))
        d = {}
        with open(p) as fh:
            for line in fh:
                x = re.split(r"\t|:\s+", line.strip(), maxsplit=1)
                if len(x) == 2:
                    try:
                        d[x[0].strip().lower().replace(" ", "_")] = float(x[1].replace(",", "").split()[0])
                    except ValueError:
                        pass
        out[s] = d
    return out


def length_counts(root):
    out = {}
    for p in S.find(root, "00_qc/read_length/*.read_length.counts.tsv.gz"):
        out[S.sample_of(p)] = pd.read_csv(p, sep="\t")
    return out


def sample_reads(path, n):
    """[(length, mean Q)] for the first n reads of a FASTQ (mean Q over error probabilities)."""
    out = []
    if path.endswith(".gz") and shutil.which("pigz"):
        proc = subprocess.Popen(["pigz", "-dc", path], stdout=subprocess.PIPE)
        fh = proc.stdout
    else:
        proc = None
        fh = gzip.open(path, "rb") if path.endswith(".gz") else open(path, "rb")
    lut = 10 ** (-(np.arange(128) - 33) / 10.0)
    try:
        for i, line in enumerate(fh):
            if i % 4 == 3:
                q = np.frombuffer(line.rstrip(b"\n"), dtype=np.uint8)
                if len(q) and q[0] != ord("*"):
                    out.append((len(q), -10 * math.log10(lut[q].mean())))
                else:
                    out.append((len(q), np.nan))
                if len(out) >= n:
                    break
    finally:
        fh.close()
        if proc is not None:
            proc.kill()
            proc.wait()
    return pd.DataFrame(out, columns=["length", "meanQ"])


# ------------------------------------------------------------------ alignment

def bam_for(root):
    """{sample: (sample_bam, full_bam)}: the 10% BAM for read sampling when there."""
    out = {}
    for p in S.find(root, "05_alignment/minimap2/*.minimap2.sorted.bam"):
        s = S.sample_of(p)
        ten = p.replace(".sorted.bam", ".sorted.10pct.bam")
        out[s] = (ten if os.path.exists(ten) else p, p)
    return out


def alignment_sample(bam, frac, threads):
    """Per-record stats from a random subsample of the BAM (secondary alignments dropped)."""
    seed = 42 + frac if frac < 1 else None
    cmd = ["samtools", "view", "-@", str(threads), "-F", "0x100"]
    if seed:
        cmd += ["-s", "%.6f" % seed]
    cmd.append(bam)
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, universal_newlines=True)
    rows = []
    for line in proc.stdout:
        x = line.split("\t", 11)
        flag, mapq, cig = int(x[1]), int(x[4]), x[5]
        if flag & 4:
            rows.append(("unmapped", 0, np.nan, np.nan))
            continue
        ops = Counter()
        for n, op in CIGAR.findall(cig):
            ops[op] += int(n)
        aligned_cols = ops["M"] + ops["="] + ops["X"] + ops["I"] + ops["D"]
        qlen = ops["M"] + ops["="] + ops["X"] + ops["I"] + ops["S"] + ops["H"]
        nm = re.search(r"\tNM:i:(\d+)", "\t" + x[11]) if len(x) > 11 else None
        ident = 1 - int(nm.group(1)) / aligned_cols if nm and aligned_cols else np.nan
        frac_al = (ops["M"] + ops["="] + ops["X"] + ops["I"]) / qlen if qlen else np.nan
        rows.append(("supplementary" if flag & 0x800 else "primary", mapq, ident, frac_al))
    if proc.wait() != 0:
        S.log(TAG, "samtools view failed on %s" % bam)
    return pd.DataFrame(rows, columns=["kind", "mapq", "identity", "aligned_frac"])


def idxstats(bam):
    out = subprocess.run(["samtools", "idxstats", bam], stdout=subprocess.PIPE, universal_newlines=True)
    rows = [l.split("\t") for l in out.stdout.strip().split("\n") if l and not l.startswith("*")]
    d = pd.DataFrame(rows, columns=["chrom", "length", "mapped", "unmapped"])
    for c in ("length", "mapped", "unmapped"):
        d[c] = d[c].astype(float)
    return d


# ------------------------------------------------------------------ figures

def fig_read_summary(R, F, st, ns):
    samples = F.sort(set(st["sample"]) if st is not None else set(ns))
    df = pd.DataFrame({"sample": samples})
    if st is not None:
        df = df.merge(st, on="sample", how="left")
    df["mean_qual"] = [ns.get(s, {}).get("mean_qual", np.nan) for s in samples]
    df["median_qual"] = [ns.get(s, {}).get("median_qual", np.nan) for s in samples]
    if "N50" not in df and ns:
        df["N50"] = [ns.get(s, {}).get("n50", np.nan) for s in samples]
        df["bases"] = [ns.get(s, {}).get("number_of_bases", np.nan) for s in samples]
        df["median"] = [ns.get(s, {}).get("median_read_length", np.nan) for s in samples]
    df["depth_x"] = df["bases"] / GENOME
    panels = [("bases", "yield (Gb)", 1e9, "{:.0f}"), ("depth_x", "estimated depth (x, %.1f Gb genome)" % (GENOME / 1e9), 1, "{:.0f}x"),
              ("N50", "read N50 (kb)", 1e3, "{:.1f}"), ("median", "median read length (kb)", 1e3, "{:.1f}"),
              ("mean_qual", "mean read quality (Q)", 1, "{:.1f}")]
    fig, axes = plt.subplots(1, len(panels), figsize=(4 * len(panels), 0.38 * len(df) + 2), sharey=True)
    y = np.arange(len(df))
    for ax, (col, lab, div, fmt) in zip(axes, panels):
        v = df[col] / div if col in df else pd.Series(np.nan, index=df.index)
        bars = ax.barh(y, v.fillna(0), color=[F.color(F.of(s)) for s in df["sample"]], height=0.62)
        S.bar_end_labels(ax, bars, fmt=fmt, horizontal=True)
        ax.set_title(lab, fontsize=9)
        ax.grid(axis="y", visible=False)
        ax.set_xlim(0, (v.max() if v.notna().any() else 1) * 1.25)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(df["sample"])
    axes[0].invert_yaxis()
    axes[-1].legend(handles=F.handles(F.present(samples)), loc="upper left", bbox_to_anchor=(1.02, 1.0))
    df.insert(1, "family", [F.label(F.of(s)) for s in df["sample"]])
    R.table(df, "read_summary")
    R.save(fig, "read_summary", "Reads per sample",
           "Raw reads after dorado trim, before HERRO. Depth = bases / genome size (before mapping).")
    return df


def fig_n50_vs_q(R, F, df):
    fig, ax = plt.subplots(figsize=(7.5, 5.5))
    d = df.dropna(subset=["N50", "mean_qual"])
    if not len(d):
        S.empty_note(ax, "needs read_length stats and NanoStats")
    else:
        size = 30 + 250 * (d["bases"] / d["bases"].max()) if "bases" in d else pd.Series(60, index=d.index)
        fams = d["sample"].map(F.of)
        for f in F.present(d["sample"]):
            k = fams == f
            ax.scatter(d.loc[k, "N50"] / 1e3, d.loc[k, "mean_qual"], s=size[k], color=F.color(f), edgecolor=S.SURFACE,
                       linewidth=2, zorder=3, label=F.label(f))
        lg = ax.legend(loc="best", markerscale=0.6)
        for _, r in d.iterrows():
            ax.annotate(r["sample"], (r["N50"] / 1e3, r["mean_qual"]), xytext=(6, 4), textcoords="offset points",
                        fontsize=8, color=S.INK)
        ax.set_xlabel("read N50 (kb)")
        ax.set_ylabel("mean read quality (Q)")
    ax.set_title("Read N50 vs quality (point size = yield)")
    R.save(fig, "n50_vs_quality", "Read length vs quality")


def fig_length_dist(R, F, counts, st):
    fig, axes = plt.subplots(1, 2, figsize=(15, 5))
    if not counts:
        for a in axes:
            S.empty_note(a, "no read_length counts tables")
        R.save(fig, "length_distribution", "Read length distributions")
        return
    cmap = F.sample_colors(counts)
    for s in F.sort(counts):
        col, ls = cmap[s]
        c = counts[s].sort_values("length")
        L, n = c["length"].values, c["n_reads"].values
        bases = L * n
        cum = 1 - (np.cumsum(bases) - bases) / bases.sum()        # share of bases in reads >= L
        axes[0].plot(L, cum * 100, color=col, linestyle=ls, linewidth=2, label="%s (%s)" % (s, F.label(F.of(s))))
        n50 = _n50(L, n)
        axes[0].scatter([n50], [np.interp(n50, L, cum * 100)], s=40, color=col, edgecolor=S.SURFACE,
                        linewidth=1.5, zorder=3)
        bins = np.logspace(np.log10(max(L.min(), 50)), np.log10(L.max() + 1), 80)
        h, _ = np.histogram(L, bins=bins, weights=bases)
        axes[1].step(bins[:-1], h / h.sum() * 100, where="post", color=col, linestyle=ls, linewidth=1.6, label=s)
    for ax in axes:
        ax.set_xscale("log")
        ax.set_xlabel("read length (bp)")
    axes[0].axhline(50, color=S.AXIS, linestyle="--", linewidth=1)
    axes[0].set_ylabel("% of bases in reads >= length")
    axes[0].set_title("Yield by read length (dot = N50)")
    axes[0].legend(fontsize=7)
    axes[1].set_ylabel("% of bases")
    axes[1].set_title("Base-weighted length distribution")
    R.save(fig, "length_distribution", "Read length distributions",
           "Every read (00_qc/read_length counts). The N50 is where each curve crosses 50%. "
           "Colour = family (shades and line styles tell its samples apart).")


def _n50(L, n):
    bases = L * n
    order = np.argsort(L)[::-1]
    cum = np.cumsum(bases[order])
    return L[order][np.searchsorted(cum, bases.sum() / 2)]


def fig_length_vs_q(R, F, reads, n50s):
    samples = F.sort(reads)
    if not samples:
        return
    ncol = min(4, len(samples))
    nrow = int(math.ceil(len(samples) / float(ncol)))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.2 * ncol, 3.6 * nrow), squeeze=False, sharex=True, sharey=True)
    from matplotlib.colors import LinearSegmentedColormap
    rows = []
    for ax, s in zip(axes.flat, samples):
        f = F.of(s)
        cmap = LinearSegmentedColormap.from_list("fam", [S.lighten(F.color(f), 0.92), F.color(f), S.INK])
        d = reads[s].dropna()
        d = d[d["length"] > 0]
        if not len(d):
            S.empty_note(ax, "%s: no qualities" % s)
            continue
        ax.hexbin(np.log10(d["length"]), d["meanQ"], gridsize=45, cmap=cmap, mincnt=1, linewidths=0)
        if s in n50s and not np.isnan(n50s[s]):
            ax.axvline(np.log10(n50s[s]), color=S.INK, linewidth=1.2, linestyle="--")
            ax.annotate("N50 %s" % fmt_len(n50s[s]), (np.log10(n50s[s]), ax.get_ylim()[1]), xytext=(3, -10),
                        textcoords="offset points", fontsize=7, color=S.INK2)
        ax.set_title("%s: %s (%s reads)" % (F.label(f), s, "{:,}".format(len(d))), fontsize=8)
        ax.grid(False)
        rows.append((s, len(d), d["length"].median(), d["meanQ"].median(), np.corrcoef(np.log10(d["length"]), d["meanQ"])[0, 1]))
    for ax in axes.flat[len(samples):]:
        ax.set_visible(False)
    for ax in axes[-1]:
        ax.set_xticks([2, 3, 4, 5])
        ax.set_xticklabels(["100 bp", "1 kb", "10 kb", "100 kb"])
        ax.set_xlabel("read length")
    for ax in axes[:, 0]:
        ax.set_ylabel("mean read quality (Q)")
    R.table(pd.DataFrame(rows, columns=["sample", "reads_sampled", "median_length", "median_meanQ",
                                        "corr_log10length_Q"]), "length_vs_quality")
    R.save(fig, "length_vs_quality", "Per-read length vs quality",
           "Sampled from the start of each raw FASTQ (not random). Darker = more reads; colour = family; dashed = N50.")


def fig_mapping(R, F, aln):
    rows = []
    for s in F.sort(aln):
        d = aln[s]
        n = len(d)
        prim = d[d["kind"] == "primary"]
        reads = n - (d["kind"] == "supplementary").sum()
        rec = {"sample": s, "records": n,
               "pct_mapped": 100 * len(prim) / reads if reads else np.nan,
               "pct_unmapped": 100 * (d["kind"] == "unmapped").sum() / reads if reads else np.nan,
               "supplementary_per_100_mapped": 100 * (d["kind"] == "supplementary").sum() / len(prim) if len(prim) else np.nan}
        for lab, lo, hi in MAPQ_BINS:
            rec[lab] = 100 * ((prim["mapq"] >= lo) & (prim["mapq"] <= hi)).mean() if len(prim) else np.nan
        rec["median_identity_pct"] = 100 * prim["identity"].median()
        rec["median_aligned_frac_pct"] = 100 * prim["aligned_frac"].median()
        rows.append(rec)
    df = pd.DataFrame(rows)
    fig, axes = plt.subplots(1, 3, figsize=(16, 0.4 * len(df) + 2.4), sharey=True,
                             gridspec_kw={"width_ratios": [1, 1.6, 1]})
    y = np.arange(len(df))
    ax = axes[0]
    fcol = [F.color(F.of(s)) for s in df["sample"]]
    bars = ax.barh(y, df["pct_mapped"], color=fcol, height=0.62)
    S.bar_end_labels(ax, bars, fmt="{:.1f}%", horizontal=True)
    ax.set_xlim(0, 112)
    ax.set_title("Reads mapped (%)", fontsize=9)
    ax = axes[1]
    left = np.zeros(len(df))
    # MAPQ class = shade of the family colour (lightest = MAPQ 0, darkest = MAPQ 60)
    from matplotlib.patches import Patch
    amounts = [0.75, 0.5, 0.25, 0.0]
    for k, (lab, _, _) in enumerate(MAPQ_BINS):
        cols = [S.lighten(c, amounts[k]) for c in fcol]
        ax.barh(y, df[lab], left=left, color=cols, height=0.62, edgecolor=S.SURFACE, linewidth=1)
        left += df[lab].values
    ax.set_xlim(0, 100)
    ax.set_title("MAPQ of primary alignments (%)", fontsize=9)
    ax.legend(handles=[Patch(facecolor=S.lighten(S.INK2, a), label=lab) for a, (lab, _, _) in zip(amounts, MAPQ_BINS)],
              ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.08 - 0.6 / max(len(df), 1)), fontsize=7,
              title="shade of the family colour", title_fontsize=7)
    ax = axes[2]
    bars = ax.barh(y, df["supplementary_per_100_mapped"], color=fcol, height=0.62)
    S.bar_end_labels(ax, bars, fmt="{:.1f}", horizontal=True)
    ax.set_xlim(0, max(df["supplementary_per_100_mapped"].max() * 1.3, 1))
    ax.set_title("Supplementary per 100 mapped reads", fontsize=9)
    for a in axes:
        a.grid(axis="y", visible=False)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(df["sample"])
    axes[0].invert_yaxis()
    axes[-1].legend(handles=F.handles(F.present(df["sample"])), loc="upper left", bbox_to_anchor=(1.02, 1.0))
    df.insert(1, "family", [F.label(F.of(s)) for s in df["sample"]])
    R.table(df, "mapping")
    R.save(fig, "mapping", "minimap2 mapping",
           "HERRO-corrected reads, random subsample of each BAM. Supplementary alignments = split reads "
           "(SVs, chimeras).")


def fig_identity(R, F, aln):
    samples = F.sort(aln)
    fig, axes = plt.subplots(1, 2, figsize=(15, 0.4 * len(samples) + 2.4), sharey=True)
    y = np.arange(len(samples))
    for ax, col, lab in ((axes[0], "identity", "alignment identity (%, 1 - NM / aligned columns)"),
                         (axes[1], "aligned_frac", "aligned fraction of the read (%, rest clipped)")):
        data = [100 * aln[s].loc[aln[s]["kind"] == "primary", col].dropna().values for s in samples]
        bp = ax.boxplot(data, vert=False, positions=y, widths=0.55, showfliers=False, patch_artist=True,
                        medianprops={"color": S.INK, "linewidth": 1.5},
                        boxprops={"facecolor": S.SEQ[0], "edgecolor": S.SEQ[3], "linewidth": 1},
                        whiskerprops={"color": S.SEQ[3]}, capprops={"color": S.SEQ[3]})
        for i, s in enumerate(samples):
            c = F.color(F.of(s))
            bp["boxes"][i].set_facecolor(S.lighten(c, 0.55))
            bp["boxes"][i].set_edgecolor(c)
            for part in ("whiskers", "caps"):
                for k in (2 * i, 2 * i + 1):
                    bp[part][k].set_color(c)
        for i, d in enumerate(data):
            if len(d):
                # median value right of the upper whisker, clear of the box
                xr = bp["whiskers"][2 * i + 1].get_xdata()[1]
                ax.annotate("median %.2f" % np.median(d), (xr, i), xytext=(4, 0), textcoords="offset points",
                            ha="left", va="center", fontsize=7, color=S.INK2)
        ax.set_xlabel(lab)
        ax.grid(axis="y", visible=False)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(samples)
    axes[0].invert_yaxis()
    axes[0].set_title("Identity to the reference")
    axes[1].legend(handles=F.handles(F.present(samples)), loc="upper left", bbox_to_anchor=(1.02, 1.0))
    axes[1].set_title("How much of each read aligns")
    R.save(fig, "identity", "Alignment quality",
           "Primary alignments. Identity includes real variants (~0.1%), so HERRO reads should sit near 99.5-99.9%.")


def fig_idxstats(R, F, idx):
    rows = []
    for s in F.sort(idx):
        d = idx[s]
        d = d[d["length"] > 0].copy()
        d["per_mb"] = d["mapped"] / (d["length"] / 1e6)
        auto = d[d["chrom"].isin(S.AUTOSOMES)]["per_mb"].median()
        d["rel"] = d["per_mb"] / auto if auto else np.nan
        for _, r in d.iterrows():
            rows.append((s, r["chrom"], r["rel"]))
    df = pd.DataFrame(rows, columns=["sample", "chrom", "relative_depth"])
    keep = [c for c in S.AUTOSOMES + ["chrX", "chrY", "chrM"] if c in set(df["chrom"])]
    t = df[df["chrom"].isin(keep)].pivot(index="sample", columns="chrom", values="relative_depth").reindex(columns=keep)
    t = t.reindex(F.sort(t.index))
    t_plot = t.drop(columns=[c for c in ("chrM",) if c in t.columns])
    fig, ax = plt.subplots(figsize=(15, 0.42 * len(t) + 1.8))
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("div", [S.SERIES[7], "#efefef", S.SEQ[3]])
    im = ax.imshow(t_plot.values, cmap=cmap, vmin=0, vmax=2, aspect="auto")
    for (i, j), v in np.ndenumerate(t_plot.values):
        if not np.isnan(v):
            ax.text(j, i, "%.2f" % v, ha="center", va="center", fontsize=6,
                    color="#ffffff" if abs(v - 1) > 0.6 else S.INK)
    ax.set_xticks(range(t_plot.shape[1]))
    ax.set_xticklabels([c.replace("chr", "") for c in t_plot.columns])
    ax.set_yticks(range(len(t_plot)))
    ax.set_yticklabels(t_plot.index)
    ax.grid(False)
    S.family_strip(ax, F, list(t_plot.index))
    ax.legend(handles=F.handles(F.present(t_plot.index)), loc="upper left", bbox_to_anchor=(0, -0.12),
              ncol=len(F.ids) + 1, fontsize=7)
    cb = fig.colorbar(im, ax=ax, fraction=0.02, pad=0.01)
    cb.set_label("reads per Mb / autosomal median")
    cb.outline.set_visible(False)
    R.table(t.reset_index(), "relative_depth_per_chrom")
    R.save(fig, "chrom_depth", "Relative depth per chromosome",
           "samtools idxstats on the full BAM (reads, not bases). Expect ~1 for autosomes; chrX ~0.5 and chrY > 0 "
           "in males, chrX ~1 and chrY ~0 in females. Square left of each row = family.")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results", help="pipeline results directory (--results)")
    ap.add_argument("-o", "--outdir", default=None, help="default: <results>/summary_plots/qc")
    ap.add_argument("--reads", type=int, default=100000, help="reads per sample for length vs quality (0 = skip)")
    ap.add_argument("--aln-frac", type=float, default=0.05,
                    help="fraction of the (10%%) BAM's records to sample for alignment stats")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--skip-alignment", action="store_true")
    ap.add_argument("--family-json", help="the pipeline's family JSON (default: families from 07_haplotypes)")
    args = ap.parse_args()

    res = args.results
    out = args.outdir or os.path.join(res, "summary_plots", "qc")
    S.setup()
    R = S.Report(out, "qc")
    F = S.load_families(res, args.family_json)

    st, ns, counts = read_length_stats(res), nanostats(res), length_counts(res)
    S.log(TAG, "read_length stats: %d samples, NanoStats: %d, length counts: %d" % (
        len(st) if st is not None else 0, len(ns), len(counts)))
    if st is not None or ns:
        df = fig_read_summary(R, F, st, ns)
        fig_n50_vs_q(R, F, df)
        n50s = dict(zip(df["sample"], df["N50"])) if "N50" in df else {}
    else:
        n50s = {}
    fig_length_dist(R, F, counts, st)

    if args.reads:
        fq = {}
        for p in S.find(res, "03_prep/samtools_convert_bam_to_fastq/*.fastq.gz"):
            fq.setdefault(S.sample_of(p), p)
        reads = {}
        for s, p in sorted(fq.items()):
            reads[s] = sample_reads(p, args.reads)
            S.log(TAG, "sampled %d reads from %s" % (len(reads[s]), os.path.basename(p)))
        fig_length_vs_q(R, F, reads, n50s)

    if not args.skip_alignment:
        if not shutil.which("samtools"):
            S.log(TAG, "samtools not on PATH -- skipping alignment figures")
        else:
            bams = bam_for(res)
            aln, idx = {}, {}
            for s, (sb, full) in sorted(bams.items()):
                frac = args.aln_frac
                aln[s] = alignment_sample(sb, frac, args.threads)
                idx[s] = idxstats(full)
                S.log(TAG, "%s: %d alignment records sampled from %s" % (s, len(aln[s]), os.path.basename(sb)))
            if aln:
                fig_mapping(R, F, aln)
                fig_identity(R, F, aln)
                fig_idxstats(R, F, idx)
            else:
                S.log(TAG, "no 05_alignment/minimap2/*.minimap2.sorted.bam")
    n = R.close()
    S.log(TAG, "%d figures -> %s (qc.pdf, png/, tables/)" % (n, out))


if __name__ == "__main__":
    main()
