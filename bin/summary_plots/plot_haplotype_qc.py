#!/usr/bin/env python3
"""
Quality and reliability plots for the family haplotypes, from
<results>/07_haplotypes (transmission HMM + sibling sharing).

Reads:
  07_haplotypes/transmission/<family>.transmission_summary.tsv
  07_haplotypes/transmission/<family>.transmission_segments.tsv
  07_haplotypes/transmission/<child>.origin.tsv.gz
  07_haplotypes/sharing/cohort.sib_ibd_summary.tsv
  07_haplotypes/sharing/cohort.discordant_linkage.tsv

Figures (PNG each + one PDF; the numbers behind each in tables/):
  1  crossovers per child and parent (autosomes) against the expected range,
     genotype mismatch rate, phase blocks
  2  switches per chromosome (heatmap)
  3  transmission segment lengths and informative sites per segment
  4  switches shared between siblings (same parent, within --shared-window):
     a crossover belongs to one child, so a switch every sib has at the same
     place points to a phasing error in the parent
  5  one painting per family: which paternal / maternal haplotype each child
     inherited along every autosome
  6  parent of origin per child: how every ALT site got its label, and the
     fraction that carries a parental haplotype label
  7  sibling IBD0 / IBD1 / IBD2 fractions against the 25 / 50 / 25 % expected
     for full sibs, and the discordant-sib linkage scan

Expected crossovers per meiosis (autosomes; Halldorsson et al. 2019, deCODE):
about 26 paternal and 42 maternal, with wide spread between people
(the shaded bands use 15-40 paternal and 25-65 maternal).

    plot_haplotype_qc.py <results_dir> -o <results_dir>/summary_plots/haplotypes
"""
import argparse
import os
from collections import defaultdict

import numpy as np
import pandas as pd

import _plotstyle as S
from _plotstyle import plt

TAG = "plot_haplotype_qc"
EXPECTED = {"father": (15, 40, 26), "mother": (25, 65, 42)}   # band low, high, mean
ROLE_COLOR = {"father": S.SERIES[0], "mother": S.SERIES[1]}
HAP_COLOR = {1: S.SERIES[0], 2: S.SERIES[1]}
ORIGIN_ORDER = [("paternal", "mendelian"), ("maternal", "mendelian"),
                ("paternal", "mendelian_one_parent"), ("maternal", "mendelian_one_parent"),
                ("paternal", "transmission"), ("maternal", "transmission"),
                ("both", "homozygous"), ("unknown", "conflict"), ("unknown", "de novo"), ("unknown", "")]


def read(paths, **kw):
    dfs = [pd.read_csv(p, sep="\t", **kw) for p in paths if os.path.getsize(p) > 0]
    dfs = [d for d in dfs if len(d)]
    return pd.concat(dfs, ignore_index=True) if dfs else None


def autosomal(df):
    return df[df["chrom"].isin(S.AUTOSOMES)]


def fig_crossovers(R, summ):
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.8), gridspec_kw={"width_ratios": [1.4, 1, 1]})
    a = autosomal(summ)
    g = a.groupby(["child", "parent_role"]).agg(
        switches=("n_within_block_switches", "sum"), blocks=("n_phase_blocks", "sum"),
        informative=("n_informative", "sum"), mismatch=("n_mismatch", "sum")).reset_index()
    g["mismatch_pct"] = 100 * g["mismatch"] / g["informative"].replace(0, np.nan)
    children = sorted(g["child"].unique())
    x = np.arange(len(children))
    ax = axes[0]
    for k, (role, dx) in enumerate((("father", -0.2), ("mother", 0.2))):
        lo, hi, mean = EXPECTED[role]
        for i in x:
            ax.fill_between([i + dx - 0.19, i + dx + 0.19], lo, hi, color=ROLE_COLOR[role], alpha=0.12, linewidth=0)
        v = g[g["parent_role"] == role].set_index("child").reindex(children)["switches"].fillna(0)
        bars = ax.bar(x + dx, v.values, width=0.36, color=ROLE_COLOR[role],
                      label="%s (expected ~%d)" % ("paternal" if role == "father" else "maternal", mean))
        S.bar_end_labels(ax, bars)
    ax.set_xticks(x)
    ax.set_xticklabels(children, rotation=20, ha="right")
    ax.set_ylabel("switches within phase blocks (autosomes)")
    if g["switches"].max() > 200:
        ax.set_yscale("log")
    ax.set_title("Crossovers per child and parent")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, fontsize=7)

    ax = axes[1]
    for role, dx in (("father", -0.2), ("mother", 0.2)):
        v = g[g["parent_role"] == role].set_index("child").reindex(children)["mismatch_pct"]
        bars = ax.bar(x + dx, v.values, width=0.36, color=ROLE_COLOR[role],
                      label="paternal" if role == "father" else "maternal")
        S.bar_end_labels(ax, bars, fmt="{:.1f}%")
    ax.set_xticks(x)
    ax.set_xticklabels(children, rotation=20, ha="right")
    ax.set_ylabel("informative sites disagreeing with the path (%)")
    ax.set_title("Genotype mismatch rate")
    ax.set_ylim(0, ax.get_ylim()[1] * 1.15)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, fontsize=7)

    ax = axes[2]
    for role, dx in (("father", -0.2), ("mother", 0.2)):
        v = g[g["parent_role"] == role].set_index("child").reindex(children)["blocks"]
        bars = ax.bar(x + dx, v.values, width=0.36, color=ROLE_COLOR[role],
                      label="father" if role == "father" else "mother")
        S.bar_end_labels(ax, bars)
    ax.set_xticks(x)
    ax.set_xticklabels(children, rotation=20, ha="right")
    ax.set_ylabel("parent phase blocks with sites (autosomes)")
    ax.set_title("Parent phase blocks")
    ax.set_ylim(0, ax.get_ylim()[1] * 1.15)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, fontsize=7)
    R.table(g, "crossovers")
    R.save(fig, "crossovers", "Transmission HMM: crossovers and consistency",
           "Shaded = typical range per meiosis (paternal 15-40, maternal 25-65; deCODE means ~26 / ~42). "
           "Far above it = genotype or parental phasing errors, not crossovers. Mismatch should be near the HMM error rate.")


def fig_switch_heatmap(R, summ):
    a = autosomal(summ).copy()
    a["track"] = a["child"] + " / " + a["parent_role"].map({"father": "paternal", "mother": "maternal"})
    t = a.pivot_table(index="track", columns="chrom", values="n_within_block_switches", aggfunc="sum")
    t = t.reindex(columns=[c for c in S.AUTOSOMES if c in t.columns])
    fig, ax = plt.subplots(figsize=(15, 0.42 * len(t) + 1.8))
    from matplotlib.colors import LinearSegmentedColormap, LogNorm
    cmap = LinearSegmentedColormap.from_list("seq", ["#f3f8fe"] + S.SEQ)
    vals = t.values.astype(float)
    im = ax.imshow(vals + 1, cmap=cmap, aspect="auto", norm=LogNorm(vmin=1, vmax=max(np.nanmax(vals) + 1, 10)))
    for (i, j), v in np.ndenumerate(vals):
        if not np.isnan(v):
            ax.text(j, i, "%d" % v, ha="center", va="center", fontsize=7,
                    color="#ffffff" if v + 1 > np.sqrt(np.nanmax(vals) + 1) * 3 else S.INK)
    ax.set_xticks(range(t.shape[1]))
    ax.set_xticklabels([c.replace("chr", "") for c in t.columns])
    ax.set_yticks(range(len(t)))
    ax.set_yticklabels(t.index)
    ax.set_xlabel("chromosome")
    ax.grid(False)
    ax.grid(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.02, pad=0.01)
    vmax = max(np.nanmax(vals) + 1, 10)
    ticks = [t for t in (1, 2, 3, 5, 11, 21, 51, 101, 201, 501, 1001, 2001, 5001) if t <= vmax]
    cb.set_ticks(ticks)
    cb.set_ticklabels([str(t - 1) for t in ticks])
    cb.ax.minorticks_off()
    cb.set_label("switches (log scale)")
    cb.outline.set_visible(False)
    R.table(t.reset_index(), "switches_per_chrom")
    R.save(fig, "switches_per_chromosome", "Switches per chromosome",
           "Expect 0-4 per chromosome per parent. A chromosome far above the rest points to a local "
           "problem (phasing, mapping, a structural rearrangement).")


def fig_segments(R, seg):
    """One row per family (shared axes, so families compare directly):
    segment length distribution, and support vs disagreement per segment."""
    s = autosomal(seg).copy()
    s["length"] = (s["end"] - s["start"]).clip(lower=1)
    s["mm_pct"] = 100 * s["n_mismatch"] / s["n_informative"].replace(0, np.nan)
    fams = sorted(s["family"].unique())
    fig, axes = plt.subplots(len(fams), 2, figsize=(14, 3.8 * len(fams)), squeeze=False,
                             sharex="col", sharey="col")
    fig.subplots_adjust(hspace=0.45)
    lo = max(s["length"].min() * 0.8, 1e3) if len(s) else 1e3
    bins = np.logspace(np.log10(lo), np.log10(max(s["length"].max(), lo * 10) + 1), 50)
    for i, fam in enumerate(fams):
        f = s[s["family"] == fam]
        kids = ", ".join(sorted(f["child"].unique()))
        ax = axes[i, 0]
        for role in ("father", "mother"):
            v = f.loc[f["parent_role"] == role, "length"]
            ax.hist(v, bins=bins, histtype="step", linewidth=2, color=ROLE_COLOR[role],
                    label="%s (n=%d, median %.1f Mb)" % ("paternal" if role == "father" else "maternal",
                                                         len(v), v.median() / 1e6 if len(v) else 0))
        ax.axvline(1e6, color=S.AXIS, linestyle="--", linewidth=1)
        ax.set_xscale("log")
        ax.set_ylabel("segments")
        ax.set_title("%s: segment lengths (%s)" % (fam, kids))
        ax.legend(fontsize=7)

        ax = axes[i, 1]
        for role in ("father", "mother"):
            ff = f[f["parent_role"] == role]
            ax.scatter(ff["n_informative"], ff["mm_pct"], s=10, alpha=0.5, color=ROLE_COLOR[role],
                       edgecolor="none", label="paternal" if role == "father" else "maternal")
        ax.set_xscale("log")
        ax.set_ylabel("mismatching sites (%)")
        ax.set_title("%s: support vs disagreement" % fam)
        ax.legend(fontsize=7)
    axes[-1, 0].set_xlabel("segment length (bp; dashed = 1 Mb)")
    axes[-1, 1].set_xlabel("informative sites in the segment")
    for ax in axes[:, 0]:
        ax.xaxis.set_tick_params(labelbottom=True)
    for ax in axes[:, 1]:
        ax.xaxis.set_tick_params(labelbottom=True)
    R.table(s.groupby(["family", "child", "parent_role"])["length"].describe().reset_index(), "segment_lengths")
    R.save(fig, "segments", "Transmission segments by family",
           "Real inherited segments are mostly tens of Mb. Many short, weakly supported segments = noise. "
           "Axes are shared between families.")


def switch_positions(seg):
    """{(family, parent_role, chrom): {child: [positions]}} -- switches inside a phase block."""
    out = defaultdict(lambda: defaultdict(list))
    for (fam, child, role, chrom, ps), g in seg.groupby(["family", "child", "parent_role", "chrom", "ps"]):
        g = g.sort_values("start")
        e, s = g["end"].values[:-1], g["start"].values[1:]
        out[(fam, role, chrom)][child] += list((e + s) // 2)
    return out


def fig_shared_switches(R, seg, window):
    sw = switch_positions(autosomal(seg))
    rows = []
    for (fam, role, chrom), kids in sw.items():
        if len(kids) < 2:
            continue
        for c, pos in kids.items():
            others = np.sort(np.concatenate([np.array(p) for k, p in kids.items() if k != c] or [np.array([])]))
            for p in pos:
                i = np.searchsorted(others, p)
                near = any(abs(others[j] - p) <= window for j in (i - 1, i) if 0 <= j < len(others))
                rows.append((fam, c, role, chrom, p, near))
    df = pd.DataFrame(rows, columns=["family", "child", "parent_role", "chrom", "pos", "shared_with_sib"])
    fig, ax = plt.subplots(figsize=(10, 4.5))
    if not len(df):
        S.empty_note(ax, "needs a family with >= 2 children")
    else:
        g = df.groupby(["child", "parent_role"])["shared_with_sib"].agg(["sum", "count"]).reset_index()
        g["pct"] = 100 * g["sum"] / g["count"]
        children = sorted(g["child"].unique())
        x = np.arange(len(children))
        for role, dx in (("father", -0.2), ("mother", 0.2)):
            v = g[g["parent_role"] == role].set_index("child").reindex(children)
            bars = ax.bar(x + dx, v["pct"].values, width=0.36, color=ROLE_COLOR[role],
                          label="paternal" if role == "father" else "maternal")
            for b, n, k in zip(bars, v["count"].fillna(0), v["sum"].fillna(0)):
                ax.annotate("%d/%d" % (k, n), (b.get_x() + b.get_width() / 2, b.get_height()), xytext=(0, 2),
                            textcoords="offset points", ha="center", fontsize=7, color=S.INK2)
        ax.set_xticks(x)
        ax.set_xticklabels(children)
        ax.set_ylabel("% of switches with a sib switch nearby")
        ax.set_ylim(0, 105)
        ax.legend()
        R.table(df, "switch_positions")
    ax.set_title("Switches shared between siblings (within %g Mb)" % (window / 1e6))
    R.save(fig, "shared_switches", "Parental phasing errors",
           "Independent crossovers rarely coincide between sibs. A high share means the switches come from the "
           "parent's phasing, not from meiosis.")


def fig_paintings(R, seg, lengths):
    s = autosomal(seg)
    for fam, f in s.groupby("family"):
        kids = sorted(f["child"].unique())
        tracks = [(k, r) for k in kids for r in ("father", "mother")]
        chroms = [c for c in S.AUTOSOMES if c in set(f["chrom"])]
        L = lengths or f.groupby("chrom")["end"].max().to_dict()
        fig, ax = plt.subplots(figsize=(13, 0.22 * len(chroms) * len(tracks) + 1.6))
        h = 0.8 / len(tracks)
        for i, c in enumerate(chroms):
            ax.barh(i, L.get(c, 0), height=0.86, color="#f7f7f7", edgecolor="none")
            for j, (k, r) in enumerate(tracks):
                y = i - 0.4 + h * (j + 0.5)
                ss = f[(f["chrom"] == c) & (f["child"] == k) & (f["parent_role"] == r)]
                for hp in (1, 2):
                    t = ss[ss["hap"] == hp]
                    ax.barh(np.full(len(t), y), t["end"] - t["start"], left=t["start"], height=h * 0.85,
                            color=HAP_COLOR[hp], alpha=1.0 if r == "father" else 0.55, edgecolor="none")
        ax.set_yticks(range(len(chroms)))
        ax.set_yticklabels(chroms)
        ax.set_ylim(len(chroms) - 0.5, -0.5)
        ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: "%d Mb" % (v / 1e6)))
        ax.grid(axis="y", visible=False)
        for hp in (1, 2):
            ax.barh([-9], [0], color=HAP_COLOR[hp], label="parent haplotype %d" % hp)
        ax.legend(loc="lower right")
        order = ", ".join("%s %s" % (k, "pat" if r == "father" else "mat") for k, r in tracks)
        R.save(fig, "painting_%s" % fam, "%s: inherited parental haplotypes" % fam,
               "Tracks per chromosome, top to bottom: %s (maternal tracks lighter). Haplotype 1/2 labels are only "
               "comparable within one parent phase block; colour changes inside a chromosome are crossovers." % order)


def fig_origin(R, origin_files):
    rows = []
    for p in origin_files:
        child = os.path.basename(p).replace(".origin.tsv.gz", "")
        d = pd.read_csv(p, sep="\t", dtype=str, usecols=["origin", "origin_source", "de_novo", "father_hap", "mother_hap"])
        src = d["origin_source"].fillna("")
        src = src.where(~((d["de_novo"] == "1") & (d["origin"] == "unknown")), "de novo")
        c = pd.Series(list(zip(d["origin"], src))).value_counts()
        n = len(d)
        rec = {"child": child, "n_sites": n,
               "pct_father_hap": 100 * (d["father_hap"] != ".").mean(),
               "pct_mother_hap": 100 * (d["mother_hap"] != ".").mean()}
        for k, v in c.items():
            rec["%s/%s" % k] = 100 * v / n
        rows.append(rec)
        S.log(TAG, "origin %s: %d sites" % (child, n))
    df = pd.DataFrame(rows).fillna(0)
    fig, axes = plt.subplots(1, 2, figsize=(15, 0.5 * len(df) + 2.5), gridspec_kw={"width_ratios": [2, 1]})
    ax = axes[0]
    keys = ["%s/%s" % k for k in ORIGIN_ORDER if "%s/%s" % k in df.columns]
    keys += [c for c in df.columns if "/" in c and c not in keys]
    colors = {"paternal/mendelian": S.SEQ[4], "paternal/mendelian_one_parent": S.SEQ[2], "paternal/transmission": S.SEQ[0],
              "maternal/mendelian": "#a8400f", "maternal/mendelian_one_parent": S.SERIES[1], "maternal/transmission": "#f9b48f",
              "both/homozygous": S.SERIES[2], "unknown/conflict": S.SERIES[7], "unknown/de novo": S.SERIES[6]}
    left = np.zeros(len(df))
    for k in keys:
        ax.barh(range(len(df)), df[k], left=left, color=colors.get(k, S.NEUTRAL), height=0.6,
                label=k.replace("/", ": ").rstrip(": "), edgecolor=S.SURFACE, linewidth=1)
        left += df[k].values
    ax.set_yticks(range(len(df)))
    ax.set_yticklabels(["%s (%.1fM)" % (c, n / 1e6) for c, n in zip(df["child"], df["n_sites"])])
    ax.set_xlim(0, 100)
    ax.set_xlabel("% of the child's ALT sites")
    ax.set_title("How each site's parent of origin was assigned")
    ax.legend(ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.18), fontsize=7)
    ax.grid(axis="y", visible=False)

    ax = axes[1]
    y = np.arange(len(df))
    b1 = ax.barh(y - 0.2, df["pct_father_hap"], height=0.38, color=ROLE_COLOR["father"], label="paternal haplotype")
    b2 = ax.barh(y + 0.2, df["pct_mother_hap"], height=0.38, color=ROLE_COLOR["mother"], label="maternal haplotype")
    S.bar_end_labels(ax, list(b1) + list(b2), fmt="{:.0f}%", horizontal=True)
    ax.set_yticks(y)
    ax.set_yticklabels(df["child"])
    ax.set_xlim(0, 110)
    ax.set_xlabel("% of ALT sites")
    ax.set_title("Sites with a parental haplotype label")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=2, fontsize=7)
    ax.grid(axis="y", visible=False)
    R.table(df, "origin_sources")
    R.save(fig, "origin", "Parent of origin per child",
           "mendelian = the parents' genotypes decide it; transmission = from the HMM segments; "
           "unknown with no source = both parents het or uncalled.")


def fig_sharing(R, summ, link):
    fig, axes = plt.subplots(1, 2, figsize=(16, 4.8), gridspec_kw={"width_ratios": [1, 1.8]})
    ax = axes[0]
    if summ is None:
        S.empty_note(ax, "no cohort.sib_ibd_summary.tsv")
    else:
        lab = list(summ["mild"] + " vs " + summ["severe"]) + ["expected (full sibs)"]
        vals = np.vstack([summ[["frac_IBD0", "frac_IBD1", "frac_IBD2"]].astype(float).values * 100, [[25, 50, 25]]])
        left = np.zeros(len(lab))
        for k, st in enumerate(("IBD0", "IBD1", "IBD2")):
            bars = ax.barh(range(len(lab)), vals[:, k], left=left, height=0.6, color=S.IBD_COLORS[st],
                           label=S.IBD_LABEL[st], edgecolor=S.SURFACE, linewidth=1)
            for b, v, l0 in zip(bars, vals[:, k], left):
                if v >= 6:
                    ax.text(l0 + v / 2, b.get_y() + b.get_height() / 2, "%.0f%%" % v, ha="center", va="center",
                            fontsize=7, color="#ffffff" if st != "IBD0" else S.INK)
            left += vals[:, k]
        ax.set_yticks(range(len(lab)))
        ax.set_yticklabels(lab)
        ax.set_xlim(0, 100)
        ax.set_xlabel("% of the genome with both parents' sharing known")
        ax.set_title("Sibling IBD")
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=3, fontsize=7)
        ax.grid(axis="y", visible=False)
        R.table(summ, "sib_ibd_summary")

    ax = axes[1]
    if link is None:
        S.empty_note(ax, "no cohort.discordant_linkage.tsv")
    else:
        l = link[link["chrom"].isin(S.AUTOSOMES)].copy()
        l["p"] = pd.to_numeric(l["p_total"], errors="coerce")
        l["n"] = pd.to_numeric(l["n_pairs_total"], errors="coerce")
        off, ticks, x = 0, [], []
        for i, c in enumerate([c for c in S.AUTOSOMES if c in set(l["chrom"])]):
            sub = l[l["chrom"] == c]
            mid = (sub["start"] + sub["end"]) / 2 + off
            ax.scatter(mid, -np.log10(sub["p"]), s=6, color=S.SEQ[1] if i % 2 == 0 else S.SEQ[4], edgecolor="none")
            ticks.append((off + sub["end"].max() / 2, c.replace("chr", "")))
            off += sub["end"].max()
        nmax = int(l["n"].max()) if len(l) else 0
        if nmax:
            ax.axhline(-np.log10(0.5 ** nmax), color=S.AXIS, linestyle="--", linewidth=1)
            ax.annotate("best possible with %d pair-parent checks (p=%.3g)" % (nmax, 0.5 ** nmax),
                        (0, -np.log10(0.5 ** nmax)), xytext=(2, 3), textcoords="offset points", fontsize=7, color=S.INK2)
        ax.set_xticks([t[0] for t in ticks])
        ax.set_xticklabels([t[1] for t in ticks], fontsize=7)
        ax.set_xlabel("chromosome")
        ax.set_ylabel("-log10 p (discordant sibs share less)")
        ax.set_title("Discordant-sib linkage scan")
        ax.grid(axis="x", visible=False)
    R.save(fig, "sharing", "Sibling sharing",
           "Full sibs average 25% IBD0 / 50% IBD1 / 25% IBD2 (varies by a few % between pairs). Far off = noisy segments.")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results", help="pipeline results directory (--results)")
    ap.add_argument("-o", "--outdir", default=None, help="default: <results>/summary_plots/haplotypes")
    ap.add_argument("--fai", help="reference .fai, for chromosome lengths in the paintings")
    ap.add_argument("--shared-window", type=float, default=1e6, help="bp; sib switches this close count as shared")
    ap.add_argument("--skip-origin", action="store_true", help="skip reading the (large) <child>.origin.tsv.gz files")
    args = ap.parse_args()

    H = os.path.join(args.results, "07_haplotypes")
    out = args.outdir or os.path.join(args.results, "summary_plots", "haplotypes")
    S.setup()
    sum_files = S.find(H, "transmission/*.transmission_summary.tsv")
    seg_files = S.find(H, "transmission/*.transmission_segments.tsv")
    if not sum_files:
        raise SystemExit("[%s] no transmission_summary.tsv under %s/transmission" % (TAG, H))
    summ = read(sum_files)
    segs = []
    for p in seg_files:
        d = read([p])
        if d is not None:
            d["family"] = os.path.basename(p).replace(".transmission_segments.tsv", "")
            segs.append(d)
    seg = pd.concat(segs, ignore_index=True) if segs else None
    lengths = None
    if args.fai:
        with open(args.fai) as fh:
            lengths = {l.split("\t")[0]: int(l.split("\t")[1]) for l in fh}

    R = S.Report(out, "haplotypes")
    fig_crossovers(R, summ)
    fig_switch_heatmap(R, summ)
    if seg is not None:
        fig_segments(R, seg)
        fig_shared_switches(R, seg, args.shared_window)
        fig_paintings(R, seg, lengths)
    if not args.skip_origin:
        of = S.find(H, "transmission/*.origin.tsv.gz")
        if of:
            fig_origin(R, of)
    shp = os.path.join(H, "sharing", "cohort.sib_ibd_summary.tsv")
    lkp = os.path.join(H, "sharing", "cohort.discordant_linkage.tsv")
    fig_sharing(R, read([shp]) if os.path.exists(shp) else None, read([lkp]) if os.path.exists(lkp) else None)
    n = R.close()
    S.log(TAG, "%d figures -> %s (haplotypes.pdf, png/, tables/)" % (n, out))


if __name__ == "__main__":
    main()
