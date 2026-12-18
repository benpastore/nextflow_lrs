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


def role_bars(ax, F, children, values, x, labels=True, fmt="{:,.0f}"):
    """Paternal (family colour) and maternal (lighter, hatched) bar per child.
    values: {"father": Series by child, "mother": Series by child}."""
    out = []
    for role, dx in (("father", -0.2), ("mother", 0.2)):
        v = values[role].reindex(children)
        cols = [F.color(F.of(c)) if role == "father" else F.light(F.of(c)) for c in children]
        bars = ax.bar(x + dx, v.fillna(0).values, width=0.36, color=cols, edgecolor=S.SURFACE, linewidth=0.6,
                      hatch=None if role == "father" else S.HATCH)
        if labels:
            S.bar_end_labels(ax, bars, fmt=fmt)
        out.append(bars)
    return out


def family_legend(ax, F, children, paternal="paternal", maternal="maternal", **kw):
    h = F.handles(F.present(children)) + S.role_handles(paternal, maternal)
    kw.setdefault("loc", "upper center")
    kw.setdefault("bbox_to_anchor", (0.5, -0.2))
    ax.legend(handles=h, ncol=len(h), fontsize=7, **kw)


def fig_crossovers(R, F, summ):
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.8), gridspec_kw={"width_ratios": [1.4, 1, 1]})
    a = autosomal(summ)
    g = a.groupby(["child", "parent_role"]).agg(
        switches=("n_within_block_switches", "sum"), blocks=("n_phase_blocks", "sum"),
        informative=("n_informative", "sum"), mismatch=("n_mismatch", "sum")).reset_index()
    g["mismatch_pct"] = 100 * g["mismatch"] / g["informative"].replace(0, np.nan)
    children = F.sort(g["child"].unique())
    x = np.arange(len(children))

    def by_role(col):
        return {r: g[g["parent_role"] == r].set_index("child")[col] for r in ("father", "mother")}

    ax = axes[0]
    for role, dx in (("father", -0.2), ("mother", 0.2)):
        lo, hi, mean = EXPECTED[role]
        for i in x:
            ax.fill_between([i + dx - 0.19, i + dx + 0.19], lo, hi, color=S.INK2, alpha=0.18, linewidth=0, zorder=0)
    role_bars(ax, F, children, by_role("switches"), x)
    ax.set_ylabel("switches within phase blocks (autosomes)")
    if g["switches"].max() > 200:
        ax.set_yscale("log")
    ax.set_title("Crossovers per child and parent")
    family_legend(ax, F, children, "paternal (expected ~%d)" % EXPECTED["father"][2],
                  "maternal (expected ~%d)" % EXPECTED["mother"][2], bbox_to_anchor=(0.5, -0.22))

    ax = axes[1]
    role_bars(ax, F, children, by_role("mismatch_pct"), x, fmt="{:.1f}%")
    ax.set_ylabel("informative sites disagreeing with the path (%)")
    ax.set_title("Genotype mismatch rate")
    ax.set_ylim(0, ax.get_ylim()[1] * 1.15)

    ax = axes[2]
    role_bars(ax, F, children, by_role("blocks"), x)
    ax.set_ylabel("parent phase blocks with sites (autosomes)")
    ax.set_title("Parent phase blocks")
    ax.set_ylim(0, ax.get_ylim()[1] * 1.15)
    family_legend(ax, F, children, "father", "mother", bbox_to_anchor=(0.5, -0.22))
    for ax in axes:
        ax.set_xticks(x)
        ax.set_xticklabels(children, rotation=20, ha="right")
    g.insert(0, "family", [F.label(F.of(c)) for c in g["child"]])
    R.table(g, "crossovers")
    R.save(fig, "crossovers", "Transmission HMM: crossovers and consistency",
           "Colour = family; paternal solid, maternal lighter + hatched. "
           "Grey band = typical range per meiosis (paternal 15-40, maternal 25-65; deCODE means ~26 / ~42). "
           "Far above it = genotype or parental phasing errors, not crossovers. Mismatch should be near the HMM error rate.")


def fig_switch_heatmap(R, F, summ):
    a = autosomal(summ).copy()
    a["track"] = a["child"] + " / " + a["parent_role"].map({"father": "paternal", "mother": "maternal"})
    t = a.pivot_table(index="track", columns="chrom", values="n_within_block_switches", aggfunc="sum")
    t = t.reindex(columns=[c for c in S.AUTOSOMES if c in t.columns])
    tracks = ["%s / %s" % (c, r) for c in F.sort(a["child"].unique()) for r in ("paternal", "maternal")]
    t = t.reindex([k for k in tracks if k in t.index])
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
    S.family_strip(ax, F, [k.split(" / ")[0] for k in t.index])
    ax.legend(handles=F.handles(F.present([k.split(" / ")[0] for k in t.index])), loc="upper left",
              bbox_to_anchor=(0, -0.14), ncol=len(F.ids) + 1, fontsize=7)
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
           "problem (phasing, mapping, a structural rearrangement). Square left of each row = family.")


def fig_segments(R, F, seg):
    """One row per family (shared axes, so families compare directly):
    segment length distribution, and support vs disagreement per segment."""
    s = autosomal(seg).copy()
    s["length"] = (s["end"] - s["start"]).clip(lower=1)
    s["mm_pct"] = 100 * s["n_mismatch"] / s["n_informative"].replace(0, np.nan)
    fams = sorted(s["family"].unique(), key=F.index)
    fig, axes = plt.subplots(len(fams), 2, figsize=(14, 3.8 * len(fams)), squeeze=False,
                             sharex="col", sharey="col")
    fig.subplots_adjust(hspace=0.45)
    lo = max(s["length"].min() * 0.8, 1e3) if len(s) else 1e3
    bins = np.logspace(np.log10(lo), np.log10(max(s["length"].max(), lo * 10) + 1), 50)
    for i, fam in enumerate(fams):
        f = s[s["family"] == fam]
        kids = ", ".join(sorted(f["child"].unique()))
        ax = axes[i, 0]
        rc = {"father": (F.color(fam), "-"), "mother": (F.light(fam), "--")}
        for role in ("father", "mother"):
            v = f.loc[f["parent_role"] == role, "length"]
            ax.hist(v, bins=bins, histtype="step", linewidth=2, color=rc[role][0], linestyle=rc[role][1],
                    label="%s (n=%d, median %.1f Mb)" % ("paternal" if role == "father" else "maternal",
                                                         len(v), v.median() / 1e6 if len(v) else 0))
        ax.axvline(1e6, color=S.AXIS, linestyle="--", linewidth=1)
        ax.set_xscale("log")
        ax.set_ylabel("segments")
        ax.set_title("%s: segment lengths (%s)" % (F.label(fam), kids))
        ax.legend(fontsize=7)

        ax = axes[i, 1]
        for role in ("father", "mother"):
            ff = f[f["parent_role"] == role]
            ax.scatter(ff["n_informative"], ff["mm_pct"], s=10, alpha=0.5, color=rc[role][0],
                       edgecolor="none", label="paternal" if role == "father" else "maternal")
        ax.set_xscale("log")
        ax.set_ylabel("mismatching sites (%)")
        ax.set_title("%s: support vs disagreement" % F.label(fam))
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
           "Axes are shared between families. Colour = family; paternal solid / dark, maternal dashed / light.")


def switch_positions(seg):
    """{(family, parent_role, chrom): {child: [positions]}} -- switches inside a phase block."""
    out = defaultdict(lambda: defaultdict(list))
    for (fam, child, role, chrom, ps), g in seg.groupby(["family", "child", "parent_role", "chrom", "ps"]):
        g = g.sort_values("start")
        e, s = g["end"].values[:-1], g["start"].values[1:]
        out[(fam, role, chrom)][child] += list((e + s) // 2)
    return out


def fig_shared_switches(R, F, seg, window):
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
        children = F.sort(g["child"].unique())
        x = np.arange(len(children))
        vals = {r: g[g["parent_role"] == r].set_index("child") for r in ("father", "mother")}
        bars_by_role = role_bars(ax, F, children, {r: vals[r]["pct"] for r in vals}, x, labels=False)
        for role, bars in zip(("father", "mother"), bars_by_role):
            v = vals[role].reindex(children)
            for b, n, k in zip(bars, v["count"].fillna(0), v["sum"].fillna(0)):
                ax.annotate("%d/%d" % (k, n), (b.get_x() + b.get_width() / 2, b.get_height()), xytext=(0, 2),
                            textcoords="offset points", ha="center", fontsize=7, color=S.INK2)
        ax.set_xticks(x)
        ax.set_xticklabels(children)
        ax.set_ylabel("% of switches with a sib switch nearby")
        ax.set_ylim(0, 105)
        family_legend(ax, F, children, bbox_to_anchor=(0.5, -0.12))
        R.table(df, "switch_positions")
    ax.set_title("Switches shared between siblings (within %g Mb)" % (window / 1e6))
    R.save(fig, "shared_switches", "Parental phasing errors",
           "Independent crossovers rarely coincide between sibs. A high share means the switches come from the "
           "parent's phasing, not from meiosis.")


def fig_paintings(R, F, seg, lengths):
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
        R.save(fig, "painting_%s" % fam, "%s (%s): inherited parental haplotypes" % (F.label(fam), fam),
               "Tracks per chromosome, top to bottom: %s (maternal tracks lighter). Haplotype 1/2 labels are only "
               "comparable within one parent phase block; colour changes inside a chromosome are crossovers." % order)


def fig_origin(R, F, origin_files):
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
    df["family"] = df["child"].map(F.of)
    df = df.set_index("child").reindex(F.sort(df["child"])).reset_index()
    fams = F.present(df["child"])
    nk = [int((df["family"] == f).sum()) for f in fams]
    fig, axes = plt.subplots(len(fams), 2, figsize=(15, 0.55 * len(df) + 1.6 * len(fams) + 1.2), squeeze=False,
                             gridspec_kw={"width_ratios": [2, 1], "height_ratios": nk}, sharex="col")
    fig.subplots_adjust(hspace=0.35)
    keys = ["%s/%s" % k for k in ORIGIN_ORDER if "%s/%s" % k in df.columns]
    keys += [c for c in df.columns if "/" in c and c not in keys]
    colors = {"paternal/mendelian": S.SEQ[4], "paternal/mendelian_one_parent": S.SEQ[2], "paternal/transmission": S.SEQ[0],
              "maternal/mendelian": "#a8400f", "maternal/mendelian_one_parent": S.SERIES[1], "maternal/transmission": "#f9b48f",
              "both/homozygous": S.SERIES[2], "unknown/conflict": S.SERIES[7], "unknown/de novo": S.SERIES[6]}
    for r, f in enumerate(fams):
        d = df[df["family"] == f]
        ax = axes[r, 0]
        left = np.zeros(len(d))
        for k in keys:
            ax.barh(range(len(d)), d[k], left=left, color=colors.get(k, S.NEUTRAL), height=0.6,
                    label=k.replace("/", ": ").rstrip(": "), edgecolor=S.SURFACE, linewidth=1)
            left += d[k].values
        ax.set_yticks(range(len(d)))
        ax.set_yticklabels(["%s (%.1fM)" % (c, n / 1e6) for c, n in zip(d["child"], d["n_sites"])])
        ax.set_xlim(0, 100)
        ax.set_title("%s: how each site's parent of origin was assigned" % F.label(f))
        ax.grid(axis="y", visible=False)

        ax = axes[r, 1]
        y = np.arange(len(d))
        b1 = ax.barh(y - 0.2, d["pct_father_hap"], height=0.38, color=F.color(f), edgecolor=S.SURFACE)
        b2 = ax.barh(y + 0.2, d["pct_mother_hap"], height=0.38, color=F.light(f), hatch=S.HATCH, edgecolor=S.SURFACE)
        S.bar_end_labels(ax, list(b1) + list(b2), fmt="{:.0f}%", horizontal=True)
        ax.set_yticks(y)
        ax.set_yticklabels(d["child"])
        ax.set_xlim(0, 110)
        ax.set_title("%s: sites with a parental haplotype label" % F.label(f))
        ax.grid(axis="y", visible=False)
    axes[-1, 0].set_xlabel("% of the child's ALT sites")
    axes[-1, 1].set_xlabel("% of ALT sites")
    axes[-1, 0].legend(*axes[0, 0].get_legend_handles_labels(), ncol=4, loc="upper center",
                       bbox_to_anchor=(0.5, -0.35 if len(fams) > 1 else -0.18), fontsize=7)
    family_legend(axes[-1, 1], F, df["child"], "paternal haplotype", "maternal haplotype",
                  bbox_to_anchor=(0.5, -0.35 if len(fams) > 1 else -0.18))
    df["family"] = df["family"].map(F.label)
    R.table(df, "origin_sources")
    R.save(fig, "origin", "Parent of origin per child",
           "mendelian = the parents' genotypes decide it; transmission = from the HMM segments; "
           "unknown with no source = both parents het or uncalled. One row of panels per family.")


def fig_sharing(R, F, summ, link, min_linkage_checks=10):
    fig, axes = plt.subplots(1, 2, figsize=(16, 4.8), gridspec_kw={"width_ratios": [1, 1.8]})
    ax = axes[0]
    if summ is None:
        S.empty_note(ax, "no cohort.sib_ibd_summary.tsv")
    else:
        summ = summ.copy()
        summ["fam"] = [f if f in F.ids else F.of(m) for f, m in zip(summ.get("family", summ["mild"]), summ["mild"])]
        summ = summ.iloc[np.argsort([F.index(f) for f in summ["fam"]], kind="stable")]
        series = [("expected (full sibs)", [25, 50, 25], S.NEUTRAL, None)]
        for f in [f for f in F.ids + [S.UNASSIGNED] if f in set(summ["fam"])]:
            sub = summ[summ["fam"] == f]
            for (_, r), c in zip(sub.iterrows(), S.shades(F.color(f), len(sub))):
                series.append(("%s: %s vs %s" % (F.label(f), r["mild"], r["severe"]),
                               [100 * float(r["frac_%s" % k]) for k in ("IBD0", "IBD1", "IBD2")], c, None))
        S.grouped_bars(ax, ["IBD0\n(no copy shared)", "IBD1\n(one copy shared)", "IBD2\n(both copies shared)"],
                       series, fmt="{:.0f}%")
        ax.set_ylabel("% of the genome with both parents' sharing known")
        ax.set_ylim(0, max(70, ax.get_ylim()[1] * 1.1))
        ax.set_title("Sibling IBD vs expected")
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=2, fontsize=7)
        R.table(summ.drop(columns=["fam"]), "sib_ibd_summary")

    ax = axes[1]
    nchk = 0
    if link is not None:
        nchk = int(pd.to_numeric(link["n_pairs_total"], errors="coerce").max() or 0)
    if link is None:
        S.empty_note(ax, "no cohort.discordant_linkage.tsv")
    elif nchk < min_linkage_checks:
        S.empty_note(ax, "Linkage scan not shown: %d pair-parent checks, so the smallest possible p is %.2g.\n"
                         "It needs >= %d (p <= %.1g) to separate any locus -- more discordant families."
                     % (nchk, 0.5 ** nchk, min_linkage_checks, 0.5 ** min_linkage_checks))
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
        ax.set_title("Discordant-sib linkage scan (all families combined)")
        ax.grid(axis="x", visible=False)
    R.save(fig, "sharing", "Sibling sharing",
           "Full sibs average 25% IBD0 / 50% IBD1 / 25% IBD2 (varies by a few % between pairs). Far off = noisy segments. "
           "Colour = family. The linkage scan pools every discordant pair by design (shades = alternate chromosomes).")


GQ_BIN_ORDER = ["0-9", "10-19", "20-29", "30-39", ">=40"]


def fig_genotype_qc(R, F, summ, mend):
    """Mendelian error rate by GQ (per child) and parent phase errors the HMM repaired."""
    has_pe = summ is not None and "n_parent_phase_errors" in summ.columns
    if mend is None and not has_pe:
        return
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.8), gridspec_kw={"width_ratios": [1, 1, 1]})
    rows = []
    for ax, cls in zip(axes[:2], ("SNV", "indel")):
        if mend is None:
            S.empty_note(ax, "no <family>.mendelian_errors.tsv (older run)")
            continue
        m = mend[mend["class"] == cls]
        if not len(m):
            S.empty_note(ax, "no %s sites" % cls)
            continue
        children = F.sort(m["child"].unique())
        sc = F.sample_colors(children)
        x = np.arange(len(GQ_BIN_ORDER))
        for c in children:
            d = m[m["child"] == c].set_index("gq_bin").reindex(GQ_BIN_ORDER)
            pct = 100 * d["n_errors"] / d["n_sites"].replace(0, np.nan)
            col, ls = sc.get(c, (S.NEUTRAL, "-"))
            ax.plot(x, pct.values, color=col, linestyle=ls, marker="o", markersize=5, linewidth=2,
                    label="%s (%s)" % (c, F.label(F.of(c))))
            tot = 100.0 * d["n_errors"].sum() / max(d["n_sites"].sum(), 1)
            rows.append((c, F.label(F.of(c)), cls, round(tot, 3)))
        ax.set_xticks(x)
        ax.set_xticklabels(GQ_BIN_ORDER)
        ax.set_xlabel("lowest GQ of the trio")
        ax.set_ylabel("Mendelian errors (% of sites)")
        top = (100 * m["n_errors"] / m["n_sites"].replace(0, np.nan)).max()
        ax.set_ylim(0, (top if top == top and top > 0 else 1) * 1.3)
        ax.set_title("Mendelian errors: %ss" % cls)
        ax.legend(fontsize=7)
    if rows:
        R.table(pd.DataFrame(rows, columns=["child", "family", "class", "mendelian_error_pct"]), "mendelian_errors")
    ax = axes[2]
    if not has_pe:
        S.empty_note(ax, "no repaired phase errors in the summary (older run)")
    else:
        a = autosomal(summ)
        # per parent: the same number is written on every child's row -- take one child
        one = a.drop_duplicates(["parent_role", "parent", "chrom"])
        pe = one.groupby(["parent_role", "parent"])["n_parent_phase_errors"].sum().reset_index()
        pe["fam"] = pe["parent"].map(F.of)
        pe = pe.iloc[np.argsort([F.index(f) for f in pe["fam"]], kind="stable")]
        for i, (_, r) in enumerate(pe.iterrows()):
            mat = r["parent_role"] == "mother"
            ax.barh(i, r["n_parent_phase_errors"], height=0.6, color=F.light(r["fam"]) if mat else F.color(r["fam"]),
                    hatch=S.HATCH if mat else None, edgecolor=S.SURFACE)
            ax.annotate("{:,.0f}".format(r["n_parent_phase_errors"]), (r["n_parent_phase_errors"], i), xytext=(3, 0),
                        textcoords="offset points", va="center", fontsize=7, color=S.INK2)
        ax.set_yticks(range(len(pe)))
        ax.set_yticklabels(["%s (%s)" % (p, "father" if r == "father" else "mother")
                            for p, r in zip(pe["parent"], pe["parent_role"])])
        ax.invert_yaxis()
        ax.set_xlabel("phase errors repaired (autosomes)")
        ax.set_title("Parent phase errors found by the joint HMM")
        ax.grid(axis="y", visible=False)
        ax.set_xlim(0, max(pe["n_parent_phase_errors"].max() * 1.25, 1))
        R.table(pe.drop(columns=["fam"]), "parent_phase_errors")
    R.save(fig, "genotype_qc", "Genotype and phasing QC",
           "Mendelian error = the child's genotype can't come from the parents' genotypes (true de novo ~70 per "
           "genome, so nearly all are genotype errors); it should be well under 1% at high GQ. Colour = family "
           "(shades / line styles = children). Right: points where every child switched at once, read as a "
           "parent phase error and repaired (solid = father, hatched = mother).")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results", help="pipeline results directory (--results)")
    ap.add_argument("-o", "--outdir", default=None, help="default: <results>/summary_plots/haplotypes")
    ap.add_argument("--fai", help="reference .fai, for chromosome lengths in the paintings")
    ap.add_argument("--shared-window", type=float, default=1e6, help="bp; sib switches this close count as shared")
    ap.add_argument("--skip-origin", action="store_true", help="skip reading the (large) <child>.origin.tsv.gz files")
    ap.add_argument("--family-json", help="the pipeline's family JSON (default: families from 07_haplotypes)")
    ap.add_argument("--min-linkage-checks", type=int, default=10,
                    help="draw the linkage scan only with at least this many pair-parent checks (p floor 0.5^n)")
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

    F = S.load_families(args.results, args.family_json)
    R = S.Report(out, "haplotypes")
    fig_crossovers(R, F, summ)
    fig_switch_heatmap(R, F, summ)
    if seg is not None:
        fig_segments(R, F, seg)
        fig_shared_switches(R, F, seg, args.shared_window)
        fig_paintings(R, F, seg, lengths)
    if not args.skip_origin:
        of = S.find(H, "transmission/*.origin.tsv.gz")
        if of:
            fig_origin(R, F, of)
    shp = os.path.join(H, "sharing", "cohort.sib_ibd_summary.tsv")
    lkp = os.path.join(H, "sharing", "cohort.discordant_linkage.tsv")
    fig_sharing(R, F, read([shp]) if os.path.exists(shp) else None, read([lkp]) if os.path.exists(lkp) else None,
                args.min_linkage_checks)
    mend = read(S.find(H, "transmission/*.mendelian_errors.tsv"))
    fig_genotype_qc(R, F, summ, mend)
    n = R.close()
    S.log(TAG, "%d figures -> %s (haplotypes.pdf, png/, tables/)" % (n, out))


if __name__ == "__main__":
    main()
