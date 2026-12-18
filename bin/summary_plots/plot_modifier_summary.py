#!/usr/bin/env python3
"""
Summary plots of the mild vs severe modifier search, from a finished
pipeline results directory.

Reads (each optional -- a missing file leaves its panel with a note):
  10_modifier_analysis/cohort.modifier_evidence.tsv
  10_modifier_analysis/cohort.modifier_gene_ranking.tsv
  10_modifier_analysis/cohort.parent_of_origin.tsv
  10_modifier_analysis/variants/cohort.passing_genes.tsv
  10_modifier_analysis/variants/cohort.gene_recurrence.tsv
  10_modifier_analysis/variants/families/*/<mild>.modifier_variants.tsv.gz
  10_modifier_analysis/variants/families/*/<mild>.mild.vcf(.gz)   (snpEff ANN of candidates)
  10_modifier_analysis/cnv/cohort.cnv_mild_vs_severe.tsv
  10_modifier_analysis/cnv/cohort.cnv_gene_cn.tsv        (every gene with CN != 2 in a child)
  10_modifier_analysis/repeat_expansion/cohort.repeat_mild_vs_severe.tsv
  10_modifier_analysis/methylation/*flagged*.tsv
  07_haplotypes/sharing/cohort.sib_ibd_segments.tsv
  06_variants/consolidated/*.master.vcf                 (SVs, all samples)
  06_variants/snpeff_af/*.snpeff.af.vcf.gz              (only with --background)

Figures (PNG each + one PDF; the numbers behind each in tables/):
  1  evidence overview: (pair, gene) rows per evidence type, and type combinations
  2  variants / copy number / repeats, per mild x severe pair
     + CNV scatter: mild CN (y) vs severe CN (x) per pair, differing genes highlighted
  3  candidate genes: passing genes per mild child, recurrence (1 / 2 / ... mild
     children), ranking, and the top-ranked genes
  4  evidence by IBD state of the sib pair at the gene, + parent of origin
  5  one genome view per pair: IBD segments with the evidence genes on top
  6  genomic region of the candidate variants (CDS / splice / UTR / intron /
     up-downstream / intergenic ...), per modifier rule; with --background,
     against every variant in the snpEff VCFs
  7  SVs: per-sample type counts, sizes, parent of origin, and SVs among candidates

    plot_modifier_summary.py <results_dir> -o <results_dir>/summary_plots/modifier
"""
import argparse
import os
import re
from collections import Counter, defaultdict

import numpy as np
import pandas as pd

import _plotstyle as S
from _plotstyle import plt

TAG = "plot_modifier_summary"
EVIDENCE_TYPES = ["variants", "repeat", "cnv", "methylation"]
REASONS = ["homozygous", "compound_het", "regulatory"]
REGION_ORDER = ["SV: gene / exon loss", "CDS", "splice", "UTR", "exon (non-coding)", "intron",
                "up / downstream", "intergenic", "other"]
SV_TYPES = ["DEL", "INS", "DUP", "INV", "BND"]


def read_tsv(path, **kw):
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return None
    try:
        df = pd.read_csv(path, sep="\t", dtype=str, **kw)
    except pd.errors.EmptyDataError:
        return None
    return df if len(df) else None


def num(s):
    return pd.to_numeric(s, errors="coerce")


# ------------------------------------------------------------------ effects

def region_of(effects):
    """Highest-priority region class over a set of snpEff effect terms."""
    e = " ".join(effects)
    if any(t in e for t in ("transcript_ablation", "feature_ablation", "exon_loss", "gene_fusion",
                            "transcript_amplification", "feature_elongation")):
        return "SV: gene / exon loss"
    if any(t in e for t in ("missense", "synonymous", "stop_", "start_", "frameshift", "inframe",
                            "coding_sequence", "initiator_codon", "protein_")):
        return "CDS"
    if "splice" in e:
        return "splice"
    if "UTR" in e:
        return "UTR"
    if "non_coding_transcript_exon" in e or "exon_variant" in e:
        return "exon (non-coding)"
    if "intron" in e:
        return "intron"
    if "upstream" in e or "downstream" in e:
        return "up / downstream"
    if "intergenic" in e:
        return "intergenic"
    return "other"


def info_dict(info):
    d = {}
    for kv in info.split(";"):
        k, _, v = kv.partition("=")
        d[k] = v
    return d


def effects_of(ann):
    out = set()
    for a in ann.split(","):
        f = a.split("|")
        if len(f) > 1:
            out.update(f[1].split("&"))
    return out


def candidate_regions(vcfs):
    """[(mild, reason, region)] for every supporting variant in the mild VCFs."""
    rows = []
    for path in vcfs:
        mild = S.sample_of(path)
        with S.opener(path) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                x = line.split("\t", 8)
                info = info_dict(x[7])
                region = region_of(effects_of(info.get("ANN", "")))
                reasons = {r.split(":")[-1] for r in info.get("MOD_REASON", "").split(",") if r}
                for r in reasons or {"."}:
                    rows.append((mild, r, region))
    return pd.DataFrame(rows, columns=["mild", "reason", "region"])


def background_regions(vcfs, max_records):
    """Region counts over every variant in each snpEff VCF."""
    out = {}
    for path in vcfs:
        s = S.sample_of(path)
        c = Counter()
        n = 0
        with S.opener(path) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                info = line.split("\t", 8)[7]
                i = info.find("ANN=")
                ann = info[i + 4:].split(";", 1)[0] if i >= 0 else ""
                c[region_of(effects_of(ann))] += 1
                n += 1
                if max_records and n >= max_records:
                    break
        out[s] = c
        S.log(TAG, "background %s: %d records" % (s, n))
    return out


# ------------------------------------------------------------------ SVs

def read_svs(vcfs):
    rows = []
    for path in vcfs:
        s = S.sample_of(path)
        with S.opener(path) as fh:
            for line in fh:
                if line.startswith("#") or "SVTYPE=" not in line:
                    continue
                x = line.split("\t", 8)
                info = info_dict(x[7])
                t = info.get("SVTYPE", "other")
                pos = int(x[1])
                size = np.nan
                if t != "BND":
                    if "SVLEN" in info:
                        size = abs(float(info["SVLEN"].split(",")[0]))
                    elif not x[4].startswith("<") and t == "INS":
                        size = max(len(x[4]) - len(x[3]), 0)
                    elif info.get("END", "").lstrip("-").isdigit():
                        size = abs(int(info["END"]) - pos)
                rows.append((s, x[0], pos, t, size, info.get("ORIGIN", "."),
                             "DE_NOVO" in info, info.get("NUM_CALLERS", ".")))
    return pd.DataFrame(rows, columns=["sample", "chrom", "pos", "svtype", "size", "origin", "de_novo", "n_callers"])


# ------------------------------------------------------------------ figures

def fig_evidence_overview(R, ev):
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), gridspec_kw={"width_ratios": [1.2, 1]})
    ax = axes[0]
    if ev is None:
        S.empty_note(ax, "no cohort.modifier_evidence.tsv")
        S.empty_note(axes[1], "")
        R.save(fig, "evidence_overview", "Modifier evidence overview")
        return
    ev = ev.copy()
    ev["pair"] = ev["mild"] + " vs " + ev["severe"]
    pairs = sorted(ev["pair"].unique())
    cmap = S.color_map(pairs)
    tab = pd.DataFrame({p: [ev[(ev["pair"] == p) & ev["evidence_types"].str.contains(t)].shape[0]
                            for t in EVIDENCE_TYPES] for p in pairs}, index=EVIDENCE_TYPES)
    w = 0.8 / max(len(pairs), 1)
    x = np.arange(len(EVIDENCE_TYPES))
    for i, p in enumerate(pairs):
        bars = ax.bar(x + i * w - 0.4 + w / 2, tab[p], width=w * 0.92, color=cmap[p], label=p)
        S.bar_end_labels(ax, bars)
    ax.set_xticks(x)
    ax.set_xticklabels(EVIDENCE_TYPES)
    ax.set_ylabel("genes with evidence (per pair)")
    ax.set_title("Genes with each evidence type")
    ax.legend(loc="upper right")
    out = tab.reset_index().rename(columns={"index": "evidence_type"})

    ax = axes[1]
    combo = ev["evidence_types"].value_counts().sort_values()
    bars = ax.barh(range(len(combo)), combo.values, color=S.SERIES[0], height=0.7)
    ax.set_yticks(range(len(combo)))
    ax.set_yticklabels([c.replace(",", " + ") for c in combo.index])
    ax.set_xlabel("(pair, gene) rows")
    ax.set_title("Evidence type combinations")
    S.bar_end_labels(ax, bars, horizontal=True)
    ax.grid(axis="y", visible=False)
    R.table(out, "evidence_by_type")
    R.table(combo.rename_axis("evidence_types").reset_index(name="n_pair_gene_rows"), "evidence_combinations")
    R.save(fig, "evidence_overview", "Modifier evidence overview",
           "Each (mild, severe, gene) row counts once per evidence type it carries.")


def fig_variants_cnv_repeats(R, passing, cnv, rep, meth):
    fig, axes = plt.subplots(2, 3, figsize=(17, 9))
    fig.subplots_adjust(wspace=0.55, hspace=0.4)
    # passing genes per mild child by rule
    ax = axes[0, 0]
    if passing is None:
        S.empty_note(ax, "no cohort.passing_genes.tsv")
    else:
        milds = sorted(passing["mild"].unique())
        cmap = S.color_map(REASONS)
        x = np.arange(len(milds))
        w = 0.8 / len(REASONS)
        rows = []
        for i, r in enumerate(REASONS):
            vals = [passing[(passing["mild"] == m) & passing["reasons"].fillna("").str.contains(r)].shape[0] for m in milds]
            rows += [(m, r, v) for m, v in zip(milds, vals)]
            bars = ax.bar(x + i * w - 0.4 + w / 2, vals, width=w * 0.92, color=cmap[r], label=r)
            S.bar_end_labels(ax, bars)
        ax.set_xticks(x)
        ax.set_xticklabels(milds)
        ax.set_ylabel("passing genes")
        ax.set_title("Small variants + SVs: passing genes per rule")
        ax.set_ylim(0, ax.get_ylim()[1] * 1.22)
        ax.legend(ncol=3, loc="upper center", fontsize=7)
        R.table(pd.DataFrame(rows, columns=["mild", "rule", "n_genes"]), "passing_genes_by_rule")

    # CNV: direction per pair, delta CN
    for ax, df, col, what, stem in ((axes[0, 1], cnv, "DELTA_CN", "Copy number (Spectre)", "cnv"),
                                     (axes[1, 1], rep, "DELTA_COPIES", "Repeats (Straglr)", "repeat")):
        if df is None:
            S.empty_note(ax, "no %s mild vs severe table" % stem)
            continue
        df = df.copy()
        df["pair"] = df["MILD_SAMPLE"] + " vs " + df["SEVERE_SAMPLE"]
        tab = pd.crosstab(df["pair"], df["DIRECTION"])
        cmap = S.color_map(sorted(tab.columns))
        left = np.zeros(len(tab))
        for d in tab.columns:
            ax.barh(range(len(tab)), tab[d], left=left, color=cmap[d], height=0.6, label=d,
                    edgecolor=S.SURFACE, linewidth=1)
            left += tab[d].values
        for i, v in enumerate(left):
            ax.annotate("{:,.0f}".format(v), (v, i), xytext=(3, 0), textcoords="offset points",
                        va="center", fontsize=7, color=S.INK2)
        ax.set_yticks(range(len(tab)))
        ax.set_yticklabels([t.replace(" vs ", "\nvs ") for t in tab.index])
        ax.set_xlabel("genes" if stem == "cnv" else "loci")
        ax.set_xlim(0, left.max() * 1.15 if len(left) else 1)
        ax.set_title("%s: mild vs severe differences" % what)
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=len(tab.columns), fontsize=7)
        ax.grid(axis="y", visible=False)
        R.table(tab.reset_index(), "%s_direction_by_pair" % stem)

    for ax, df, col, xl, stem in ((axes[0, 2], cnv, "DELTA_CN", "mild CN - severe CN", "cnv"),
                                   (axes[1, 2], rep, "DELTA_COPIES", "mild - severe repeat copies", "repeat")):
        if df is None:
            S.empty_note(ax, "no data")
            continue
        v = num(df[col]).dropna()
        if stem == "cnv":
            vc = v.value_counts().sort_index()
            bars = ax.bar(vc.index, vc.values, width=0.7, color=S.SERIES[0])
            S.bar_end_labels(ax, bars)
            ax.set_xticks(vc.index.astype(int))
            ax.set_ylabel("genes (per pair)")
        else:
            lim = max(np.percentile(np.abs(v), 99), 1) if len(v) else 1
            ax.hist(np.clip(v, -lim, lim), bins=60, color=S.SERIES[0], edgecolor=S.SURFACE, linewidth=0.5)
            ax.set_ylabel("loci (per pair)")
            ax.set_yscale("log")
            if (np.abs(v) > lim).any():
                xl += "\n(values beyond +/-%.0f, the 99th percentile, piled at the edges)" % lim
        ax.axvline(0, color=S.AXIS, linewidth=1)
        ax.set_xlabel(xl)
        ax.set_title(("Copy number" if stem == "cnv" else "Repeat length") + " difference", loc="left")

    # repeats by genomic feature
    ax = axes[1, 0]
    if rep is None or "feature" not in rep.columns:
        if meth is not None:
            vc = meth["meth_flag"].fillna(".").str.split(";").explode().value_counts().sort_values()
            ax.barh(range(len(vc)), vc.values, color=S.SERIES[0], height=0.6)
            ax.set_yticks(range(len(vc)))
            ax.set_yticklabels(vc.index)
            ax.set_title("Promoter methylation flags")
        else:
            S.empty_note(ax, "no repeat feature annotation")
    else:
        vc = rep["feature"].replace("", np.nan).fillna("intergenic").value_counts().sort_values()
        bars = ax.barh(range(len(vc)), vc.values, color=S.SERIES[0], height=0.6)
        S.bar_end_labels(ax, bars, horizontal=True)
        ax.set_yticks(range(len(vc)))
        ax.set_yticklabels(vc.index)
        ax.set_xlabel("differing repeat loci (all pairs)")
        ax.set_title("Repeats: where the differing loci are")
        ax.grid(axis="y", visible=False)
        R.table(vc.rename_axis("feature").reset_index(name="n_loci"), "repeat_feature")
    note = "Methylation: %s flagged (pair, gene) rows." % (len(meth) if meth is not None else "no")
    R.save(fig, "variants_cnv_repeats", "Variants, copy number and repeats", note)


def fig_cnv_scatter(R, cnv, gene_cn, max_labels):
    """Mild CN (y) vs severe CN (x) per pair: every gene with CN != 2 in a child
    (cohort.cnv_gene_cn.tsv) in grey, the genes that differ (cohort.cnv_mild_vs_severe.tsv)
    coloured by direction. Integer CNs are jittered; each cell carries its gene count."""
    if cnv is None and gene_cn is None:
        return
    pairs = sorted(set(zip(cnv["MILD_SAMPLE"], cnv["SEVERE_SAMPLE"]))) if cnv is not None else []
    if not pairs:
        return
    cols = {}
    if gene_cn is not None:
        for c in gene_cn.columns[4:]:
            cols[c.split(":")[0]] = c
    ncol = min(3, len(pairs))
    nrow = int(np.ceil(len(pairs) / float(ncol)))
    fig, axes = plt.subplots(nrow, ncol, figsize=(5.6 * ncol, 5.2 * nrow), squeeze=False)
    dcol = {"mild_higher": S.SERIES[0], "mild_lower": S.SERIES[1]}
    dlab = {"mild_higher": "mild CN higher", "mild_lower": "mild CN lower"}
    rng = np.random.RandomState(0)
    out = []
    for ax, (m, sv) in zip(axes.flat, pairs):
        diff = cnv[(cnv["MILD_SAMPLE"] == m) & (cnv["SEVERE_SAMPLE"] == sv)].copy()
        diff["x"], diff["y"] = num(diff["SEVERE_CN"]), num(diff["MILD_CN"])
        pts = [diff[["GENE", "x", "y", "DIRECTION"]]]
        if m in cols and sv in cols:
            g = pd.DataFrame({"GENE": gene_cn["GENE"], "x": num(gene_cn[cols[sv]]), "y": num(gene_cn[cols[m]])})
            g = g.dropna()
            g = g[~g["GENE"].isin(set(diff["GENE"]))]
            g["DIRECTION"] = "same"
            pts.append(g)
        d = pd.concat(pts, ignore_index=True).dropna(subset=["x", "y"])
        d["jx"] = d["x"] + rng.uniform(-0.25, 0.25, len(d))
        d["jy"] = d["y"] + rng.uniform(-0.25, 0.25, len(d))
        same = d[d["DIRECTION"] == "same"]
        ax.scatter(same["jx"], same["jy"], s=9, color=S.NEUTRAL, edgecolor="none", label="same CN (n=%d)" % len(same))
        for k in ("mild_higher", "mild_lower"):
            t = d[d["DIRECTION"] == k]
            ax.scatter(t["jx"], t["jy"], s=16, color=dcol[k], edgecolor=S.SURFACE, linewidth=0.5,
                       label="%s (n=%d)" % (dlab[k], len(t)), zorder=3)
        hi = int(max(d["x"].max(), d["y"].max(), 3)) if len(d) else 3
        ax.plot([-0.5, hi + 0.5], [-0.5, hi + 0.5], color=S.AXIS, linewidth=1, linestyle="--", zorder=1)
        for (x, y), n in d.groupby(["x", "y"]).size().items():
            ax.annotate("n=%d" % n, (x + 0.42, y - 0.42), fontsize=6.5, color=S.INK2, ha="right", va="bottom")
        lab = d[d["DIRECTION"] != "same"]
        if 0 < len(lab) <= max_labels:
            for _, r in lab.iterrows():
                ax.annotate(r["GENE"], (r["jx"], r["jy"]), xytext=(3, 3), textcoords="offset points", fontsize=6,
                            color=S.INK)
        ax.set_xlim(-0.6, hi + 0.6)
        ax.set_ylim(-0.6, hi + 0.6)
        ax.set_xticks(range(hi + 1))
        ax.set_yticks(range(hi + 1))
        ax.set_aspect("equal")
        ax.set_xlabel("%s (severe) copy number" % sv)
        ax.set_ylabel("%s (mild) copy number" % m)
        ax.set_title("%s vs %s" % (m, sv))
        ax.legend(loc="upper left", fontsize=7)
        d.insert(0, "pair", "%s vs %s" % (m, sv))
        out.append(d[["pair", "GENE", "x", "y", "DIRECTION"]].rename(columns={"x": "severe_CN", "y": "mild_CN"}))
    for ax in axes.flat[len(pairs):]:
        ax.set_visible(False)
    R.table(pd.concat(out, ignore_index=True), "cnv_mild_vs_severe_points")
    R.save(fig, "cnv_scatter", "Copy number: mild vs severe sib",
           "Genes with CN != 2 in any child (Spectre). Points jittered around whole-number CNs; the number in each "
           "cell is its gene count. Above the diagonal = mild has more copies.")


def fig_candidate_genes(R, passing, rec, rank):
    fig, axes = plt.subplots(1, 3, figsize=(16, 5.5), gridspec_kw={"width_ratios": [1, 1, 1.4]})
    ax = axes[0]
    if rec is None:
        S.empty_note(ax, "no cohort.gene_recurrence.tsv")
    else:
        rec = rec.copy()
        rec["n_mild"] = num(rec["n_mild"]).astype(int)
        ks = sorted(rec["n_mild"].unique())
        cmap = S.color_map(REASONS)
        x = np.arange(len(ks))
        w = 0.8 / (len(REASONS) + 1)
        tot = [int((rec["n_mild"] == k).sum()) for k in ks]
        bars = ax.bar(x - 0.4 + w / 2, tot, width=w * 0.92, color=S.INK2, label="any rule")
        S.bar_end_labels(ax, bars)
        rows = [(k, "any", t) for k, t in zip(ks, tot)]
        for i, r in enumerate(REASONS):
            c = "n_mild_" + r
            vals = [int(((rec["n_mild"] == k) & (num(rec[c]) > 0)).sum()) if c in rec else 0 for k in ks]
            rows += [(k, r, v) for k, v in zip(ks, vals)]
            bars = ax.bar(x - 0.4 + (i + 1.5) * w, vals, width=w * 0.92, color=cmap[r], label=r)
            S.bar_end_labels(ax, bars)
        ax.set_xticks(x)
        ax.set_xticklabels(["%d mild child%s" % (k, "" if k == 1 else "ren") for k in ks])
        ax.set_ylabel("candidate genes")
        ax.set_title("Candidate genes by number of mild children")
        ax.legend()
        R.table(pd.DataFrame(rows, columns=["n_mild_children", "rule", "n_genes"]), "gene_recurrence")

    ax = axes[1]
    if rank is None:
        S.empty_note(ax, "no cohort.modifier_gene_ranking.tsv")
    else:
        t = pd.crosstab(num(rank["n_evidence_types"]).astype(int), num(rank["n_pairs"]).astype(int))
        im = ax.imshow(t.values, cmap=_seq_cmap(), aspect="auto", origin="lower")
        for (i, j), v in np.ndenumerate(t.values):
            ax.text(j, i, "{:,}".format(v), ha="center", va="center", fontsize=8,
                    color="#ffffff" if v > t.values.max() * 0.5 else S.INK)
        ax.set_xticks(range(t.shape[1]))
        ax.set_xticklabels(t.columns)
        ax.set_yticks(range(t.shape[0]))
        ax.set_yticklabels(t.index)
        ax.set_xlabel("mild x severe pairs with evidence")
        ax.set_ylabel("evidence types")
        ax.set_title("Gene ranking: genes per cell")
        ax.grid(False)
        R.table(t.reset_index(), "ranking_pairs_by_types")

    ax = axes[2]
    if rank is None:
        S.empty_note(ax, "")
    else:
        top = rank.head(30).iloc[::-1]
        for j, t in enumerate(EVIDENCE_TYPES):
            has = top["evidence_types"].fillna("").str.contains(t).values
            ax.scatter(np.full(has.sum(), j), np.arange(len(top))[has], s=60, color=S.SERIES[j],
                       edgecolor=S.SURFACE, linewidth=1.5, zorder=3)
        ax.scatter(np.full(len(top), len(EVIDENCE_TYPES) + 0.2), np.arange(len(top)), s=0)
        for i, (_, r) in enumerate(top.iterrows()):
            ax.text(len(EVIDENCE_TYPES) - 0.3, i, "%s pair(s), %s fam.  p=%s" %
                    (r["n_pairs"], r["n_families"], r["linkage_p"]), va="center", fontsize=7, color=S.INK2)
        ax.set_yticks(range(len(top)))
        ax.set_yticklabels(top["gene"])
        ax.set_xticks(range(len(EVIDENCE_TYPES)))
        ax.set_xticklabels(EVIDENCE_TYPES)
        ax.set_xlim(-0.6, len(EVIDENCE_TYPES) + 1.6)
        ax.set_title("Top %d ranked genes: evidence" % len(top))
        ax.grid(axis="y", visible=False)
    R.save(fig, "candidate_genes", "Candidate genes",
           "Recurrence = number of mild children in which the gene passes (cohort.gene_recurrence.tsv). "
           "p = linkage_p of the gene's 1 Mb window.")


def _seq_cmap():
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("seq", ["#f3f8fe"] + S.SEQ)


def fig_ibd(R, ev, poo):
    fig, axes = plt.subplots(1, 3, figsize=(16, 5.2))
    fig.subplots_adjust(wspace=0.45)
    if ev is None:
        for a in axes:
            S.empty_note(a, "no cohort.modifier_evidence.tsv")
        R.save(fig, "evidence_by_ibd", "Evidence by IBD state")
        return
    ev = ev.copy()
    ev["ibd"] = ev["ibd"].fillna(".").replace("", ".")
    ax = axes[0]
    rows = []
    left = np.zeros(len(EVIDENCE_TYPES))
    for st in S.IBD_ORDER:
        vals = np.array([((ev["ibd"] == st) & ev["evidence_types"].str.contains(t)).sum() for t in EVIDENCE_TYPES])
        rows += [(t, st, v) for t, v in zip(EVIDENCE_TYPES, vals)]
        ax.barh(range(len(EVIDENCE_TYPES)), vals, left=left, color=S.IBD_COLORS[st], height=0.6,
                label=S.IBD_LABEL[st], edgecolor=S.SURFACE, linewidth=1)
        left += vals
    for i, v in enumerate(left):
        ax.annotate("{:,.0f}".format(v), (v, i), xytext=(3, 0), textcoords="offset points",
                    va="center", fontsize=7, color=S.INK2)
    ax.set_yticks(range(len(EVIDENCE_TYPES)))
    ax.set_yticklabels(EVIDENCE_TYPES)
    ax.invert_yaxis()
    ax.set_xlabel("(pair, gene) rows")
    ax.set_title("Evidence by sib IBD state at the gene")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2, fontsize=7)
    ax.grid(axis="y", visible=False)
    R.table(pd.DataFrame(rows, columns=["evidence_type", "ibd", "n"]), "evidence_by_ibd")

    ax = axes[1]
    ev["pair"] = ev["mild"] + " vs " + ev["severe"]
    t = pd.crosstab(ev["pair"], ev["difference_inherited"].fillna("unknown"))
    order = [c for c in ("yes", "no", "unknown") if c in t.columns]
    cols = {"yes": S.SERIES[0], "no": S.SERIES[1], "unknown": S.NEUTRAL}
    lab = {"yes": "yes (IBD0/IBD1: can be inherited)", "no": "no (IBD2: same DNA)", "unknown": "unknown"}
    left = np.zeros(len(t))
    for c in order:
        ax.barh(range(len(t)), t[c], left=left, color=cols[c], height=0.6, label=lab[c],
                edgecolor=S.SURFACE, linewidth=1)
        left += t[c].values
    ax.set_yticks(range(len(t)))
    ax.set_yticklabels([x.replace(" vs ", "\nvs ") for x in t.index])
    ax.set_xlabel("(pair, gene) rows")
    ax.set_title("Is the difference inherited?")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), fontsize=7)
    ax.grid(axis="y", visible=False)
    R.table(t.reset_index(), "difference_inherited")

    ax = axes[2]
    if poo is None:
        S.empty_note(ax, "no cohort.parent_of_origin.tsv")
    else:
        poo = poo[poo["mild"] != "cohort"]
        x = np.arange(len(poo))
        pa, ma = num(poo["n_paternal"]).values, num(poo["n_maternal"]).values
        b1 = ax.bar(x - 0.2, pa, width=0.38, color=S.SERIES[0], label="paternal copy")
        b2 = ax.bar(x + 0.2, ma, width=0.38, color=S.SERIES[1], label="maternal copy")
        S.bar_end_labels(ax, list(b1) + list(b2))
        ax.set_xticks(x)
        ax.set_xticklabels(["%s\np=%s" % (m, p) for m, p in zip(poo["mild"], poo["p_paternal_vs_maternal"])])
        ax.set_ylabel("candidate variants")
        ax.set_title("Parent of origin of candidate variants")
        ax.legend()
    R.save(fig, "evidence_by_ibd", "Evidence by IBD state",
           "IBD state of the mild x severe pair at the gene (07_haplotypes/sharing). Reflects the transmission "
           "HMM segments: re-check after the HMM fix.")


def fig_ibd_genome(R, ev, ibd, fai):
    if ibd is None:
        return
    ibd = ibd.copy()
    ibd["start"], ibd["end"] = num(ibd["start"]), num(ibd["end"])
    ibd["ibd"] = ibd["ibd"].fillna(".").replace("", ".")
    lengths = dict(fai) if fai else ibd.groupby("chrom")["end"].max().to_dict()
    chroms = [c for c in S.AUTOSOMES if c in lengths] + sorted(
        [c for c in lengths if c not in S.AUTOSOMES and c in set(ibd["chrom"])], key=S.chrom_key)
    for (fam, mild, sev), seg in ibd.groupby(["family", "mild", "severe"]):
        fig, ax = plt.subplots(figsize=(13, 0.32 * len(chroms) + 1.5))
        for i, c in enumerate(chroms):
            ax.barh(i, lengths[c], left=0, height=0.55, color="#f3f3f3", edgecolor="none")
            sc = seg[seg["chrom"] == c]
            for st in S.IBD_ORDER:
                ss = sc[sc["ibd"] == st]
                ax.barh(np.full(len(ss), i), ss["end"] - ss["start"], left=ss["start"], height=0.55,
                        color=S.IBD_COLORS[st], edgecolor="none")
        if ev is not None:
            e = ev[(ev["mild"] == mild) & (ev["severe"] == sev)].copy()
            e["pos"] = num(e["pos"])
            idx = {c: i for i, c in enumerate(chroms)}
            e = e[e["chrom"].isin(idx) & e["pos"].notna()]
            multi = num(e["n_evidence_types"]) > 1
            for sub, mk, lab in ((e[~multi], "v", "gene with evidence"), (e[multi], "D", "gene with >1 evidence type")):
                ax.scatter(sub["pos"], [idx[c] - 0.42 for c in sub["chrom"]], marker=mk, s=22 if mk == "v" else 30,
                           color=S.INK, edgecolor=S.SURFACE, linewidth=0.8, zorder=3, label=lab)
        for st in S.IBD_ORDER:
            ax.barh([-5], [0], color=S.IBD_COLORS[st], label=S.IBD_LABEL[st])
        ax.set_yticks(range(len(chroms)))
        ax.set_yticklabels(chroms)
        ax.set_ylim(len(chroms) - 0.4, -0.9)
        ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: "%d Mb" % (v / 1e6)))
        ax.grid(axis="y", visible=False)
        ax.legend(loc="lower right", ncol=2)
        R.save(fig, "ibd_genome_%s_vs_%s" % (mild, sev), "%s vs %s (%s): IBD segments and evidence genes" % (mild, sev, fam),
               "Grey = no sharing call (excluded chromosome, no informative sites, or different parent phase blocks).")


def fig_regions(R, cand, rep, bg):
    fig, axes = plt.subplots(1, 2, figsize=(14, 5), gridspec_kw={"width_ratios": [1.3, 1]})
    ax = axes[0]
    if cand is None or not len(cand):
        S.empty_note(ax, "no <mild>.mild.vcf files (supporting variants)")
    else:
        t = pd.crosstab(cand["region"], cand["reason"]).reindex([r for r in REGION_ORDER if r in set(cand["region"])])
        reasons = [r for r in REASONS if r in t.columns] + [c for c in t.columns if c not in REASONS]
        cmap = S.color_map(REASONS + [c for c in t.columns if c not in REASONS])
        left = np.zeros(len(t))
        for r in reasons:
            ax.barh(range(len(t)), t[r], left=left, color=cmap[r], height=0.6, label=r, edgecolor=S.SURFACE, linewidth=1)
            left += t[r].values
        for i, v in enumerate(left):
            ax.annotate("{:,.0f}".format(v), (v, i), xytext=(3, 0), textcoords="offset points",
                        va="center", fontsize=7, color=S.INK2)
        ax.set_yticks(range(len(t)))
        ax.set_yticklabels(t.index)
        ax.invert_yaxis()
        ax.set_xlabel("supporting variants (all mild children)")
        ax.set_title("Candidate variants: genomic region, by modifier rule")
        ax.legend(loc="lower right")
        ax.grid(axis="y", visible=False)
        R.table(t.reset_index(), "candidate_regions")

    ax = axes[1]
    if bg:
        cats = REGION_ORDER
        cand_frac = cand["region"].value_counts(normalize=True).reindex(cats).fillna(0) if cand is not None else None
        bg_tot = Counter()
        for c in bg.values():
            bg_tot.update(c)
        n = sum(bg_tot.values())
        bg_frac = pd.Series({k: bg_tot[k] / n for k in cats})
        y = np.arange(len(cats))
        ax.barh(y - 0.2, bg_frac.values * 100, height=0.38, color=S.NEUTRAL, label="all variants (snpEff VCFs)")
        if cand_frac is not None:
            ax.barh(y + 0.2, cand_frac.values * 100, height=0.38, color=S.SERIES[0], label="candidate variants")
        ax.set_yticks(y)
        ax.set_yticklabels(cats)
        ax.invert_yaxis()
        ax.set_xlabel("% of variants")
        ax.set_title("Candidates vs genome-wide background")
        ax.legend(loc="lower right")
        ax.grid(axis="y", visible=False)
        R.table(pd.DataFrame({"region": cats, "background_frac": bg_frac.values,
                              "candidate_frac": cand_frac.values if cand_frac is not None else np.nan}),
                "region_vs_background")
    elif cand is not None and len(cand):
        t = pd.crosstab(cand["mild"], cand["region"], normalize="index") * 100
        cats = [r for r in REGION_ORDER if r in t.columns]
        rc = S.color_map(REGION_ORDER)
        left = np.zeros(len(t))
        for c in cats:
            ax.barh(range(len(t)), t[c], left=left, color=rc[c], height=0.6, label=c,
                    edgecolor=S.SURFACE, linewidth=1)
            left += t[c].values
        ax.set_yticks(range(len(t)))
        ax.set_yticklabels(t.index)
        ax.set_xlim(0, 100)
        ax.set_xlabel("% of the mild child's supporting variants")
        ax.set_title("Region mix per mild child")
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=3, fontsize=7)
        ax.grid(axis="y", visible=False)
    else:
        S.empty_note(ax, "run with --background for a genome-wide comparison")
    R.save(fig, "regions", "Where the evidence lies",
           "Region = most severe snpEff effect of the variant (SV gene/exon loss > CDS > splice > UTR > "
           "non-coding exon > intron > up/downstream > intergenic).")


def fig_svs(R, svs, modvars):
    fig, axes = plt.subplots(2, 2, figsize=(15, 10))
    fig.subplots_adjust(hspace=0.55, wspace=0.3)
    if svs is None or not len(svs):
        for a in axes.flat:
            S.empty_note(a, "no SVs found in 06_variants/consolidated/*.master.vcf")
        R.save(fig, "svs", "Structural variants")
        return
    types = [t for t in SV_TYPES if t in set(svs["svtype"])] + sorted(set(svs["svtype"]) - set(SV_TYPES))
    cmap = S.color_map(types)
    ax = axes[0, 0]
    t = pd.crosstab(svs["sample"], svs["svtype"]).reindex(columns=types).fillna(0)
    bottom = np.zeros(len(t))
    for ty in types:
        ax.bar(range(len(t)), t[ty], bottom=bottom, color=cmap[ty], label=ty, width=0.65,
               edgecolor=S.SURFACE, linewidth=1)
        bottom += t[ty].values
    for i, v in enumerate(bottom):
        ax.annotate("{:,.0f}".format(v), (i, v), xytext=(0, 2), textcoords="offset points",
                    ha="center", fontsize=7, color=S.INK2)
    ax.set_xticks(range(len(t)))
    ax.set_xticklabels(t.index, rotation=30, ha="right")
    ax.set_ylabel("SVs")
    ax.set_title("SVs per sample by type")
    ax.set_ylim(0, bottom.max() * 1.1)
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=7)
    R.table(t.reset_index(), "sv_counts")

    ax = axes[0, 1]
    sz = svs[svs["size"] > 0]
    if len(sz):
        bins = np.logspace(np.log10(max(sz["size"].min(), 30)), np.log10(sz["size"].max() + 1), 60)
        for ty in types:
            v = sz.loc[sz["svtype"] == ty, "size"]
            if len(v):
                ax.hist(v, bins=bins, histtype="step", linewidth=2, color=cmap[ty], label="%s (n=%d)" % (ty, len(v)))
        ax.set_xscale("log")
        ax.set_xlabel("SV size (bp)")
        ax.set_ylabel("SVs (all samples)")
        ax.axvline(300, color=S.AXIS, linewidth=1, linestyle="--")
        ax.annotate("Alu ~300 bp", (300, ax.get_ylim()[1] * 0.95), xytext=(3, 0), textcoords="offset points",
                    fontsize=7, color=S.INK2)
        ax.set_title("SV size distribution")
        ax.legend()
    else:
        S.empty_note(ax, "no SV sizes")

    ax = axes[1, 0]
    o = svs.copy()
    o.loc[o["de_novo"], "origin"] = "de novo"
    o = o[o["origin"] != "."]
    if len(o):
        t = pd.crosstab(o["sample"], o["origin"], normalize="index") * 100
        order = [c for c in ("paternal", "maternal", "both", "de novo", "unknown") if c in t.columns]
        ocol = {"paternal": S.SERIES[0], "maternal": S.SERIES[1], "both": S.SERIES[2],
                "de novo": S.SERIES[7], "unknown": S.NEUTRAL}
        left = np.zeros(len(t))
        for c in order:
            ax.barh(range(len(t)), t[c], left=left, color=ocol[c], height=0.6, label=c,
                    edgecolor=S.SURFACE, linewidth=1)
            left += t[c].values
        ax.set_yticks(range(len(t)))
        ax.set_yticklabels(t.index)
        ax.set_xlabel("% of the child's SVs")
        ax.set_xlim(0, 100)
        ax.set_title("SV parent of origin (children)")
        ax.legend(loc="lower right", ncol=len(order), bbox_to_anchor=(1, -0.32))
        ax.grid(axis="y", visible=False)
        R.table(t.reset_index(), "sv_origin_pct")
    else:
        S.empty_note(ax, "no ORIGIN on SVs (trio mode off?)")

    ax = axes[1, 1]
    if modvars is None or not len(modvars):
        S.empty_note(ax, "no modifier_variants tables")
    else:
        mv = modvars[modvars["svtype"].fillna(".") != "."]
        if not len(mv):
            S.empty_note(ax, "no SVs among the candidate variants")
        else:
            t = pd.crosstab(mv["svtype"], mv["reason"])
            reasons = [r for r in REASONS if r in t.columns]
            rc = S.color_map(REASONS)
            x = np.arange(len(t))
            w = 0.8 / max(len(reasons), 1)
            for i, r in enumerate(reasons):
                bars = ax.bar(x + i * w - 0.4 + w / 2, t[r], width=w * 0.92, color=rc[r], label=r)
                S.bar_end_labels(ax, bars)
            ax.set_xticks(x)
            ax.set_xticklabels(t.index)
            ax.set_ylabel("(gene, SV) rows")
            ax.set_title("SVs among the candidate variants")
            ax.legend()
            R.table(t.reset_index(), "candidate_svs")
    R.save(fig, "svs", "Structural variants",
           "From the consolidated master VCFs (Sniffles, phased by longphase). Sizes: SVLEN, else END - POS, "
           "else ALT length for sequence-resolved insertions.")


def read_fai(path):
    if not path:
        return None
    out = []
    with open(path) as fh:
        for line in fh:
            x = line.split("\t")
            out.append((x[0], int(x[1])))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results", help="pipeline results directory (--results)")
    ap.add_argument("-o", "--outdir", default=None, help="default: <results>/summary_plots/modifier")
    ap.add_argument("--fai", help="reference .fai, for chromosome lengths in the IBD genome view")
    ap.add_argument("--cnv-labels", type=int, default=12,
                    help="name the differing genes in the CNV scatter when a pair has at most this many")
    ap.add_argument("--background", action="store_true",
                    help="also read 06_variants/snpeff_af/*.snpeff.af.vcf.gz for genome-wide region counts (slow)")
    ap.add_argument("--background-max-records", type=int, default=0,
                    help="with --background: stop after this many records per sample (0 = all)")
    args = ap.parse_args()

    res = args.results
    out = args.outdir or os.path.join(res, "summary_plots", "modifier")
    S.setup()
    M = os.path.join(res, "10_modifier_analysis")
    ev = read_tsv(os.path.join(M, "cohort.modifier_evidence.tsv"))
    rank = read_tsv(os.path.join(M, "cohort.modifier_gene_ranking.tsv"))
    poo = read_tsv(os.path.join(M, "cohort.parent_of_origin.tsv"))
    passing = read_tsv(os.path.join(M, "variants", "cohort.passing_genes.tsv"))
    rec = read_tsv(os.path.join(M, "variants", "cohort.gene_recurrence.tsv"))
    cnv = read_tsv(os.path.join(M, "cnv", "cohort.cnv_mild_vs_severe.tsv"))
    gene_cn = read_tsv(os.path.join(M, "cnv", "cohort.cnv_gene_cn.tsv"))
    rep = read_tsv(os.path.join(M, "repeat_expansion", "cohort.repeat_mild_vs_severe.tsv"))
    meth_f = S.find(M, "methylation/*flagged*.tsv")
    meth = read_tsv(meth_f[0]) if meth_f else None
    ibd = read_tsv(os.path.join(res, "07_haplotypes", "sharing", "cohort.sib_ibd_segments.tsv"))

    mv_files = S.find(M, "variants/families/**/*.modifier_variants.tsv.gz")
    modvars = pd.concat([pd.read_csv(f, sep="\t", dtype=str, usecols=lambda c: c in (
        "family", "mild", "gene", "reason", "chrom", "pos", "svtype", "zygosity", "origin")) for f in mv_files],
        ignore_index=True) if mv_files else None
    mild_vcfs = S.find(M, "variants/families/**/*.mild.vcf.gz", "variants/families/**/*.mild.vcf")
    cand = candidate_regions(mild_vcfs) if mild_vcfs else None
    svs = read_svs(S.find(res, "06_variants/consolidated/*.master.vcf", "06_variants/consolidated/*.master.vcf.gz"))
    bg = None
    if args.background:
        bg = background_regions(S.find(res, "06_variants/snpeff_af/*.snpeff.af.vcf.gz"), args.background_max_records)

    S.log(TAG, "evidence rows %s, ranked genes %s, mild VCFs %d, SV records %d" % (
        len(ev) if ev is not None else 0, len(rank) if rank is not None else 0, len(mild_vcfs), len(svs)))

    R = S.Report(out, "modifier")
    fig_evidence_overview(R, ev)
    fig_variants_cnv_repeats(R, passing, cnv, rep, meth)
    fig_cnv_scatter(R, cnv, gene_cn, args.cnv_labels)
    fig_candidate_genes(R, passing, rec, rank)
    fig_ibd(R, ev, poo)
    fig_ibd_genome(R, ev, ibd, read_fai(args.fai))
    fig_regions(R, cand, rep, bg)
    fig_svs(R, svs, modvars)
    n = R.close()
    S.log(TAG, "%d figures -> %s (modifier.pdf, png/, tables/)" % (n, out))


if __name__ == "__main__":
    main()
