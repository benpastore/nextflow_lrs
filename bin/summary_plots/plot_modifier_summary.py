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
  Families stay apart everywhere: colour = family on shared axes (shades for
  several pairs in one family), else one panel per family.
  2  variants / copy number / repeats, per mild x severe pair
     + CNV scatter: mild CN (y) vs severe CN (x) per pair, differing genes highlighted
  3  candidate genes: passing genes per mild child, recurrence (1 / 2 / ... mild
     children), ranking, and the top-ranked genes
  4  evidence by IBD state of the sib pair at the gene, + parent of origin
  5  one genome view per pair: IBD segments with the evidence genes on top
  6  genomic region of the candidate variants (CDS / splice / UTR / intron /
     up-downstream / intergenic ...), per modifier rule; with --background,
     against every variant in the snpEff VCFs
  7  SVs per family: per-sample type counts, parent of origin, SVs among candidates;
     SV sizes per type with one line per family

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
RULE_LABEL = {"homozygous": "homozygous", "compound_het": "compound\nhet", "regulatory": "regulatory",
              "any rule": "any rule"}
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


def variant_class(ref, alt, info):
    """SNV / indel / SV from REF, ALT and INFO (SVTYPE or a symbolic ALT = SV)."""
    alts = alt.split(",")
    if "SVTYPE=" in info or any(a.startswith("<") or "[" in a or "]" in a for a in alts):
        return "SV"
    if len(ref) == 1 and all(len(a) == 1 for a in alts):
        return "SNV"
    if any(abs(len(a) - len(ref)) >= 50 for a in alts):
        return "SV"
    return "indel"


def candidate_regions(vcfs):
    """One row per (supporting variant, rule) in the mild VCFs:
    mild, reason, region, class (SNV / indel / SV), chrom, pos."""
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
                cls = variant_class(x[3], x[4], x[7])
                pos = int(x[1])
                reasons = {r.split(":")[-1] for r in info.get("MOD_REASON", "").split(",") if r}
                for r in reasons or {"."}:
                    rows.append((mild, r, region, cls, x[0], pos))
    return pd.DataFrame(rows, columns=["mild", "reason", "region", "class", "chrom", "pos"])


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
                    if size <= 1:
                        size = np.nan        # e.g. a symbolic <INS> with END = POS and no SVLEN
                rows.append((s, x[0], pos, t, size, info.get("ORIGIN", "."),
                             "DE_NOVO" in info, info.get("NUM_CALLERS", ".")))
    return pd.DataFrame(rows, columns=["sample", "chrom", "pos", "svtype", "size", "origin", "de_novo", "n_callers"])




# ------------------------------------------------------------------ family helpers
#
# Families never share a colour: on a shared axis each family (and each of its
# mild x severe pairs, in shades of the family colour) gets its own colour; when
# colour encodes something else (rule, IBD state, SV type), one panel per family.

def pairs_of(F, df, mild="mild", severe="severe", family="family"):
    """[(family, mild, severe)] in family order."""
    if df is None or not len(df):
        return []
    fams = df[family] if family in df.columns else df[mild].map(F.of)
    out = sorted({(f if f in F.ids else F.of(m), m, s) for f, m, s in zip(fams, df[mild], df[severe])},
                 key=lambda t: (F.index(t[0]), t[1], t[2]))
    return out


def pair_colors(F, pairs):
    """{(mild, severe): colour}: the family colour, in shades when a family has several pairs."""
    out = {}
    for f in dict.fromkeys(p[0] for p in pairs):
        ps = [p for p in pairs if p[0] == f]
        for p, c in zip(ps, S.shades(F.color(f), len(ps))):
            out[(p[1], p[2])] = c
    return out


def pair_label(F, p, sep=" vs "):
    return "%s: %s%s%s" % (F.label(p[0]), p[1], sep, p[2])


def family_rows(F, fams):
    return [f for f in F.ids + [S.UNASSIGNED] if f in set(fams)]


# ------------------------------------------------------------------ figures

def fig_evidence_overview(R, F, ev):
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.8), gridspec_kw={"width_ratios": [1.1, 1]})
    fig.subplots_adjust(wspace=0.45)
    if ev is None:
        S.empty_note(axes[0], "no cohort.modifier_evidence.tsv")
        S.empty_note(axes[1], "")
        R.save(fig, "evidence_overview", "Modifier evidence overview")
        return
    pairs = pairs_of(F, ev)
    pc = pair_colors(F, pairs)
    ax = axes[0]
    series, rows = [], []
    for p in pairs:
        e = ev[(ev["mild"] == p[1]) & (ev["severe"] == p[2])]
        vals = [int(e["evidence_types"].fillna("").str.contains(t).sum()) for t in EVIDENCE_TYPES]
        series.append((pair_label(F, p), vals, pc[(p[1], p[2])], None))
        rows += [(F.label(p[0]), p[1], p[2], t, v) for t, v in zip(EVIDENCE_TYPES, vals)]
    S.grouped_bars(ax, EVIDENCE_TYPES, series)
    ax.set_ylabel("genes with evidence")
    ax.set_title("Genes with each evidence type")
    ax.set_ylim(0, ax.get_ylim()[1] * 1.12)
    ax.legend(loc="upper right", fontsize=7)

    ax = axes[1]
    combos = ev["evidence_types"].fillna("").value_counts().index.tolist()[::-1]
    series = []
    for p in pairs:
        e = ev[(ev["mild"] == p[1]) & (ev["severe"] == p[2])]
        vc = e["evidence_types"].fillna("").value_counts()
        series.append((pair_label(F, p), [int(vc.get(c, 0)) for c in combos], pc[(p[1], p[2])], None))
    S.grouped_bars(ax, [c.replace(",", " + ") for c in combos], series, horizontal=True)
    ax.set_xlabel("genes")
    ax.set_title("Evidence type combinations")
    ax.set_xlim(0, ax.get_xlim()[1] * 1.15)
    R.table(pd.DataFrame(rows, columns=["family", "mild", "severe", "evidence_type", "n_genes"]), "evidence_by_type")
    R.save(fig, "evidence_overview", "Modifier evidence overview",
           "Each (mild, severe, gene) row counts once per evidence type it carries. Colour = family.")


def fig_variants_cnv_repeats(R, F, passing, cnv, rep, meth):
    fig, axes = plt.subplots(2, 3, figsize=(18, 10))
    fig.subplots_adjust(wspace=0.4, hspace=0.5)

    # passing genes per rule, one bar per mild x severe pair
    ax = axes[0, 0]
    if passing is None:
        S.empty_note(ax, "no cohort.passing_genes.tsv")
    else:
        pairs = pairs_of(F, passing)
        pc = pair_colors(F, pairs)
        rows, series = [], []
        for p in pairs:
            d = passing[(passing["mild"] == p[1]) & (passing["severe"] == p[2])]
            vals = [int(d["reasons"].fillna("").str.contains(r).sum()) for r in REASONS]
            series.append((pair_label(F, p), vals, pc[(p[1], p[2])], None))
            rows += [(F.label(p[0]), p[1], r, v) for r, v in zip(REASONS, vals)]
        S.grouped_bars(ax, [RULE_LABEL[r] for r in REASONS], series)
        ax.set_ylabel("passing genes")
        ax.set_title("Small variants + SVs: passing genes per rule")
        ax.set_ylim(0, ax.get_ylim()[1] * 1.15)
        ax.legend(loc="upper left", fontsize=7)
        R.table(pd.DataFrame(rows, columns=["family", "mild", "rule", "n_genes"]), "passing_genes_by_rule")

    # direction of the differences, one bar per pair
    for ax, df, what, unit, stem in ((axes[0, 1], cnv, "Copy number (Spectre)", "genes", "cnv"),
                                     (axes[1, 1], rep, "Repeats (Straglr)", "loci", "repeat")):
        if df is None:
            S.empty_note(ax, "no %s mild vs severe table" % stem)
            continue
        pairs = pairs_of(F, df, "MILD_SAMPLE", "SEVERE_SAMPLE")
        pc = pair_colors(F, pairs)
        dirs = sorted(df["DIRECTION"].dropna().unique())
        series, rows = [], []
        for p in pairs:
            d = df[(df["MILD_SAMPLE"] == p[1]) & (df["SEVERE_SAMPLE"] == p[2])]
            vals = [int((d["DIRECTION"] == k).sum()) for k in dirs]
            series.append((pair_label(F, p), vals, pc[(p[1], p[2])], None))
            rows += [(F.label(p[0]), p[1], p[2], k, v) for k, v in zip(dirs, vals)]
        S.grouped_bars(ax, [k.replace("_", " ") for k in dirs], series, horizontal=True)
        ax.set_xlabel(unit)
        ax.set_xlim(0, ax.get_xlim()[1] * 1.15)
        ax.set_title("%s: mild vs severe differences" % what)
        ax.invert_yaxis()
        R.table(pd.DataFrame(rows, columns=["family", "mild", "severe", "direction", "n"]), "%s_direction_by_pair" % stem)

    # size of the differences, per pair
    ax = axes[0, 2]
    if cnv is None:
        S.empty_note(ax, "no data")
    else:
        pairs = pairs_of(F, cnv, "MILD_SAMPLE", "SEVERE_SAMPLE")
        pc = pair_colors(F, pairs)
        v = num(cnv["DELTA_CN"])
        ks = sorted(int(k) for k in v.dropna().unique())
        series = []
        for p in pairs:
            d = num(cnv.loc[(cnv["MILD_SAMPLE"] == p[1]) & (cnv["SEVERE_SAMPLE"] == p[2]), "DELTA_CN"])
            series.append((pair_label(F, p), [int((d == k).sum()) for k in ks], pc[(p[1], p[2])], None))
        S.grouped_bars(ax, [("%+d" % k) for k in ks], series, labels=len(ks) * len(series) <= 24)
        ax.set_xlabel("mild CN - severe CN")
        ax.set_ylabel("genes")
        ax.set_title("Copy number difference")
        ax.set_ylim(0, ax.get_ylim()[1] * 1.3)
        ax.legend(loc="upper left", fontsize=7)
        R.table(pd.DataFrame([(F.label(p[0]), p[1], p[2], k, s[1][i]) for p, s in zip(pairs, series)
                              for i, k in enumerate(ks)], columns=["family", "mild", "severe", "delta_cn", "n_genes"]),
                "cnv_delta_by_pair")

    ax = axes[1, 2]
    if rep is None:
        S.empty_note(ax, "no data")
    else:
        pairs = pairs_of(F, rep, "MILD_SAMPLE", "SEVERE_SAMPLE")
        pc = pair_colors(F, pairs)
        v = num(rep["DELTA_COPIES"]).dropna()
        lim = max(np.percentile(np.abs(v), 99), 1) if len(v) else 1
        bins = np.linspace(-lim, lim, 61)
        xl = "mild - severe repeat copies"
        for p in pairs:
            d = num(rep.loc[(rep["MILD_SAMPLE"] == p[1]) & (rep["SEVERE_SAMPLE"] == p[2]), "DELTA_COPIES"]).dropna()
            ax.hist(np.clip(d, -lim, lim), bins=bins, histtype="step", linewidth=1.8, color=pc[(p[1], p[2])],
                    label="%s (n=%d)" % (pair_label(F, p), len(d)))
        if (np.abs(v) > lim).any():
            xl += "\n(beyond +/-%.0f, the 99th percentile, piled at the edges)" % lim
        ax.axvline(0, color=S.AXIS, linewidth=1)
        ax.set_yscale("log")
        ax.set_ylim(top=ax.get_ylim()[1] * 30)
        ax.set_ylabel("loci")
        ax.set_xlabel(xl)
        ax.set_title("Repeat length difference")
        ax.legend(loc="upper left", fontsize=7)

    # where the differing repeat loci are (or methylation flags), per pair
    ax = axes[1, 0]
    if rep is not None and "feature" in rep.columns:
        r = rep.copy()
        r["feature"] = r["feature"].replace("", np.nan).fillna("intergenic")
        feats = r["feature"].value_counts().index.tolist()
        pairs = pairs_of(F, r, "MILD_SAMPLE", "SEVERE_SAMPLE")
        pc = pair_colors(F, pairs)
        series, rows = [], []
        for p in pairs:
            vc = r[(r["MILD_SAMPLE"] == p[1]) & (r["SEVERE_SAMPLE"] == p[2])]["feature"].value_counts()
            series.append((pair_label(F, p), [int(vc.get(k, 0)) for k in feats], pc[(p[1], p[2])], None))
            rows += [(F.label(p[0]), p[1], p[2], k, int(vc.get(k, 0))) for k in feats]
        S.grouped_bars(ax, feats, series, horizontal=True)
        ax.invert_yaxis()
        ax.set_xlabel("differing repeat loci")
        ax.set_xlim(0, ax.get_xlim()[1] * 1.15)
        ax.set_title("Repeats: where the differing loci are")
        R.table(pd.DataFrame(rows, columns=["family", "mild", "severe", "feature", "n_loci"]), "repeat_feature")
    elif meth is not None and "meth_flag" in meth.columns:
        m = meth.copy()
        m["flag"] = m["meth_flag"].fillna(".")
        m = m.assign(flag=m["flag"].str.split(";")).explode("flag")
        flags = m["flag"].value_counts().index.tolist()
        mild_col = "mild" if "mild" in m.columns else m.columns[0]
        fams = family_rows(F, m[mild_col].map(F.of))
        series = [(F.label(f), [int(((m[mild_col].map(F.of) == f) & (m["flag"] == k)).sum()) for k in flags],
                   F.color(f), None) for f in fams]
        S.grouped_bars(ax, flags, series, horizontal=True)
        ax.set_title("Promoter methylation flags")
    else:
        S.empty_note(ax, "no repeat feature annotation")
    note = "Colour = family (shades = several pairs in one family). Methylation: %s." % (
        "%d flagged (pair, gene) rows" % len(meth) if meth is not None else "not run")
    R.save(fig, "variants_cnv_repeats", "Variants, copy number and repeats", note)


def fig_cnv_scatter(R, F, cnv, gene_cn, max_labels):
    """Mild CN (y) vs severe CN (x), one panel per pair: every gene with CN != 2 in
    a child (cohort.cnv_gene_cn.tsv) in grey, the genes that differ
    (cohort.cnv_mild_vs_severe.tsv) by direction. One family per panel."""
    if cnv is None:
        return
    pairs = pairs_of(F, cnv, "MILD_SAMPLE", "SEVERE_SAMPLE")
    if not pairs:
        return
    cols = {}
    if gene_cn is not None:
        for c in gene_cn.columns[4:]:
            cols[c.split(":")[0]] = c
    ncol = min(3, len(pairs))
    nrow = int(np.ceil(len(pairs) / float(ncol)))
    fig, axes = plt.subplots(nrow, ncol, figsize=(5.8 * ncol, 5.6 * nrow), squeeze=False)
    rng = np.random.RandomState(0)
    out = []
    for ax, (f, m, sv) in zip(axes.flat, pairs):
        # mild higher = family colour circles, mild lower = black triangles (one family per panel)
        dcol = {"mild_higher": F.color(f), "mild_lower": S.INK}
        dlab = {"mild_higher": "mild CN higher", "mild_lower": "mild CN lower"}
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
        for k, mk in (("mild_higher", "o"), ("mild_lower", "v")):
            t = d[d["DIRECTION"] == k]
            ax.scatter(t["jx"], t["jy"], s=18, marker=mk, color=dcol[k], edgecolor=S.SURFACE, linewidth=0.5,
                       label="%s (n=%d)" % (dlab[k], len(t)), zorder=3)
        hi = int(max(d["x"].max(), d["y"].max(), 3)) if len(d) else 3
        ax.plot([-0.5, hi + 0.5], [-0.5, hi + 0.5], color=S.AXIS, linewidth=1, linestyle="--", zorder=1)
        for (x, y), n in d.groupby(["x", "y"]).size().items():
            ax.annotate("n=%d" % n, (x + 0.48, y + 0.30), fontsize=6.5, color=S.INK2, ha="right", va="bottom",
                        bbox=dict(boxstyle="square,pad=0.1", facecolor=S.SURFACE, edgecolor="none", alpha=0.8),
                        zorder=4)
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
        ax.set_title("%s: %s vs %s" % (F.label(f), m, sv))
        ax.legend(loc="upper left", fontsize=7)
        d.insert(0, "pair", "%s vs %s" % (m, sv))
        d.insert(0, "family", F.label(f))
        out.append(d[["family", "pair", "GENE", "x", "y", "DIRECTION"]].rename(
            columns={"x": "severe_CN", "y": "mild_CN"}))
    for ax in axes.flat[len(pairs):]:
        ax.set_visible(False)
    R.table(pd.concat(out, ignore_index=True), "cnv_mild_vs_severe_points")
    R.save(fig, "cnv_scatter", "Copy number: mild vs severe sib",
           "Genes with CN != 2 in any child (Spectre). One panel per mild x severe pair (one family each). Points "
           "jittered around whole-number CNs; the number in each cell is its gene count. Above the diagonal = mild "
           "has more copies (family colour, circles); below = mild has fewer (black, triangles).")


def fig_candidate_genes(R, F, passing, rec, rank, ev):
    fig, axes = plt.subplots(1, 3, figsize=(18, 6.2), gridspec_kw={"width_ratios": [1.1, 1, 1.5]})
    fig.subplots_adjust(wspace=0.38)

    # passing genes: in one family only (per family) or in >= 2 families
    ax = axes[0]
    if passing is None:
        S.empty_note(ax, "no cohort.passing_genes.tsv")
    else:
        p = passing.copy()
        p["fam"] = [f if f in F.ids else F.of(m) for f, m in zip(p.get("family", p["mild"]), p["mild"])]
        cats = ["any rule"] + REASONS
        fams = family_rows(F, p["fam"])
        rows = []
        counts = {f: [] for f in fams}
        shared = []
        for c in cats:
            sub = p if c == "any rule" else p[p["reasons"].fillna("").str.contains(c)]
            gf = sub.groupby("gene")["fam"].agg(lambda s: frozenset(s))
            for f in fams:
                counts[f].append(int(sum(1 for v in gf if v == frozenset([f]))))
            shared.append(int(sum(1 for v in gf if len(v) > 1)))
            rows += [(c, F.label(f), counts[f][-1]) for f in fams] + [(c, ">= 2 families", shared[-1])]
        series = [("%s only" % F.label(f), counts[f], F.color(f), None) for f in fams]
        if len(fams) > 1:
            series.append((">= 2 families", shared, S.INK2, None))
        S.grouped_bars(ax, [RULE_LABEL.get(c, c) for c in cats], series)
        ax.set_ylabel("candidate genes")
        ax.set_ylim(0, ax.get_ylim()[1] * 1.15)
        ax.set_title("Candidate genes: one family or shared")
        ax.legend(loc="upper left", fontsize=7)
        R.table(pd.DataFrame(rows, columns=["rule", "families", "n_genes"]), "gene_recurrence")

    # genes by number of evidence types, per pair
    ax = axes[1]
    if ev is None:
        S.empty_note(ax, "no cohort.modifier_evidence.tsv")
    else:
        pairs = pairs_of(F, ev)
        pc = pair_colors(F, pairs)
        n = num(ev["n_evidence_types"]).fillna(0).astype(int)
        ks = sorted(n.unique())
        series = []
        for p in pairs:
            k = (ev["mild"] == p[1]) & (ev["severe"] == p[2])
            series.append((pair_label(F, p), [int(((n == v) & k).sum()) for v in ks], pc[(p[1], p[2])], None))
        S.grouped_bars(ax, [str(v) for v in ks], series)
        ax.set_xlabel("evidence types at the gene")
        ax.set_ylabel("genes")
        ax.set_ylim(0, ax.get_ylim()[1] * 1.15)
        ax.set_title("Genes by number of evidence types")
        ax.legend(loc="upper right", fontsize=7)

    # top-ranked genes: which evidence each family has
    ax = axes[2]
    if rank is None or ev is None:
        S.empty_note(ax, "needs cohort.modifier_gene_ranking.tsv + cohort.modifier_evidence.tsv")
    else:
        top = rank.head(30).iloc[::-1].reset_index(drop=True)
        e = ev.copy()
        e["fam"] = [f if f in F.ids else F.of(m) for f, m in zip(e.get("family", e["mild"]), e["mild"])]
        fams = family_rows(F, e["fam"])
        nf = max(len(fams), 1)
        off = {f: (i - (nf - 1) / 2.0) * (0.7 / nf) for i, f in enumerate(fams)}
        ev_by = e[e["gene"].isin(set(top["gene"]))].groupby(["gene", "fam"])["evidence_types"].agg(
            lambda s: set(",".join(s.fillna("")).split(",")))
        for f in fams:
            xs, ys = [], []
            for i, g in enumerate(top["gene"]):
                types = ev_by.get((g, f), set())
                for j, t in enumerate(EVIDENCE_TYPES):
                    if t in types:
                        xs.append(j + off[f])
                        ys.append(i)
            ax.scatter(xs, ys, s=34, color=F.color(f), edgecolor=S.SURFACE, linewidth=1, zorder=3, label=F.label(f))
        for i, (_, r) in enumerate(top.iterrows()):
            lab = "%s fam., %s pair(s)" % (r["n_families"], r["n_pairs"])
            if "length_adjusted_score" in r and str(r.get("gene_length", ".")) not in (".", "nan"):
                lab += ", %.0f kb, score %.1f" % (float(r["gene_length"]) / 1e3, float(r["length_adjusted_score"]))
            ax.text(len(EVIDENCE_TYPES) - 0.35, i, lab, va="center", fontsize=7, color=S.INK2)
        ax.set_yticks(range(len(top)))
        ax.set_yticklabels(top["gene"], fontsize=7)
        ax.set_xticks(range(len(EVIDENCE_TYPES)))
        ax.set_xticklabels(EVIDENCE_TYPES)
        ax.set_xlim(-0.6, len(EVIDENCE_TYPES) + 1.6)
        ax.set_title("Top %d ranked genes: evidence per family" % len(top))
        ax.grid(axis="y", visible=False)
        ax.legend(loc="upper center", bbox_to_anchor=(0.4, -0.07), ncol=nf, fontsize=7)
    R.save(fig, "candidate_genes", "Candidate genes",
           "Colour = family. 'Shared' = the gene passes in the mild child of >= 2 families (cohort.passing_genes.tsv). "
           "Ranking from cohort.modifier_gene_ranking.tsv.")


def _seq_cmap():
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("seq", ["#f3f8fe"] + S.SEQ)


def fig_ibd(R, F, ev, poo, ibd):
    fig, axes = plt.subplots(1, 3, figsize=(17, 5.4))
    fig.subplots_adjust(wspace=0.35)
    if ev is None:
        for a in axes:
            S.empty_note(a, "no cohort.modifier_evidence.tsv")
        R.save(fig, "evidence_by_ibd", "Evidence by IBD state")
        return
    ev = ev.copy()
    ev["ibd"] = ev["ibd"].fillna(".").replace("", ".")
    pairs = pairs_of(F, ev)
    pc = pair_colors(F, pairs)

    # share of each pair's evidence genes per IBD state (bars) vs share of the genome (black ticks)
    ax = axes[0]
    states = S.IBD_ORDER
    labels = ["IBD0\n(no copy)", "IBD1\n(one copy)", "IBD2\n(both copies)", "unknown"]
    series, rows = [], []
    genome = {}
    for p in pairs:
        e = ev[(ev["mild"] == p[1]) & (ev["severe"] == p[2])]
        vals = [100.0 * (e["ibd"] == s).mean() if len(e) else 0 for s in states]
        series.append((pair_label(F, p), vals, pc[(p[1], p[2])], None))
        if ibd is not None:
            seg = ibd[(ibd["mild"] == p[1]) & (ibd["severe"] == p[2])]
            bp = (num(seg["end"]) - num(seg["start"])).groupby(seg["ibd"].fillna(".").replace("", ".")).sum()
            genome[p] = [100.0 * bp.get(s, 0) / bp.sum() if bp.sum() else np.nan for s in states]
        rows += [(F.label(p[0]), p[1], p[2], s, v, genome.get(p, [np.nan] * 4)[i]) for i, (s, v) in enumerate(zip(states, vals))]
    bars = S.grouped_bars(ax, labels, series, fmt="{:.0f}%")
    for (lab, _, _, _), bs, p in zip(series, bars, pairs):
        if p in genome:
            for b, g in zip(bs, genome[p]):
                if not np.isnan(g):
                    ax.plot([b.get_x(), b.get_x() + b.get_width()], [g, g], color=S.INK, linewidth=2, zorder=4)
    ax.plot([], [], color=S.INK, linewidth=2, label="share of the scanned genome")
    ax.set_ylabel("% of the pair's evidence genes")
    ax.set_title("Evidence vs genome by sib IBD state")
    ax.set_ylim(0, 100)
    ax.legend(loc="upper left", fontsize=7)
    R.table(pd.DataFrame(rows, columns=["family", "mild", "severe", "ibd", "pct_evidence_genes", "pct_genome"]),
            "evidence_by_ibd")

    # can the difference be inherited?
    ax = axes[1]
    cats = ["yes", "no", "unknown"]
    lab = {"yes": "yes\n(IBD0/IBD1)", "no": "no\n(IBD2: same DNA)", "unknown": "unknown"}
    series = []
    for p in pairs:
        e = ev[(ev["mild"] == p[1]) & (ev["severe"] == p[2])]["difference_inherited"].fillna("unknown")
        series.append((pair_label(F, p), [int((e == c).sum()) for c in cats], pc[(p[1], p[2])], None))
    S.grouped_bars(ax, [lab[c] for c in cats], series)
    ax.set_ylabel("genes")
    ax.set_ylim(0, ax.get_ylim()[1] * 1.15)
    ax.set_title("Can the difference be inherited?")
    ax.legend(loc="upper right", fontsize=7)

    # parent of origin of the candidate variants, per mild child
    ax = axes[2]
    if poo is None:
        S.empty_note(ax, "no cohort.parent_of_origin.tsv")
    else:
        poo = poo[poo["mild"] != "cohort"].copy()
        poo = poo.set_index("mild").reindex(F.sort(poo["mild"])).reset_index()
        x = np.arange(len(poo))
        fams = [F.of(m) for m in poo["mild"]]
        pa, ma = num(poo["n_paternal"]).values, num(poo["n_maternal"]).values
        b1 = ax.bar(x - 0.2, pa, width=0.38, color=[F.color(f) for f in fams], edgecolor=S.SURFACE)
        b2 = ax.bar(x + 0.2, ma, width=0.38, color=[F.light(f) for f in fams], hatch=S.HATCH, edgecolor=S.SURFACE)
        S.bar_end_labels(ax, list(b1) + list(b2))
        ax.set_xticks(x)
        ax.set_xticklabels(["%s\n(%s)" % (m, F.label(f)) for m, f in zip(poo["mild"], fams)])
        ax.set_ylabel("candidate variants")
        ax.set_ylim(0, ax.get_ylim()[1] * 1.12)
        ax.set_title("Parent of origin of candidate variants")
        ax.legend(handles=F.handles(family_rows(F, fams)) + S.role_handles("paternal copy", "maternal copy"),
                  loc="upper right", fontsize=7)
    R.save(fig, "evidence_by_ibd", "Evidence by IBD state",
           "Colour = family. Left: if the differences were inherited signal, few would fall in IBD2 (the sibs carry the "
           "same DNA there); bars tracking the black genome share mean the differences behave like calling noise. "
           "IBD from 07_haplotypes/sharing.")


def fig_ibd_genome(R, F, ev, ibd, fai):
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
        R.save(fig, "ibd_genome_%s_vs_%s" % (mild, sev),
               "%s: %s vs %s, IBD segments and evidence genes" % (F.label(fam), mild, sev),
               "One family per figure. Grey = no sharing call (excluded chromosome, no informative sites, or "
               "different parent phase blocks).")


def fig_regions(R, F, cand, bg, cls=None):
    """Per family: candidate variants by region and rule (one panel each), then the
    region mix of every family side by side (and the genome-wide background with
    --background). cls = one variant class only (e.g. 'SNV')."""
    stem = "regions" if cls is None else "regions_%s" % cls.lower()
    title = "Where the evidence lies" + ("" if cls is None else ": %ss only" % cls)
    if cand is not None and cls is not None:
        cand = cand[cand["class"] == cls]
    if cand is None or not len(cand):
        fig, ax = plt.subplots(figsize=(8, 4))
        S.empty_note(ax, "no <mild>.mild.vcf files (supporting variants)" if cls is None
                     else "no %s among the supporting variants" % cls)
        R.save(fig, stem, title)
        return
    cand = cand.copy()
    cand["fam"] = cand["mild"].map(F.of)
    fams = family_rows(F, cand["fam"])
    regions = [r for r in REGION_ORDER if r in set(cand["region"])]
    fig, axes = plt.subplots(1, len(fams) + 1, figsize=(6.2 * (len(fams) + 1), 5.2), sharey=True)
    fig.subplots_adjust(wspace=0.12)
    rc = S.color_map(REASONS + sorted(set(cand["reason"]) - set(REASONS)))
    rows = []
    for ax, f in zip(axes, fams):
        c = cand[cand["fam"] == f]
        t = pd.crosstab(c["region"], c["reason"]).reindex(regions).fillna(0)
        left = np.zeros(len(t))
        for r in [r for r in rc if r in t.columns]:
            ax.barh(range(len(t)), t[r], left=left, color=rc[r], height=0.6, label=r, edgecolor=S.SURFACE, linewidth=1)
            left += t[r].values
            rows += [(F.label(f), reg, r, int(v)) for reg, v in zip(t.index, t[r])]
        for i, v in enumerate(left):
            ax.annotate("{:,.0f}".format(v), (v, i), xytext=(3, 0), textcoords="offset points",
                        va="center", fontsize=7, color=S.INK2)
        ax.set_xlim(0, left.max() * 1.3 if len(left) and left.max() else 1)
        ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: "{:,.0f}".format(v)))
        ax.set_xlabel("supporting %s (%s)" % ("variants" if cls is None else cls + "s",
                                                  ", ".join(sorted(c["mild"].unique()))))
        ax.set_title("%s: region, by modifier rule" % F.label(f))
        ax.grid(axis="y", visible=False)
        ax.legend(loc="lower right", fontsize=7)
    axes[0].set_yticks(range(len(regions)))
    axes[0].set_yticklabels(regions)
    axes[0].invert_yaxis()
    R.table(pd.DataFrame(rows, columns=["family", "region", "rule", "n_variants"]),
            "candidate_regions" + ("" if cls is None else "_" + cls.lower()))

    ax = axes[-1]
    series, out = [], []
    for f in fams:
        frac = cand.loc[cand["fam"] == f, "region"].value_counts(normalize=True).reindex(regions).fillna(0) * 100
        series.append(("%s: candidates" % F.label(f), frac.values, F.color(f), None))
        out.append(("candidates", F.label(f), frac))
        if bg:
            tot = Counter()
            for s, cnt in bg.items():
                if F.of(s) == f:
                    tot.update(cnt)
            n = sum(tot.values())
            if n:
                b = pd.Series({k: 100.0 * tot[k] / n for k in regions})
                series.append(("%s: all variants" % F.label(f), b.values, F.light(f), S.HATCH))
                out.append(("background", F.label(f), b))
    S.grouped_bars(ax, regions, series, horizontal=True, labels=False)
    ax.set_xlabel("% of variants")
    ax.set_title("Region mix per family" + (" vs all variants" if bg else ""))
    ax.legend(loc="lower right", fontsize=7)
    R.table(pd.DataFrame([(k, f, reg, v) for k, f, s in out for reg, v in s.items()],
                         columns=["set", "family", "region", "pct"]),
            "region_mix" + ("" if cls is None else "_" + cls.lower()))
    what = ("SNVs only: single-base changes, from Clair3 (phased by LongPhase / WhatsHap). "
            if cls == "SNV" else "%ss only. " % cls if cls else "")
    R.save(fig, stem, title,
           "%sOne panel per family (colour = modifier rule); right: region mix with colour = family%s. A variant "
           "supporting two rules counts once per rule. Region = most severe snpEff effect (SV gene/exon loss > CDS > "
           "splice > UTR > non-coding exon > intron > up/downstream > intergenic)."
           % (what, "; hatched = every variant in the family's snpEff VCFs" if bg else ""))


CLASS_ORDER = ["SNV", "indel", "SV"]
CLASS_COLORS = {"SNV": S.SERIES[6], "indel": S.SERIES[2], "SV": S.SERIES[3]}


def unique_candidates(cand):
    """Each supporting variant once per mild child (rules collapsed)."""
    return cand.drop_duplicates(["mild", "chrom", "pos", "class", "region"])


def fig_variant_classes(R, F, cand):
    """Per family: candidate variants by class (SNV / indel / SV) -- per region and per rule."""
    if cand is None or not len(cand):
        return
    cand = cand.copy()
    cand["fam"] = cand["mild"].map(F.of)
    fams = family_rows(F, cand["fam"])
    regions = [r for r in REGION_ORDER if r in set(cand["region"])]
    fig, axes = plt.subplots(len(fams), 2, figsize=(14, 4.2 * len(fams)), squeeze=False,
                             gridspec_kw={"width_ratios": [1.5, 1]})
    fig.subplots_adjust(hspace=0.45, wspace=0.35)
    rows = []
    for (ax, ax2), f in zip(axes, fams):
        c = cand[cand["fam"] == f]
        u = unique_candidates(c)
        t = pd.crosstab(u["region"], u["class"]).reindex(regions).fillna(0)
        left = np.zeros(len(t))
        for k in [k for k in CLASS_ORDER if k in t.columns]:
            ax.barh(range(len(t)), t[k], left=left, color=CLASS_COLORS[k], height=0.6, label=k,
                    edgecolor=S.SURFACE, linewidth=1)
            left += t[k].values
            rows += [(F.label(f), "region", reg, k, int(v)) for reg, v in zip(t.index, t[k])]
        for i, v in enumerate(left):
            ax.annotate("{:,.0f}".format(v), (v, i), xytext=(3, 0), textcoords="offset points",
                        va="center", fontsize=7, color=S.INK2)
        ax.set_yticks(range(len(regions)))
        ax.set_yticklabels(regions)
        ax.invert_yaxis()
        ax.set_xlim(0, left.max() * 1.3 if len(left) and left.max() else 1)
        ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: "{:,.0f}".format(v)))
        ax.set_xlabel("supporting variants (%s; each once)" % ", ".join(sorted(c["mild"].unique())))
        ax.set_title("%s: region, by variant class" % F.label(f))
        ax.grid(axis="y", visible=False)
        ax.legend(loc="lower right", fontsize=7)

        t2 = pd.crosstab(c["reason"], c["class"])
        rules = [r for r in REASONS if r in t2.index] + sorted(set(t2.index) - set(REASONS))
        t2 = t2.reindex(rules).fillna(0)
        series = [(k, t2[k].values, CLASS_COLORS[k], None) for k in CLASS_ORDER if k in t2.columns]
        S.grouped_bars(ax2, [RULE_LABEL.get(r, r) for r in rules], series)
        rows += [(F.label(f), "rule", r, k, int(t2.loc[r, k])) for r in rules for k in CLASS_ORDER if k in t2.columns]
        ax2.set_yscale("log")
        ax2.set_ylim(0.8, max(t2.values.max() * 60, 200))
        ax2.set_ylabel("supporting variants (log)")
        ax2.set_title("%s: variant class per rule" % F.label(f))
        ax2.legend(loc="upper left", fontsize=7, ncol=3)
    R.table(pd.DataFrame(rows, columns=["family", "by", "category", "class", "n_variants"]), "candidate_classes")
    R.save(fig, "candidate_classes", "Candidate variants by class: SNV, indel, SV",
           "SNV = single-base change and indel = small insertion/deletion (Clair3); SV = 50 bp or more (Sniffles2). "
           "Left: where each class lies (each variant once per mild child). Right: how many support each modifier "
           "rule (a variant supporting two rules counts in both). Colour = variant class; one row per family.")


def fig_snv_genome(R, F, cand, fai, bin_mb=1):
    """Candidate SNVs per Mb along the genome, families on shared axes (colour = family)."""
    if cand is None or not len(cand):
        return
    snv = unique_candidates(cand[cand["class"] == "SNV"]).copy()
    if not len(snv):
        return
    snv["fam"] = snv["mild"].map(F.of)
    lengths = dict(fai) if fai else snv.groupby("chrom")["pos"].max().to_dict()
    chroms = [c for c in S.AUTOSOMES + ["chrX", "chrY"] if c in lengths and c in set(snv["chrom"])]
    fams = family_rows(F, snv["fam"])
    width = bin_mb * 1e6
    offs, x0 = {}, 0
    for c in chroms:
        offs[c] = x0
        x0 += lengths[c]
    fig, axes = plt.subplots(len(fams), 1, figsize=(15, 2.6 * len(fams) + 0.8), sharex=True, sharey=True,
                             squeeze=False)
    rows = []
    for ax, f in zip(axes[:, 0], fams):
        s = snv[snv["fam"] == f]
        n_mild = max(s["mild"].nunique(), 1)
        for c in chroms:
            nb = int(lengths[c] // width) + 1
            cnt = np.bincount((s.loc[s["chrom"] == c, "pos"].values // width).astype(int), minlength=nb)[:nb] / n_mild
            xs = offs[c] + (np.arange(nb) + 0.5) * width
            ax.bar(xs, cnt, width=width, color=F.color(f), linewidth=0)
            rows += [(F.label(f), c, int(i * width), float(v)) for i, v in enumerate(cnt)]
        for i, c in enumerate(chroms):
            if i % 2:
                ax.axvspan(offs[c], offs[c] + lengths[c], color="#f3f3f3", zorder=0, linewidth=0)
        ax.set_ylabel("SNVs / Mb")
        ax.set_title("%s: candidate SNVs per %d Mb (%s)" % (F.label(f), bin_mb,
                     ", ".join(sorted(s["mild"].unique()))), loc="left")
        ax.grid(axis="x", visible=False)
        ax.margins(x=0)
    ax = axes[-1, 0]
    ax.set_xticks([offs[c] + lengths[c] / 2 for c in chroms])
    ax.set_xticklabels([c.replace("chr", "") for c in chroms])
    ax.set_xlabel("chromosome")
    R.table(pd.DataFrame(rows, columns=["family", "chrom", "bin_start", "snvs_per_mild_child"]), "snv_genome")
    R.save(fig, "snv_genome", "Candidate SNVs along the genome",
           "Clair3 SNVs that support any modifier rule, counted per %d Mb bin (each SNV once; divided by the "
           "family's number of mild children). Colour = family; grey bands mark alternate chromosomes. Peaks = "
           "clusters of candidates; a flat profile tracking gene density means no locus stands out." % bin_mb)


def fig_svs(R, F, svs, modvars):
    if svs is None or not len(svs):
        fig, ax = plt.subplots(figsize=(8, 4))
        S.empty_note(ax, "no SVs found in 06_variants/consolidated/*.master.vcf")
        R.save(fig, "svs", "Structural variants")
        return
    svs = svs.copy()
    svs["fam"] = svs["sample"].map(F.of)
    fams = family_rows(F, svs["fam"])
    types = [t for t in SV_TYPES if t in set(svs["svtype"])] + sorted(set(svs["svtype"]) - set(SV_TYPES))
    tc = S.color_map(types)
    mv = None
    if modvars is not None and len(modvars):
        mv = modvars[modvars["svtype"].fillna(".") != "."].copy()
        mv["fam"] = [f if f in F.ids else F.of(m) for f, m in zip(mv.get("family", mv["mild"]), mv["mild"])]

    # one row per family: SVs per sample by type | parent of origin | SVs among the candidates
    fig, axes = plt.subplots(len(fams), 3, figsize=(18, 4.3 * len(fams)), squeeze=False,
                             gridspec_kw={"width_ratios": [1, 1.2, 1]})
    fig.subplots_adjust(hspace=0.85, wspace=0.35)
    ymax = pd.crosstab(svs["sample"], svs["svtype"]).sum(axis=1).max()
    for r, f in enumerate(fams):
        d = svs[svs["fam"] == f]
        ax = axes[r, 0]
        t = pd.crosstab(d["sample"], d["svtype"]).reindex(columns=types).fillna(0)
        t = t.reindex(F.sort(t.index))
        bottom = np.zeros(len(t))
        for ty in types:
            ax.bar(range(len(t)), t[ty], bottom=bottom, color=tc[ty], label=ty, width=0.65,
                   edgecolor=S.SURFACE, linewidth=1)
            bottom += t[ty].values
        for i, v in enumerate(bottom):
            ax.annotate("{:,.0f}".format(v), (i, v), xytext=(0, 2), textcoords="offset points",
                        ha="center", fontsize=7, color=S.INK2)
        ax.set_xticks(range(len(t)))
        ax.set_xticklabels(t.index, rotation=25, ha="right")
        ax.set_ylabel("SVs")
        ax.set_ylim(0, ymax * 1.12)
        ax.set_title("%s: SVs per sample by type" % F.label(f))
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.3), ncol=len(types), fontsize=7)

        ax = axes[r, 1]
        o = d.copy()
        o.loc[o["de_novo"], "origin"] = "de novo"
        o = o[o["origin"] != "."]
        if len(o):
            t = pd.crosstab(o["sample"], o["origin"], normalize="index") * 100
            t = t.reindex(F.sort(t.index))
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
            ax.set_xlim(0, 100)
            ax.set_xlabel("% of the child's SVs")
            ax.legend(loc="upper center", ncol=len(order), bbox_to_anchor=(0.5, -0.22), fontsize=7)
            ax.grid(axis="y", visible=False)
            R.table(t.reset_index().assign(family=F.label(f)), "sv_origin_pct_%s" % F.label(f).replace(" ", "_"))
        else:
            S.empty_note(ax, "no ORIGIN on SVs (trio mode off?)")
        ax.set_title("%s: SV parent of origin (children)" % F.label(f))

        ax = axes[r, 2]
        m = mv[mv["fam"] == f] if mv is not None else None
        if m is None or not len(m):
            S.empty_note(ax, "no SVs among the candidate variants")
        else:
            t = pd.crosstab(m["svtype"], m["reason"])
            reasons = [x for x in REASONS if x in t.columns]
            rc = S.color_map(REASONS)
            S.grouped_bars(ax, list(t.index), [(x, t[x].values, rc[x], None) for x in reasons])
            ax.set_ylabel("(gene, SV) rows")
            ax.set_ylim(0, ax.get_ylim()[1] * 1.35)
            ax.legend(loc="upper left", fontsize=7)
        ax.set_title("%s: SVs among the candidate variants" % F.label(f))
    R.table(pd.crosstab([svs["fam"].map(F.label), svs["sample"]], svs["svtype"]).reset_index(), "sv_counts")
    R.save(fig, "svs", "Structural variants by family",
           "One row of panels per family. From the consolidated master VCFs (Sniffles, phased by longphase).")

    # sizes: one panel per SV type, colour = family, SVs per sample of the family
    sz = svs[svs["size"] > 0]
    st = [t for t in types if t != "BND" and (sz["svtype"] == t).any()]
    if not st:
        return
    fig, axes = plt.subplots(1, len(st), figsize=(4.8 * len(st), 4.4), squeeze=False)
    bins = np.logspace(np.log10(max(sz["size"].min(), 30)), np.log10(sz["size"].max() + 1), 50)
    rows = []
    for ax, ty in zip(axes[0], st):
        for f in fams:
            d = svs[(svs["fam"] == f) & (svs["svtype"] == ty)]
            v = d.loc[d["size"] > 0, "size"]
            ns = max(d["sample"].nunique(), 1)
            if len(v):
                h, _ = np.histogram(v, bins=bins)
                ax.step(bins[:-1], h / float(ns), where="post", color=F.color(f), linewidth=1.8,
                        label="%s (%d samples)" % (F.label(f), ns))
            rows.append((F.label(f), ty, len(d), len(v), ns))
        ax.set_xscale("log")
        ax.set_xlabel("SV size (bp)")
        if ty in ("DEL", "INS"):
            ax.axvline(300, color=S.AXIS, linewidth=1, linestyle="--")
            ax.annotate("Alu ~300 bp", (300, 1), xycoords=("data", "axes fraction"), xytext=(3, -10),
                        textcoords="offset points", fontsize=7, color=S.INK2)
        ax.set_title(ty)
        ax.legend(fontsize=7, loc="upper right")
    axes[0, 0].set_ylabel("SVs per sample")
    t = pd.DataFrame(rows, columns=["family", "svtype", "n_svs", "n_with_size", "n_samples"])
    R.table(t, "sv_sizes")
    missing = t[t["n_svs"] > t["n_with_size"]]
    note = ("Colour = family; counts are per sample, so families with different numbers of samples compare directly. "
            "Size = SVLEN, else END - POS, else ALT length.")
    if len(missing):
        note += " No size for %s of %s SVs (master VCFs from before SVLEN was carried through)." % (
            "{:,}".format(int((missing["n_svs"] - missing["n_with_size"]).sum())), "{:,}".format(int(t["n_svs"].sum())))
    R.save(fig, "sv_sizes", "SV size distribution by family", note)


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
    ap.add_argument("--family-json", help="the pipeline's family JSON (default: families from 07_haplotypes)")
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

    F = S.load_families(res, args.family_json)
    R = S.Report(out, "modifier")
    fig_evidence_overview(R, F, ev)
    fig_variants_cnv_repeats(R, F, passing, cnv, rep, meth)
    fig_cnv_scatter(R, F, cnv, gene_cn, args.cnv_labels)
    fig_candidate_genes(R, F, passing, rec, rank, ev)
    fig_ibd(R, F, ev, poo, ibd)
    fig_ibd_genome(R, F, ev, ibd, read_fai(args.fai))
    fig_regions(R, F, cand, bg)
    fig_variant_classes(R, F, cand)
    fig_regions(R, F, cand, None, cls="SNV")
    fig_snv_genome(R, F, cand, read_fai(args.fai))
    fig_svs(R, F, svs, modvars)
    n = R.close()
    S.log(TAG, "%d figures -> %s (modifier.pdf, png/, tables/)" % (n, out))


if __name__ == "__main__":
    main()
