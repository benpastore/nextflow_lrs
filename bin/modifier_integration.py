#!/usr/bin/env python3
"""
Final mild vs severe summary: every line of evidence per (pair, gene), with
the siblings' haplotype sharing at that gene.

Evidence (each optional -- a missing input, or NO_FILE, just leaves its
columns empty):
  variants     modifier_variants.py / gene_recurrence.py cohort.passing_genes.tsv
               (homozygous / compound_het / regulatory)
  repeat       repeat_compare.py cohort.repeat_mild_vs_severe.tsv (repeat length differs)
  cnv          cnv_compare.py cohort.cnv_mild_vs_severe.tsv (copy number differs)
  methylation  methylation_compare.py cohort.promoter_methylation.flagged.tsv
               (promoter 5mC differs, combined or per parental copy)

Sharing (sib_sharing.py cohort.sib_ibd_segments.tsv) at the gene (centre of
the gene from -gtf; for a repeat locus outside a gene, the locus itself):
  IBD2 = the sibs inherited the SAME copy from both parents. Their DNA there
         is identical by descent, so a difference between them (repeat
         length, copy number, a variant) was NOT inherited: a new mutation,
         somatic change, or a technical artefact. For methylation it means
         an epigenetic difference on identical sequence.
  IBD1 / IBD0 = they inherited a different copy from one / both parents,
         so the difference can be inherited.
  -> difference_inherited = no / yes / unknown

Linkage (sib_sharing.py cohort.discordant_linkage.tsv): the window's
one-sided p for discordant pairs sharing less than 50% (both parents).
Reported only -- it doesn't order the ranking (with a handful of discordant
pairs its smallest possible p is ~0.06, so it can't separate genes).

Gene-length correction (ranking): a long gene collects variant / repeat /
CNV evidence by chance. Every gene of the GTF is put in one of -length_bins
bins by genomic length (equal-count bins); for each pair and evidence type,
rate = fraction of the bin's genes with that evidence. A gene's
length_adjusted_score = sum over its (pair, evidence type) of -log10(rate):
evidence that almost every gene of that length has scores ~0, evidence
rare among genes of that length scores high. Ranking: n_families, then
length_adjusted_score, then n_evidence_types.

Outputs (-output_prefix cohort):
  cohort.modifier_evidence.tsv      one row per (family, mild, severe, gene) with any evidence
  cohort.modifier_gene_ranking.tsv  per gene: families / pairs, evidence types, linkage p;
                                    sorted by n_families, n_evidence_types, linkage p
  cohort.parent_of_origin.tsv       per mild child + cohort: candidate variants on the
                                    paternal vs maternal copy (two-sided binomial p), and
                                    cis / trans to the primary variant when annotated

Written for Python 3.6 (the rnaseq container).
"""
import argparse
import bisect
import csv
import gzip
import json
import math
import sys
from collections import defaultdict

from _cnv_repeat_common import load_gtf, present

TYPES = ("variants", "repeat", "cnv", "methylation")


def log(msg):
    sys.stderr.write("[modifier_integration] %s\n" % msg)


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def rows(path):
    if not present(path):
        return []
    with opener(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def binom_two_sided(k, n):
    if n == 0:
        return 1.0

    def pmf(i):
        return math.exp(math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1) + n * math.log(0.5))
    obs = pmf(k)
    return min(1.0, sum(pmf(i) for i in range(n + 1) if pmf(i) <= obs * (1 + 1e-9)))


class Sharing(object):
    """(mild, severe) -> per chrom sorted (start, end, paternal, maternal, ibd)."""

    def __init__(self, path):
        self.segs = defaultdict(list)
        for r in rows(path):
            self.segs[(r["mild"], r["severe"], r["chrom"])].append(
                (int(r["start"]), int(r["end"]), r["paternal"], r["maternal"], r["ibd"]))
        self.starts = {}
        for k, v in self.segs.items():
            v.sort()
            self.starts[k] = [x[0] for x in v]

    def at(self, mild, severe, chrom, pos):
        k = (mild, severe, chrom)
        if pos is None or k not in self.segs:
            return (".", ".", ".")
        i = bisect.bisect_right(self.starts[k], pos) - 1
        if i >= 0 and self.segs[k][i][0] <= pos <= self.segs[k][i][1]:
            return self.segs[k][i][2:]
        return (".", ".", ".")


class Linkage(object):
    def __init__(self, path):
        self.win = defaultdict(list)
        for r in rows(path):
            self.win[r["chrom"]].append((int(r["start"]), int(r["end"]), r["p_total"]))
        self.starts = {c: [w[0] for w in v] for c, v in self.win.items()}

    def at(self, chrom, pos):
        if pos is None or chrom not in self.win:
            return "."
        i = bisect.bisect_right(self.starts[chrom], pos) - 1
        if i >= 0 and self.win[chrom][i][0] <= pos <= self.win[chrom][i][1]:
            return self.win[chrom][i][2]
        return "."


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-family_json", required=True)
    ap.add_argument("-gtf", required=True)
    ap.add_argument("-ibd_segments", default="")
    ap.add_argument("-linkage", default="")
    ap.add_argument("-passing_genes", default="")
    ap.add_argument("-modifier_variants", nargs="*", default=[])
    ap.add_argument("-repeat_pairs", default="")
    ap.add_argument("-cnv_pairs", default="")
    ap.add_argument("-methylation", default="")
    ap.add_argument("-length_bins", type=int, default=10,
                    help="gene-length bins (equal-count) for the length-adjusted ranking score")
    ap.add_argument("-output_prefix", default="cohort")
    args = ap.parse_args()

    with open(args.family_json) as f:
        fam = json.load(f)

    def family_of(child):
        v = fam.get(child, {})
        return "%s_%s" % (v.get("father"), v.get("mother")) if isinstance(v, dict) and v.get("father") else child

    _, loci = load_gtf(args.gtf)
    gene_pos, gene_len = {}, {}
    for g in loci:   # gene -> (chrom, centre); first locus wins for duplicated symbols
        gene_pos.setdefault(g.gene, (g.chrom, (g.start + g.end) // 2 + 1))
        gene_len.setdefault(g.gene, g.end - g.start)
    # equal-count length bins over every gene of the GTF
    nb = max(1, args.length_bins)
    by_len = sorted(gene_len, key=lambda x: gene_len[x])
    gene_bin = {g: min(nb - 1, i * nb // len(by_len)) for i, g in enumerate(by_len)} if by_len else {}
    bin_size = defaultdict(int)
    for b in gene_bin.values():
        bin_size[b] += 1
    sharing = Sharing(args.ibd_segments)
    linkage = Linkage(args.linkage)

    # (mild, severe, gene) -> {type: [descriptions]}, plus a locus for sharing
    ev = defaultdict(lambda: defaultdict(list))
    where = {}

    def add(mild, severe, gene, kind, text, chrom=None, pos=None):
        key = (mild, severe, gene)
        ev[key][kind].append(text)
        if key not in where:
            where[key] = gene_pos.get(gene, (chrom, pos))

    for r in rows(args.passing_genes):
        for s in r["severe"].split(","):
            add(r["mild"], s, r["gene"], "variants", r["reasons"])
    for r in rows(args.repeat_pairs):
        gene = r.get("gene") if r.get("gene") not in (None, "", ".") else "locus:" + r["LOCUS_ID"]
        add(r["MILD_SAMPLE"], r["SEVERE_SAMPLE"], gene, "repeat",
            "%s:%s(%s copies,%s)" % (r["LOCUS_ID"], r["DIRECTION"], r["DELTA_COPIES"], r.get("feature", "")),
            r["CHROM"], int(r["START"]) + 1)
    for r in rows(args.cnv_pairs):
        add(r["MILD_SAMPLE"], r["SEVERE_SAMPLE"], r["GENE"], "cnv",
            "CN%s_vs_%s" % (r["MILD_CN"], r["SEVERE_CN"]), r["CHROM"], int(r["GENE_START"]) + 1)
    for r in rows(args.methylation):
        add(r["MILD_SAMPLE"], r["SEVERE_SAMPLE"], r["GENE"], "methylation",
            r["meth_flag"], r["CHROM"], int(r["PROMOTER_START"]) + 1)
    log("%d (pair, gene) rows with evidence" % len(ev))

    pre = args.output_prefix
    out_rows = []
    for (m, s, gene), kinds in ev.items():
        chrom, pos = where[(m, s, gene)]
        pat, mat, ibd = sharing.at(m, s, chrom, pos)
        inherited = "no" if ibd == "IBD2" else ("yes" if "not_shared" in (pat, mat) else "unknown")
        out_rows.append({
            "family": family_of(m), "mild": m, "severe": s, "gene": gene,
            "chrom": chrom or ".", "pos": pos if pos is not None else ".",
            "n_evidence_types": len(kinds), "evidence_types": ",".join(t for t in TYPES if t in kinds),
            "variants": ";".join(kinds.get("variants", [])), "repeat": ";".join(kinds.get("repeat", [])),
            "cnv": ";".join(kinds.get("cnv", [])), "methylation": ";".join(kinds.get("methylation", [])),
            "paternal_copy": pat, "maternal_copy": mat, "ibd": ibd, "difference_inherited": inherited,
            "linkage_p": linkage.at(chrom, pos)})
    out_rows.sort(key=lambda r: (-r["n_evidence_types"], r["family"], r["gene"]))
    cols = ["family", "mild", "severe", "gene", "chrom", "pos", "n_evidence_types", "evidence_types",
            "variants", "repeat", "cnv", "methylation", "paternal_copy", "maternal_copy", "ibd",
            "difference_inherited", "linkage_p", "length_adjusted_score"]

    # ---- per gene
    genes = defaultdict(lambda: {"fams": set(), "pairs": set(), "types": set(), "not_inh": 0, "inh": 0,
                                 "chrom": ".", "pos": "."})
    for r in out_rows:
        g = genes[r["gene"]]
        g["fams"].add(r["family"])
        g["pairs"].add((r["mild"], r["severe"]))
        g["types"].update(r["evidence_types"].split(","))
        g["not_inh"] += r["difference_inherited"] == "no"
        g["inh"] += r["difference_inherited"] == "yes"
        g["chrom"], g["pos"] = r["chrom"], r["pos"]
    # ---- gene-length correction: per pair x evidence type x length bin, the share of genes with it
    hits = defaultdict(int)          # (mild, severe, type, bin) -> genes
    all_hits = defaultdict(int)      # (mild, severe, type) -> genes (any length)
    for r in out_rows:
        for t in r["evidence_types"].split(","):
            all_hits[(r["mild"], r["severe"], t)] += 1
            if r["gene"] in gene_bin:
                hits[(r["mild"], r["severe"], t, gene_bin[r["gene"]])] += 1
    n_genes = max(1, len(gene_bin))

    def rate(m, s, t, gene):
        if gene in gene_bin:
            b = gene_bin[gene]
            return (hits[(m, s, t, b)] + 0.5) / (bin_size[b] + 1.0)
        return (all_hits[(m, s, t)] + 0.5) / (n_genes + 1.0)     # e.g. an intergenic repeat locus

    score = defaultdict(float)
    for r in out_rows:
        for t in r["evidence_types"].split(","):
            score[r["gene"]] += -math.log10(rate(r["mild"], r["severe"], t, r["gene"]))
    for r in out_rows:
        r["length_adjusted_score"] = "%.3f" % score[r["gene"]]
    with open(pre + ".modifier_evidence.tsv", "w") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out_rows)

    rank = []
    for gene, g in genes.items():
        p = linkage.at(g["chrom"], g["pos"] if g["pos"] != "." else None)
        ln = gene_len.get(gene)
        rank.append([gene, g["chrom"], g["pos"], len(g["fams"]), len(g["pairs"]), len(g["types"]),
                     ",".join(t for t in TYPES if t in g["types"]), g["inh"], g["not_inh"], p,
                     ln if ln is not None else ".", gene_bin[gene] + 1 if gene in gene_bin else ".",
                     "%.3f" % score[gene]])
    rank.sort(key=lambda x: (-x[3], -float(x[12]), -x[5], x[0]))
    with open(pre + ".modifier_gene_ranking.tsv", "w") as f:
        f.write("gene\tchrom\tpos\tn_families\tn_pairs\tn_evidence_types\tevidence_types\t"
                "n_pairs_difference_inherited\tn_pairs_difference_not_inherited\tlinkage_p\t"
                "gene_length\tlength_bin\tlength_adjusted_score\n")
        for x in rank:
            f.write("\t".join(str(v) for v in x) + "\n")

    # ---- parent of origin of the candidate variants
    per = defaultdict(lambda: defaultdict(set))   # mild -> class -> {variant key}
    for path in args.modifier_variants:
        for r in rows(path):
            key = (r["chrom"], r["pos"], r["ref"], r["alt"])
            if r["origin"] in ("paternal", "maternal"):
                per[r["mild"]][r["origin"]].add(key)
            for ph in r.get("primary_phase", ".").split(","):
                if ph in ("cis", "trans"):
                    per[r["mild"]][ph].add(key)
    with open(pre + ".parent_of_origin.tsv", "w") as f:
        f.write("mild\tn_paternal\tn_maternal\tp_paternal_vs_maternal\tn_cis_to_primary\tn_trans_to_primary\n")
        tot = defaultdict(int)
        for m in sorted(per):
            c = {k: len(v) for k, v in per[m].items()}
            for k, v in c.items():
                tot[k] += v
            pa, ma = c.get("paternal", 0), c.get("maternal", 0)
            f.write("%s\t%d\t%d\t%.3g\t%d\t%d\n" % (m, pa, ma, binom_two_sided(pa, pa + ma),
                                                   c.get("cis", 0), c.get("trans", 0)))
        pa, ma = tot["paternal"], tot["maternal"]
        f.write("cohort\t%d\t%d\t%.3g\t%d\t%d\n" % (pa, ma, binom_two_sided(pa, pa + ma), tot["cis"], tot["trans"]))
    log("wrote %s.modifier_evidence.tsv (%d rows), %s.modifier_gene_ranking.tsv (%d genes), %s.parent_of_origin.tsv"
        % (pre, len(out_rows), pre, len(rank), pre))


if __name__ == "__main__":
    main()
