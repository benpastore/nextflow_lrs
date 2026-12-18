#!/usr/bin/env python3
"""
Mild vs severe sibling haplotype sharing from the transmission HMM, plus a
discordant-sib linkage scan across families.

Input: every family's <family>.transmission_segments.tsv (transmission_hmm.py:
which of each parent's two haplotypes each child carries, per parent phase
block; segments with supported = 0 are skipped -- no sharing call there) and family.json (phenotype mild / severe; family = <father>_<mother>).

1. Sharing, per discordant pair (mild x severe sib of the same parents), per
   parent: where both sibs' segments lie in the SAME parent phase block,
   same hap = shared, different hap = not_shared. Elsewhere unknown (not
   written). Written in the formats hap-ibd's bin/hapibd_segments.py used,
   so the existing readers work unchanged:
     cohort.sib_parent_segments.tsv   (bin/methylation_compare.py)
         family mild severe parent chrom start end state bridged n_sites n_mismatch
     cohort.sib_ibd_segments.tsv      (bin/modifier_variants.py, INFO/IBD*)
         family mild severe chrom start end paternal maternal ibd
         (a side with no call is '.', and then ibd is '.')
     cohort.sib_ibd_summary.tsv       genome fraction IBD0/1/2 per pair
                                      (expect ~25/50/25% for full sibs)

2. Discordant-sib linkage scan (cohort.discordant_linkage.tsv): siblings
   inherit the same copy of a parent's chromosome 50% of the time by chance.
   Near a locus that modifies severity, discordant (mild vs severe) pairs
   should share LESS often. Per -window_bp window (state at the window
   centre), per parent and both parents combined: pairs scanned, pairs
   not sharing, and the one-sided binomial P(>= that many not sharing | 50%).
   Families with several mild/severe pairs contribute every pair (they're
   not independent -- read p as a screen, not a test).

    sib_sharing.py -family_json family.json -segments *.transmission_segments.tsv \\
        -window_bp 1000000 -output_prefix cohort
"""
import argparse
import bisect
import json
import math
import sys
from collections import defaultdict

ROLE = {"father": "paternal", "mother": "maternal"}


def log(msg):
    sys.stderr.write(f"[sib_sharing] {msg}\n")


def binom_upper(k, n, p=0.5):
    """P(X >= k), X ~ Binomial(n, p)."""
    if n == 0 or k <= 0:
        return 1.0
    tot = 0.0
    for i in range(k, n + 1):
        tot += math.exp(math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1)
                        + i * math.log(p) + (n - i) * math.log(1 - p))
    return min(1.0, tot)


def pair_sharing(a, b):
    """a, b: [(chrom, ps, start, end, hap)] of two sibs for one parent ->
    [(chrom, start, end, 'shared'|'not_shared')] where both sit in one block."""
    by_block = defaultdict(list)
    for chrom, ps, s, e, h in b:
        by_block[(chrom, ps)].append((s, e, h))
    out = []
    for chrom, ps, s1, e1, h1 in a:
        for s2, e2, h2 in by_block.get((chrom, ps), []):
            s, e = max(s1, s2), min(e1, e2)
            if s <= e:
                out.append((chrom, s, e, "shared" if h1 == h2 else "not_shared"))
    out.sort()
    # merge touching runs of the same state
    merged = []
    for r in out:
        if merged and merged[-1][0] == r[0] and merged[-1][3] == r[3] and r[1] <= merged[-1][2] + 1:
            merged[-1] = (r[0], merged[-1][1], max(merged[-1][2], r[2]), r[3])
        else:
            merged.append(r)
    return merged


class StateIndex:
    def __init__(self, segs):
        self.by_chrom = defaultdict(list)
        for chrom, s, e, st in segs:
            self.by_chrom[chrom].append((s, e, st))
        self.starts = {c: [x[0] for x in v] for c, v in self.by_chrom.items()}

    def at(self, chrom, pos):
        v = self.by_chrom.get(chrom)
        if not v:
            return None
        i = bisect.bisect_right(self.starts[chrom], pos) - 1
        if i >= 0 and v[i][0] <= pos <= v[i][1]:
            return v[i][2]
        return None


def combine(pat, mat):
    """Joint pat x mat rows on the union of breakpoints: (chrom, start, end, pat, mat)."""
    pi, mi = StateIndex(pat), StateIndex(mat)
    points = defaultdict(set)
    for chrom, s, e, _ in pat + mat:
        points[chrom].update((s, e + 1))
    rows = []
    for chrom in sorted(points):
        bps = sorted(points[chrom])
        for lo, nxt in zip(bps, bps[1:]):
            hi = nxt - 1
            p, m = pi.at(chrom, lo), mi.at(chrom, lo)
            if p is None and m is None:
                continue
            p, m = p or ".", m or "."
            if rows and rows[-1][0] == chrom and rows[-1][3:] == (p, m) and rows[-1][2] + 1 == lo:
                rows[-1] = (chrom, rows[-1][1], hi, p, m)
            else:
                rows.append((chrom, lo, hi, p, m))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-family_json", required=True)
    ap.add_argument("-segments", nargs="+", required=True)
    ap.add_argument("-window_bp", type=int, default=1_000_000)
    ap.add_argument("-output_prefix", default="cohort")
    args = ap.parse_args()

    with open(args.family_json) as f:
        fam = json.load(f)
    pheno = {c: v.get("phenotype") for c, v in fam.items() if isinstance(v, dict)}
    parents = {c: (v.get("father"), v.get("mother")) for c, v in fam.items() if isinstance(v, dict)}

    segs = defaultdict(list)    # (child, role) -> [(chrom, ps, start, end, hap)]
    n_unsupported = 0
    for path in args.segments:
        with open(path) as f:
            col = {h: i for i, h in enumerate(f.readline().rstrip("\n").split("\t"))}
            for line in f:
                x = line.rstrip("\n").split("\t")
                # transmission_hmm.py: supported = 0 -> the hap is a guess (too few / too
                # discordant informative sites); no sharing call there (older files: all used)
                if "supported" in col and x[col["supported"]] == "0":
                    n_unsupported += 1
                    continue
                segs[(x[col["child"]], x[col["parent_role"]])].append(
                    (x[col["chrom"]], x[col["ps"]], int(x[col["start"]]), int(x[col["end"]]), x[col["hap"]]))
    children = sorted({c for c, _ in segs})
    log(f"{n_unsupported:,} unsupported segment(s) skipped (no sharing call there)")

    pairs = []
    for m in children:
        if pheno.get(m) != "mild":
            continue
        for s in children:
            if pheno.get(s) == "severe" and parents.get(s) == parents.get(m):
                pairs.append(("_".join(parents[m]), m, s))
    log(f"{len(pairs)} discordant pair(s): " + ", ".join(f"{m} vs {s}" for _, m, s in pairs))

    pre = args.output_prefix
    seg_out = open(f"{pre}.sib_parent_segments.tsv", "w")
    seg_out.write("family\tmild\tsevere\tparent\tchrom\tstart\tend\tstate\tbridged\tn_sites\tn_mismatch\n")
    ibd_out = open(f"{pre}.sib_ibd_segments.tsv", "w")
    ibd_out.write("family\tmild\tsevere\tchrom\tstart\tend\tpaternal\tmaternal\tibd\n")
    sum_out = open(f"{pre}.sib_ibd_summary.tsv", "w")
    sum_out.write("family\tmild\tsevere\tbp_both_known\tfrac_IBD0\tfrac_IBD1\tfrac_IBD2\t"
                  "bp_paternal_known\tfrac_paternal_shared\tbp_maternal_known\tfrac_maternal_shared\n")

    state_idx = {}    # (mild, severe, 'paternal'|'maternal') -> StateIndex
    chrom_end = defaultdict(int)
    for family, m, s in pairs:
        per = {}
        for role, word in ROLE.items():
            per[word] = pair_sharing(segs.get((m, role), []), segs.get((s, role), []))
            state_idx[(m, s, word)] = StateIndex(per[word])
            for chrom, a, b, st in per[word]:
                seg_out.write(f"{family}\t{m}\t{s}\t{word}\t{chrom}\t{a}\t{b}\t{st}\tno\t.\t.\n")
                chrom_end[chrom] = max(chrom_end[chrom], b)
        bp = defaultdict(int)
        side_bp = {w: [0, 0] for w in ROLE.values()}
        for w in ROLE.values():
            for chrom, a, b, st in per[w]:
                side_bp[w][0] += b - a + 1
                side_bp[w][1] += (b - a + 1) if st == "shared" else 0
        for chrom, a, b, p, mt in combine(per["paternal"], per["maternal"]):
            k = "." if "." in (p, mt) else f"IBD{(p == 'shared') + (mt == 'shared')}"
            ibd_out.write(f"{family}\t{m}\t{s}\t{chrom}\t{a}\t{b}\t{p}\t{mt}\t{k}\n")
            if k != ".":
                bp[k] += b - a + 1
        tot = sum(bp.values()) or 1
        fr = [bp[f"IBD{i}"] / tot for i in (0, 1, 2)]
        pk, mk = side_bp["paternal"], side_bp["maternal"]
        sum_out.write(f"{family}\t{m}\t{s}\t{sum(bp.values())}\t{fr[0]:.3f}\t{fr[1]:.3f}\t{fr[2]:.3f}\t"
                      f"{pk[0]}\t{pk[1] / (pk[0] or 1):.3f}\t{mk[0]}\t{mk[1] / (mk[0] or 1):.3f}\n")
        log(f"{m} vs {s}: IBD0 {fr[0]:.1%}, IBD1 {fr[1]:.1%}, IBD2 {fr[2]:.1%} "
            f"(paternal shared {pk[1] / (pk[0] or 1):.1%}, maternal shared {mk[1] / (mk[0] or 1):.1%})")
    for fh in (seg_out, ibd_out, sum_out):
        fh.close()

    # ---- linkage scan
    with open(f"{pre}.discordant_linkage.tsv", "w") as out:
        out.write("chrom\tstart\tend\tn_pairs_paternal\tn_not_shared_paternal\tp_paternal\t"
                  "n_pairs_maternal\tn_not_shared_maternal\tp_maternal\t"
                  "n_pairs_total\tn_not_shared_total\tp_total\n")
        for chrom in sorted(chrom_end):
            for start in range(0, chrom_end[chrom], args.window_bp):
                end = min(start + args.window_bp, chrom_end[chrom])
                mid = (start + end) // 2 + 1
                cells = []
                tot_n = tot_k = 0
                for word in ROLE.values():
                    sts = [state_idx[(m, s, word)].at(chrom, mid) for _, m, s in pairs]
                    n = sum(1 for x in sts if x)
                    k = sum(1 for x in sts if x == "not_shared")
                    tot_n += n
                    tot_k += k
                    cells += [n, k, binom_upper(k, n)]
                if tot_n == 0:
                    continue
                cells += [tot_n, tot_k, binom_upper(tot_k, tot_n)]
                out.write(f"{chrom}\t{start}\t{end}\t" + "\t".join(
                    f"{c:.3g}" if isinstance(c, float) else str(c) for c in cells) + "\n")


if __name__ == "__main__":
    main()
