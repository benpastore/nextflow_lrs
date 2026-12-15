#!/usr/bin/env python3
"""
Transmission inference + parent-of-origin labels for a pedigree-phased family
VCF (WHATSHAP_PHASE_FAMILY output: both parents + every child).

1. Transmission (HMM), per child, per parent, per parent phase block
   The parent's phased het GT a|b names its two haplotypes (hap 1 = a,
   hap 2 = b). Hidden state = which of them the child inherited. At a site
   where the parent is a phased het and the child and the other parent are
   both called, inheriting hap 1 vs hap 2 predicts different child
   genotypes whenever the site is informative (e.g. father 0|1, mother 0/0,
   child 0/1 -> child got father's hap 2). Observation = the hap the child's
   genotype is consistent with; emission 1-e if it matches the state, e
   otherwise (e = -error, genotype error rate). Transition = switching hap
   between two sites d bp apart, p = min(0.5, d * -recomb_rate)
   (default 1e-8 / bp = 1 cM/Mb). Viterbi gives the most likely path;
   each run of one state is a transmission segment.
   Only SNVs where the parent, child and other parent all have GQ >= -min_gq
   are used as observations (a GT filled to 0/0 from the gVCF has no GQ but
   already passed the gVCF GQ cutoff): long-read indel genotypes, mostly
   homopolymer length errors, are too noisy and made the path switch every
   few hundred kb. After Viterbi, runs shorter than -min_segment_bp are
   flipped into their neighbours, shortest (fewest sites) first: real
   crossovers are ~1-4 per chromosome per meiosis, so a short run is a
   genotype or phase error. Every variant (indels and SVs included) still
   gets the haplotype of the segment covering it. The HMM restarts at
   every parent phase block (hap 1 / hap 2 labels don't carry across
   blocks). A switch inside a block = a crossover in that child's meiosis
   (or a phase/genotype error; with >= 2 children, a switch in every child
   at the same place points to a parent phase error).
   Chromosomes in -exclude_chroms (chrX/Y/M by default) are not scanned.

2. Parent of origin, every child site carrying ALT
   hom ALT                                  -> both (homozygous)
   het, parents' genotypes decide it        -> paternal / maternal (mendelian)
     (one parent 0/0 and the other carries ALT; or one hom ALT, other het)
   het, ALT in neither parent (both 0/0)    -> unknown, de_novo = 1
   het, one parent uncalled, the other decides it
                                            -> paternal / maternal (mendelian_one_parent)
     (called parent 0/0 -> ALT came from the uncalled one, unless de novo;
      called parent hom ALT -> ALT came from the called one)
   het, otherwise (typically both parents het): the allele each parent
     put on its transmitted haplotype at this site, from the segments
     -> paternal / maternal (transmission); conflicting or no segment -> unknown

Outputs (-output_prefix FAM; -outdir .):
  FAM.transmission_segments.tsv  child parent_role parent chrom ps start end hap n_informative n_mismatch
  FAM.transmission_summary.tsv   per child x parent x chrom: blocks, segments, within-block switches
  <child>.origin.tsv.gz          chrom pos ref alt child_gt father_gt mother_gt origin origin_source
                                 de_novo father_ps father_hap mother_ps mother_hap
                                 (hap = which of that parent's two haplotypes, 1/2, the child
                                 carries at this position, from the transmission segment covering
                                 it; only meaningful together with the parent phase block ps;
                                 '.' outside any segment)

    transmission_hmm.py -vcf FAM.family.whatshapphase.vcf.gz -father F -mother M \\
        -children C1,C2 -output_prefix FAM
"""
import argparse
import bisect
import gzip
import math
import os
import sys
from collections import defaultdict


def log(msg):
    sys.stderr.write(f"[transmission_hmm] {msg}\n")


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


class Call:
    """One sample's biallelic genotype at a site."""
    __slots__ = ("alleles", "phased", "ps", "gq")

    def __init__(self, gt, ps, gq=""):
        self.phased = "|" in gt
        a = gt.replace("|", "/").split("/")
        self.alleles = None if any(x in (".", "") for x in a) or len(a) != 2 else (int(a[0]), int(a[1]))
        self.ps = ps if ps not in ("", ".") else None
        try:
            self.gq = float(gq)
        except ValueError:
            self.gq = None      # missing (e.g. GT filled to 0/0 from the gVCF)

    def good(self, min_gq):
        return self.alleles is not None and (self.gq is None or self.gq >= min_gq)

    @property
    def alt(self):
        return None if self.alleles is None else sum(1 for x in self.alleles if x > 0)

    def phased_het(self):
        return self.alleles is not None and self.phased and self.ps is not None and self.alt == 1


def transmits(o_alt):
    """Alleles (0 = REF, 1 = ALT) a parent with o_alt ALT copies can transmit."""
    return {0: {0}, 1: {0, 1}, 2: {1}}[o_alt]


def alt_origin(f, m):
    """Mendelian origin of a child-het ALT from parental ALT counts, or None."""
    if f == 0 and m >= 1:
        return "maternal"
    if m == 0 and f >= 1:
        return "paternal"
    if f == 2 and m == 1:
        return "paternal"
    if m == 2 and f == 1:
        return "maternal"
    return None


def alt_origin_one_parent(f, m):
    """Origin of a child-het ALT when only one parent is called, or None."""
    if m is None and f is not None:
        return {0: "maternal", 2: "paternal"}.get(f)
    if f is None and m is not None:
        return {0: "paternal", 2: "maternal"}.get(m)
    return None


def viterbi(obs, positions, err, rate):
    """obs: list of 0/1 (hap consistent with the child), returns state path."""
    le, lm = math.log(err), math.log(1 - err)
    n = len(obs)
    score = [lm if obs[0] == s else le for s in (0, 1)]
    back = []
    for i in range(1, n):
        p = min(0.5, max(1e-12, (positions[i] - positions[i - 1]) * rate))
        ls, lst = math.log(p), math.log(1 - p)
        new, bk = [0.0, 0.0], [0, 0]
        for s in (0, 1):
            stay, switch = score[s] + lst, score[1 - s] + ls
            bk[s] = s if stay >= switch else 1 - s
            new[s] = max(stay, switch) + (lm if obs[i] == s else le)
        score = new
        back.append(bk)
    s = 0 if score[0] >= score[1] else 1
    path = [s]
    for bk in reversed(back):
        s = bk[s]
        path.append(s)
    return path[::-1]


def smooth_runs(runs, min_bp):
    """Flip runs shorter than min_bp (fewest informative sites first) into their
    neighbours until none is left or the block is one run.
    runs: [[start, end, hap 1/2, n_informative, n_mismatch]], in order."""
    while len(runs) > 1:
        short = [i for i, r in enumerate(runs) if r[1] - r[0] < min_bp]
        if not short:
            break
        i = min(short, key=lambda k: (runs[k][3], runs[k][1] - runs[k][0]))
        r = runs[i]
        r[2] = 3 - r[2]
        r[4] = r[3] - r[4]          # its mismatches become its matches
        merged = [runs[0]]
        for r in runs[1:]:
            last = merged[-1]
            if r[2] == last[2]:
                merged[-1] = [last[0], r[1], last[2], last[3] + r[3], last[4] + r[4]]
            else:
                merged.append(r)
        runs = merged
    return runs


def segments_for(sites, child, parent, other, err, rate, min_gq, min_seg_bp):
    """[(ps, start, end, hap 1/2, n_informative, n_mismatch)] for one child x parent on one chromosome."""
    blocks = defaultdict(list)    # ps -> [(pos, consistent hap 0/1)]
    span = {}                     # ps -> (min, max) of the parent's phased hets
    for pos, calls in sites:
        pc = calls[parent]
        if not pc.phased_het():
            continue
        lo, hi = span.get(pc.ps, (pos, pos))
        span[pc.ps] = (min(lo, pos), max(hi, pos))
        if len(calls["_ref"]) != 1 or len(calls["_alt"]) != 1:
            continue          # SNVs only
        if not (pc.good(min_gq) and calls[child].good(min_gq) and calls[other].good(min_gq)):
            continue
        c, o = calls[child].alt, calls[other].alt
        ok = [(c - pc.alleles[h]) in transmits(o) for h in (0, 1)]
        if ok[0] != ok[1]:
            blocks[pc.ps].append((pos, 0 if ok[0] else 1))

    segs = []
    for ps, ob in blocks.items():
        ob.sort()
        pos = [x[0] for x in ob]
        path = viterbi([x[1] for x in ob], pos, err, rate)
        runs = []
        start = 0
        for i in range(1, len(path) + 1):
            if i == len(path) or path[i] != path[start]:
                mism = sum(1 for k in range(start, i) if ob[k][1] != path[k])
                runs.append([pos[start], pos[i - 1], path[start] + 1, i - start, mism])
                start = i
        runs = smooth_runs(runs, min_seg_bp)
        runs[0][0] = min(runs[0][0], span[ps][0])      # extend to the block edges
        runs[-1][1] = max(runs[-1][1], span[ps][1])
        segs += [(ps, *r) for r in runs]
    segs.sort(key=lambda s: s[1])
    return segs, len(span)


class SegIndex:
    def __init__(self, segs):
        self.segs = segs
        self.starts = [s[1] for s in segs]

    def at(self, pos):
        """(parent ps, transmitted hap 1/2) of the segment covering pos, or None."""
        # segments of different phase blocks rarely overlap; look back a few
        i = bisect.bisect_right(self.starts, pos) - 1
        for k in range(i, max(-1, i - 50), -1):
            s = self.segs[k]
            if s[1] <= pos <= s[2]:
                return s[0], s[3]
        return None


def gt_str(c):
    if c.alleles is None:
        return "./."
    return f"{c.alleles[0]}{'|' if c.phased else '/'}{c.alleles[1]}"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-vcf", required=True)
    p.add_argument("-father", required=True)
    p.add_argument("-mother", required=True)
    p.add_argument("-children", required=True, help="comma-separated child IDs")
    p.add_argument("-output_prefix", required=True)
    p.add_argument("-outdir", default=".")
    p.add_argument("-error", type=float, default=0.01, help="genotype error rate (HMM emission)")
    p.add_argument("-recomb_rate", type=float, default=1e-8, help="crossover probability per bp")
    p.add_argument("-min_gq", type=float, default=20,
                   help="HMM observations: parent, child and other parent GQ >= this (missing GQ = gVCF-filled 0/0, kept)")
    p.add_argument("-min_segment_bp", type=int, default=1000000,
                   help="segments shorter than this are merged into their neighbours (0 = off)")
    p.add_argument("-exclude_chroms", default="chrX,chrY,chrM",
                   help="no transmission HMM on these (origin there is mendelian / homozygous only)")
    args = p.parse_args()

    father, mother = args.father, args.mother
    children = [c for c in args.children.split(",") if c]
    exclude = set(x for x in args.exclude_chroms.split(",") if x)
    os.makedirs(args.outdir, exist_ok=True)

    seg_out = open(os.path.join(args.outdir, f"{args.output_prefix}.transmission_segments.tsv"), "w")
    seg_out.write("child\tparent_role\tparent\tchrom\tps\tstart\tend\thap\tn_informative\tn_mismatch\n")
    sum_out = open(os.path.join(args.outdir, f"{args.output_prefix}.transmission_summary.tsv"), "w")
    sum_out.write("child\tparent_role\tparent\tchrom\tn_phase_blocks\tn_segments\tn_within_block_switches\tn_informative\tn_mismatch\n")
    org_out = {}
    for c in children:
        org_out[c] = gzip.open(os.path.join(args.outdir, f"{c}.origin.tsv.gz"), "wt")
        org_out[c].write("chrom\tpos\tref\talt\tchild_gt\tfather_gt\tmother_gt\torigin\torigin_source\t"
                         "de_novo\tfather_ps\tfather_hap\tmother_ps\tmother_hap\n")
    counts = {c: defaultdict(int) for c in children}

    def process_chrom(chrom, sites):
        if not sites:
            return
        idx = {}
        if chrom not in exclude:
            for c in children:
                for role, par, oth in (("father", father, mother), ("mother", mother, father)):
                    segs, n_blocks = segments_for(sites, c, par, oth, args.error, args.recomb_rate,
                                                  args.min_gq, args.min_segment_bp)
                    idx[(c, role)] = SegIndex(segs)
                    by_ps = defaultdict(int)
                    for s in segs:
                        by_ps[s[0]] += 1
                        seg_out.write(f"{c}\t{role}\t{par}\t{chrom}\t{s[0]}\t{s[1]}\t{s[2]}\t{s[3]}\t{s[4]}\t{s[5]}\n")
                    sum_out.write(f"{c}\t{role}\t{par}\t{chrom}\t{n_blocks}\t{len(segs)}\t"
                                  f"{sum(v - 1 for v in by_ps.values())}\t{sum(s[4] for s in segs)}\t{sum(s[5] for s in segs)}\n")

        for pos, calls in sites:
            fc, mc = calls[father], calls[mother]
            f, m = fc.alt, mc.alt
            for c in children:
                cc = calls[c]
                a = cc.alt
                if not a:
                    continue
                ref, alt = calls["_ref"], calls["_alt"]
                # which parental haplotype the child carries here (any site
                # inside a transmission segment, whatever the parent's GT)
                hap = {}
                for role in ("father", "mother"):
                    seg = idx[(c, role)].at(pos) if (c, role) in idx else None
                    hap[role] = seg if seg else (None, None)
                de_novo = 0
                if a == 2:
                    origin, src = "both", "homozygous"
                elif f == 0 and m == 0:
                    origin, src, de_novo = "unknown", "", 1
                else:
                    if f is not None and m is not None:
                        origin = alt_origin(f, m)
                        src = "mendelian" if origin else ""
                    else:
                        origin = alt_origin_one_parent(f, m)
                        src = "mendelian_one_parent" if origin else ""
                    if not origin:
                        votes = set()
                        for role, pc, me, them in (("father", fc, "paternal", "maternal"),
                                                   ("mother", mc, "maternal", "paternal")):
                            ps, h = hap[role]
                            # the parent's allele on that haplotype: needs the
                            # parent phased het here, in the segment's block
                            if h is not None and pc.phased_het() and pc.ps == ps:
                                votes.add(me if pc.alleles[h - 1] == 1 else them)
                        if len(votes) == 1:
                            origin, src = votes.pop(), "transmission"
                        else:
                            origin, src = "unknown", ("conflict" if votes else "")
                counts[c][(origin, src)] += 1
                fps, fh = hap["father"]
                mps, mh = hap["mother"]
                org_out[c].write(
                    f"{chrom}\t{pos}\t{ref}\t{alt}\t{gt_str(cc)}\t{gt_str(fc)}\t{gt_str(mc)}\t{origin}\t{src}\t"
                    f"{de_novo}\t{fps or '.'}\t{fh or '.'}\t{mps or '.'}\t{mh or '.'}\n")

    samples = []
    cur, sites = None, []
    with opener(args.vcf) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            x = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                samples = x[9:]
                need = [father, mother] + children
                missing = [s for s in need if s not in samples]
                if missing:
                    sys.exit(f"[transmission_hmm] samples not in VCF: {', '.join(missing)}")
                col = {s: 9 + samples.index(s) for s in need}
                continue
            if "," in x[4] or x[4] in (".", "*"):
                continue          # biallelic only (the family VCF is split with bcftools norm -m -any)
            if x[0] != cur:
                process_chrom(cur, sites)
                cur, sites = x[0], []
            fmt = x[8].split(":")
            gi = fmt.index("GT")
            pi = fmt.index("PS") if "PS" in fmt else None
            qi = fmt.index("GQ") if "GQ" in fmt else None
            calls = {"_ref": x[3], "_alt": x[4]}
            for s, j in col.items():
                v = x[j].split(":")
                calls[s] = Call(v[gi] if gi < len(v) else ".",
                                v[pi] if pi is not None and pi < len(v) else "",
                                v[qi] if qi is not None and qi < len(v) else "")
            sites.append((int(x[1]), calls))
        process_chrom(cur, sites)

    for c in children:
        org_out[c].close()
        tot = sum(counts[c].values())
        log(f"{c}: {tot:,} ALT sites -- " + ", ".join(
            f"{o}{'/' + s if s else ''}={n:,}" for (o, s), n in sorted(counts[c].items(), key=lambda kv: -kv[1])))
    seg_out.close()
    sum_out.close()


if __name__ == "__main__":
    main()
