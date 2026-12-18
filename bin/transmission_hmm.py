#!/usr/bin/env python3
"""
Transmission inference + parent-of-origin labels for a pedigree-phased family
VCF (WHATSHAP_PHASE_FAMILY output: both parents + every child).

1. Transmission (HMM), per parent phase block, all children of the parent jointly
   The parent's phased het GT a|b names its two haplotypes (hap 1 = a,
   hap 2 = b). At a site where the parent is a phased het and a child and
   the other parent are both called, inheriting hap 1 vs hap 2 predicts
   different child genotypes whenever the site is informative (e.g. father
   0|1, mother 0/0, child 0/1 -> child got father's hap 2). Observation =
   the hap the child's genotype is consistent with; emission 1-e if it
   matches the child's state, e otherwise (e = -error, genotype error rate).
   Hidden state = the hap EVERY child inherited (2^k states for k children).
   Transitions between sites d bp apart:
     one child's hap flips          = a crossover in that child's meiosis,
                                      p = min(0.5, d * -recomb_rate) per child
                                      (default 1e-8 / bp = 1 cM/Mb)
     every child's hap flips at once = a PARENT PHASE ERROR (the parent's
                                      hap 1 / hap 2 labels swap from here on),
                                      q = min(0.5, d * -phase_error_rate)
   Two children switching at the same place by independent crossovers is
   rare (p^2), so a shared switch is read as a phase error. Viterbi gives
   the most likely path; every phase error is then repaired: the parent's
   phase is taken as swapped from that point (until the next one), and the
   children's haps are re-expressed in the repaired phase, so only real
   crossovers remain as switches. The repaired intervals are written out
   (FAM.parent_phase_flips.tsv) and the parent-of-origin lookups below use
   the repaired phase. With one child a phase error can't be told from a
   crossover, so no repair is done.
   Only SNVs where the parent, child and other parent all have GQ >= -min_gq
   are used as observations (a GT filled to 0/0 from the gVCF has no GQ but
   already passed the gVCF GQ cutoff): long-read indel genotypes, mostly
   homopolymer length errors, are too noisy. After Viterbi, each child's
   runs shorter than -min_segment_bp are flipped into their neighbours,
   shortest (fewest sites) first: real crossovers are ~1-4 per chromosome
   per meiosis, so a short run is a genotype error. A segment resting on
   fewer than -min_segment_sites informative sites, or disagreeing at more
   than -max_segment_mismatch of them, is written with supported = 0: its
   hap is a guess (with no evidence Viterbi keeps whatever state it was
   in), so sib_sharing.py and the transmission origin below don't use it.
   Every variant (indels and SVs included) gets the haplotype of the
   supported segment covering it. The HMM restarts at every parent phase
   block (hap labels don't carry across blocks).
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

3. Mendelian errors, per child (QC of the genotypes everything above rests on)
   At every autosomal site where the child and both parents are called and
   at least one carries ALT: is the child's genotype one the parents could
   have transmitted? Split by SNV / indel and by the lowest GQ of the trio
   (a gVCF-filled 0/0 has no GQ and isn't counted in the minimum). A true de
   novo also counts as an error here, but there are ~70 per genome.

Outputs (-output_prefix FAM; -outdir .):
  FAM.transmission_segments.tsv  child parent_role parent chrom ps start end hap n_informative
                                 n_mismatch supported (hap in the repaired parent phase)
  FAM.transmission_summary.tsv   per child x parent x chrom: blocks, segments, within-block
                                 switches (crossovers), parent phase errors repaired
  FAM.parent_phase_flips.tsv     parent_role parent chrom ps start end: intervals where the
                                 parent's VCF phase was swapped (repaired)
  FAM.mendelian_errors.tsv       child class gq_bin n_sites n_errors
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


def joint_viterbi(obs, positions, k, err, rate, pe_rate):
    """obs: per site {child index: hap 0/1 the child's genotype is consistent with}.
    Hidden state = bit mask over k children (bit i = child i carries hap 2).
    Returns the state path (one mask per site)."""
    le, lm = math.log(err), math.log(1 - err)
    n_states = 1 << k
    full = n_states - 1
    pop = [bin(m).count("1") for m in range(n_states)]

    def emit(i):
        e = [0.0] * n_states
        for c, b in obs[i].items():
            for st in range(n_states):
                e[st] += lm if ((st >> c) & 1) == b else le
        return e

    score = emit(0)
    back = []
    for i in range(1, len(obs)):
        d = positions[i] - positions[i - 1]
        p = min(0.5, max(1e-12, d * rate))
        q = min(0.5, max(1e-12, d * pe_rate)) if k >= 2 else 0.0
        lq1 = math.log(1 - q)
        lt = []
        for m in range(n_states):
            h = pop[m]
            if m == full and k >= 2:
                lt.append(math.log(q + (1 - q) * p ** k))
            else:
                lt.append(h * math.log(p) + (k - h) * math.log(1 - p) + lq1)
        e = emit(i)
        new, bk = [0.0] * n_states, [0] * n_states
        for st in range(n_states):
            best, arg = score[st] + lt[0], st        # stay first: ties keep the state
            for prev in range(n_states):
                if prev != st:
                    v = score[prev] + lt[prev ^ st]
                    if v > best:
                        best, arg = v, prev
            new[st], bk[st] = best + e[st], arg
        score = new
        back.append(bk)
    st = max(range(n_states), key=lambda x: (score[x], -x))
    path = [st]
    for bk in reversed(back):
        st = bk[st]
        path.append(st)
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


def segments_family(sites, children, parent, other, err, rate, pe_rate, min_gq, min_seg_bp,
                    min_seg_sites, max_seg_mm):
    """One parent on one chromosome, all children jointly.
    Returns ({child: [(ps, start, end, hap 1/2, n_informative, n_mismatch, supported)]},
             n_blocks, [(ps, start, end)] repaired phase-flip intervals, {ps: n_phase_errors})."""
    k = len(children)
    blocks = defaultdict(dict)    # ps -> pos -> {child index: consistent hap 0/1}
    span = {}                     # ps -> (min, max) of the parent's phased hets
    for pos, calls in sites:
        pc = calls[parent]
        if not pc.phased_het():
            continue
        lo, hi = span.get(pc.ps, (pos, pos))
        span[pc.ps] = (min(lo, pos), max(hi, pos))
        if len(calls["_ref"]) != 1 or len(calls["_alt"]) != 1:
            continue          # SNVs only
        if not (pc.good(min_gq) and calls[other].good(min_gq)):
            continue
        o = calls[other].alt
        for ci, c in enumerate(children):
            if not calls[c].good(min_gq):
                continue
            ok = [(calls[c].alt - pc.alleles[h]) in transmits(o) for h in (0, 1)]
            if ok[0] != ok[1]:
                blocks[pc.ps].setdefault(pos, {})[ci] = 0 if ok[0] else 1

    segs = {c: [] for c in children}
    flips, n_pe = [], {}
    full = (1 << k) - 1
    for ps, bypos in blocks.items():
        pos = sorted(bypos)
        obs = [bypos[x] for x in pos]
        path = joint_viterbi(obs, pos, k, err, rate, pe_rate)
        # parity of parent phase errors so far; re-express every child in the repaired phase
        f, par, start = 0, [], None
        n_pe[ps] = 0
        for i, st in enumerate(path):
            if i and k >= 2 and (path[i - 1] ^ st) == full:
                f ^= 1
                n_pe[ps] += 1
                mid = (pos[i - 1] + pos[i]) // 2 + 1
                if f:
                    start = mid
                else:
                    flips.append((ps, start, mid - 1))
            par.append(f)
        if f:
            flips.append((ps, start, span[ps][1]))
        for ci, c in enumerate(children):
            idx = [i for i in range(len(pos)) if ci in obs[i]]
            if not idx:
                continue
            hp = [((path[i] >> ci) & 1) ^ par[i] for i in idx]       # repaired hap 0/1
            ob = [obs[i][ci] ^ par[i] for i in idx]
            pp = [pos[i] for i in idx]
            runs, a = [], 0
            for j in range(1, len(idx) + 1):
                if j == len(idx) or hp[j] != hp[a]:
                    mism = sum(1 for t in range(a, j) if ob[t] != hp[t])
                    runs.append([pp[a], pp[j - 1], hp[a] + 1, j - a, mism])
                    a = j
            runs = smooth_runs(runs, min_seg_bp)
            runs[0][0] = min(runs[0][0], span[ps][0])      # extend to the block edges
            runs[-1][1] = max(runs[-1][1], span[ps][1])
            for r in runs:
                ok = int(r[3] >= min_seg_sites and r[4] <= max_seg_mm * r[3])
                segs[c].append((ps, r[0], r[1], r[2], r[3], r[4], ok))
    for c in children:
        segs[c].sort(key=lambda x: x[1])
    flips.sort(key=lambda x: x[1])
    return segs, len(span), flips, n_pe


def mendelian_ok(c, f, m):
    """Can parents with f / m ALT copies give a child with c ALT copies?"""
    return any(a + b == c for a in transmits(f) for b in transmits(m))


GQ_BINS = [(0, "0-9"), (10, "10-19"), (20, "20-29"), (30, "30-39"), (40, ">=40")]


def gq_bin(calls):
    gq = [x.gq for x in calls if x.gq is not None]
    if not gq:
        return None
    g = min(gq)
    lab = GQ_BINS[0][1]
    for lo, name in GQ_BINS:
        if g >= lo:
            lab = name
    return lab


class FlipIndex:
    """Repaired parent phase: is the VCF phase swapped at pos?"""

    def __init__(self, flips):
        self.flips = flips
        self.starts = [x[1] for x in flips]

    def swapped(self, ps, pos):
        i = bisect.bisect_right(self.starts, pos) - 1
        for k in range(i, max(-1, i - 20), -1):
            fps, lo, hi = self.flips[k]
            if lo <= pos <= hi and fps == ps:
                return True
        return False


class SegIndex:
    def __init__(self, segs):
        self.segs = segs
        self.starts = [s[1] for s in segs]

    def at(self, pos):
        """(parent ps, transmitted hap 1/2, in the repaired phase) of the supported
        segment covering pos, or None."""
        # segments of different phase blocks rarely overlap; look back a few
        i = bisect.bisect_right(self.starts, pos) - 1
        for k in range(i, max(-1, i - 50), -1):
            s = self.segs[k]
            if s[1] <= pos <= s[2] and s[6]:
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
    p.add_argument("-phase_error_rate", type=float, default=1e-8,
                   help="per bp: prior of a parent phase error (every child switches at once); "
                        "needs >= 2 children")
    p.add_argument("-min_segment_sites", type=int, default=20,
                   help="segments with fewer informative sites are written with supported = 0")
    p.add_argument("-max_segment_mismatch", type=float, default=0.25,
                   help="segments disagreeing at more than this fraction of their sites: supported = 0")
    p.add_argument("-exclude_chroms", default="chrX,chrY,chrM",
                   help="no transmission HMM on these (origin there is mendelian / homozygous only)")
    args = p.parse_args()

    father, mother = args.father, args.mother
    children = [c for c in args.children.split(",") if c]
    exclude = set(x for x in args.exclude_chroms.split(",") if x)
    os.makedirs(args.outdir, exist_ok=True)

    seg_out = open(os.path.join(args.outdir, f"{args.output_prefix}.transmission_segments.tsv"), "w")
    seg_out.write("child\tparent_role\tparent\tchrom\tps\tstart\tend\thap\tn_informative\tn_mismatch\tsupported\n")
    sum_out = open(os.path.join(args.outdir, f"{args.output_prefix}.transmission_summary.tsv"), "w")
    sum_out.write("child\tparent_role\tparent\tchrom\tn_phase_blocks\tn_segments\tn_within_block_switches\t"
                  "n_informative\tn_mismatch\tn_parent_phase_errors\tn_unsupported_segments\n")
    flip_out = open(os.path.join(args.outdir, f"{args.output_prefix}.parent_phase_flips.tsv"), "w")
    flip_out.write("parent_role\tparent\tchrom\tps\tstart\tend\n")
    mend = defaultdict(lambda: [0, 0])     # (child, class, gq bin) -> [sites, errors]
    org_out = {}
    for c in children:
        org_out[c] = gzip.open(os.path.join(args.outdir, f"{c}.origin.tsv.gz"), "wt")
        org_out[c].write("chrom\tpos\tref\talt\tchild_gt\tfather_gt\tmother_gt\torigin\torigin_source\t"
                         "de_novo\tfather_ps\tfather_hap\tmother_ps\tmother_hap\n")
    counts = {c: defaultdict(int) for c in children}

    def process_chrom(chrom, sites):
        if not sites:
            return
        idx, flip_idx = {}, {}
        if chrom not in exclude:
            for role, par, oth in (("father", father, mother), ("mother", mother, father)):
                segs, n_blocks, flips, n_pe = segments_family(
                    sites, children, par, oth, args.error, args.recomb_rate, args.phase_error_rate,
                    args.min_gq, args.min_segment_bp, args.min_segment_sites, args.max_segment_mismatch)
                flip_idx[role] = FlipIndex(flips)
                for fps, lo, hi in flips:
                    flip_out.write(f"{role}\t{par}\t{chrom}\t{fps}\t{lo}\t{hi}\n")
                for c in children:
                    cs = segs[c]
                    idx[(c, role)] = SegIndex(cs)
                    by_ps = defaultdict(int)
                    for s in cs:
                        by_ps[s[0]] += 1
                        seg_out.write(f"{c}\t{role}\t{par}\t{chrom}\t{s[0]}\t{s[1]}\t{s[2]}\t{s[3]}\t{s[4]}\t{s[5]}\t{s[6]}\n")
                    sum_out.write(f"{c}\t{role}\t{par}\t{chrom}\t{n_blocks}\t{len(cs)}\t"
                                  f"{sum(v - 1 for v in by_ps.values())}\t{sum(s[4] for s in cs)}\t{sum(s[5] for s in cs)}\t"
                                  f"{sum(n_pe.values())}\t{sum(1 for s in cs if not s[6])}\n")

        for pos, calls in sites:
            fc, mc = calls[father], calls[mother]
            f, m = fc.alt, mc.alt
            for c in children:
                cc = calls[c]
                a = cc.alt
                if chrom not in exclude and a is not None and f is not None and m is not None and (a or f or m):
                    b = gq_bin((cc, fc, mc))
                    if b:
                        cls = "SNV" if len(calls["_ref"]) == 1 and len(calls["_alt"]) == 1 else "indel"
                        rec = mend[(c, cls, b)]
                        rec[0] += 1
                        rec[1] += 0 if mendelian_ok(a, f, m) else 1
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
                                # h is in the repaired phase: swap back where the VCF phase was wrong
                                hh = h - 1
                                if role in flip_idx and flip_idx[role].swapped(ps, pos):
                                    hh = 1 - hh
                                votes.add(me if pc.alleles[hh] == 1 else them)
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
    flip_out.close()
    with open(os.path.join(args.outdir, f"{args.output_prefix}.mendelian_errors.tsv"), "w") as fh:
        fh.write("child\tclass\tgq_bin\tn_sites\tn_errors\n")
        order = {name: i for i, (_, name) in enumerate(GQ_BINS)}
        for (c, cls, b), (n, e) in sorted(mend.items(), key=lambda kv: (kv[0][0], kv[0][1], order[kv[0][2]])):
            fh.write(f"{c}\t{cls}\t{b}\t{n}\t{e}\n")
    for c in children:
        tot = [sum(v[i] for (cc, cls, _), v in mend.items() if cc == c and cls == "SNV") for i in (0, 1)]
        if tot[0]:
            log(f"{c}: Mendelian errors at SNVs {tot[1]:,} / {tot[0]:,} ({100.0 * tot[1] / tot[0]:.2f}%)")


if __name__ == "__main__":
    main()
