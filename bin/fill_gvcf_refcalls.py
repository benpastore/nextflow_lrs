#!/usr/bin/env python3
"""
Fill missing genotypes in a merged family VCF from each member's gVCF.

Why: Clair3's VCF lists variant sites only. After `bcftools merge`, a member
with no call at a site shows ./., which could mean "confidently reference"
or "no data". Transmission inference needs to tell those apart (father het +
child 0/0 is an informative site; father het + child no-data is not).

Rule, per member, per site where that member's GT is missing:
  the member's gVCF has hom-ref record(s) (GT 0/0: reference blocks or
  RefCall sites) covering the site's whole REF span, each with GQ >= -min_gq
      -> GT set to 0/0 (other FORMAT fields left missing)
  otherwise (no coverage, low GQ, or a non-reference / filtered call there)
      -> left missing

Reads the merged VCF (.vcf / .vcf.gz) and writes plain VCF to stdout.
Each gVCF must be bgzipped + tabix-indexed; it is queried one chromosome at a
time with `bcftools query` (bcftools must be on PATH).

    fill_gvcf_refcalls.py -vcf merged.vcf.gz \\
        -gvcf CHILD1=child1.gvcf.gz -gvcf FATHER=father.gvcf.gz ... \\
        -min_gq 20 > filled.vcf
"""
import argparse
import bisect
import gzip
import subprocess
import sys
from collections import defaultdict

MISSING_GT = {".", "./.", ".|."}


def log(msg):
    sys.stderr.write(f"[fill_gvcf_refcalls] {msg}\n")


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def load_refblocks(gvcf, chrom, min_gq):
    """Sorted (starts, ends) of hom-ref records with GQ >= min_gq on chrom."""
    cmd = ["bcftools", "query", "-r", chrom, "-i", 'GT="RR"', "-f", "%POS\t%END\t[%GQ]\n", gvcf]
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    if p.returncode != 0:
        # e.g. chromosome absent from this gVCF's index -> nothing covered
        log(f"{gvcf}: no hom-ref records read on {chrom} ({p.stderr.strip().splitlines()[-1:] or ''})")
        return [], []
    blocks = []
    for line in p.stdout.splitlines():
        pos, end, gq = line.split("\t")
        try:
            if gq in (".", "") or float(gq) < min_gq:
                continue
        except ValueError:
            continue
        blocks.append((int(pos), int(end)))
    blocks.sort()
    return [b[0] for b in blocks], [b[1] for b in blocks]


def covered(starts, ends, pos, end):
    """True if [pos, end] is covered by consecutive blocks."""
    i = bisect.bisect_right(starts, pos) - 1
    if i < 0 or ends[i] < pos:
        return False
    reach = ends[i]
    while reach < end:
        i += 1
        if i >= len(starts) or starts[i] > reach + 1:
            return False
        reach = max(reach, ends[i])
    return True


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-vcf", required=True, help="merged family VCF")
    p.add_argument("-gvcf", action="append", required=True, help="SAMPLE=path.gvcf.gz (repeatable)")
    p.add_argument("-min_gq", type=float, default=20)
    args = p.parse_args()

    gvcfs = dict(x.split("=", 1) for x in args.gvcf)
    out = sys.stdout
    samples = []
    cur_chrom = None
    blocks = {}
    filled = defaultdict(int)
    still_missing = defaultdict(int)

    with opener(args.vcf) as fh:
        for line in fh:
            if line.startswith("##"):
                out.write(line)
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                absent = [s for s in samples if s not in gvcfs]
                if absent:
                    log(f"no gVCF for {', '.join(absent)} -- their missing genotypes stay missing")
                out.write(f"##fill_gvcf_refcalls=missing GT set to 0/0 where the member's gVCF is hom-ref with GQ>={args.min_gq:g}\n")
                out.write(line)
                continue

            f = line.rstrip("\n").split("\t")
            chrom, pos, ref = f[0], int(f[1]), f[3]
            if chrom != cur_chrom:
                cur_chrom = chrom
                blocks = {s: load_refblocks(gvcfs[s], chrom, args.min_gq) for s in samples if s in gvcfs}
            end = pos + len(ref) - 1

            fmt = f[8].split(":")
            if not fmt or fmt[0] != "GT":
                out.write(line)
                continue
            for j, s in enumerate(samples):
                vals = f[9 + j].split(":")
                if vals[0] not in MISSING_GT:
                    continue
                if s in blocks and covered(blocks[s][0], blocks[s][1], pos, end):
                    vals[0] = "0/0"
                    f[9 + j] = ":".join(vals)
                    filled[s] += 1
                else:
                    still_missing[s] += 1
            out.write("\t".join(f) + "\n")

    for s in samples:
        log(f"{s}: {filled[s]:,} missing GTs filled as 0/0, {still_missing[s]:,} left missing")


if __name__ == "__main__":
    main()
