#!/usr/bin/env python3
"""
IGV tracks from transmission_hmm.py's segments (FAM.transmission_segments.tsv).

Per child, per parent -- which of the parent's two haplotypes the child
carries (colour = hap; name = F1/F2 or M1/M2 + the parent's phase block):
    <child>.paternal_hap.bed     F1 dark blue, F2 light blue
    <child>.maternal_hap.bed     M1 dark red,  M2 pink
Per pair of children, per parent -- same or different parental haplotype
(only where both children's segments are in the same parent phase block):
    <c1>__<c2>.paternal_sharing.bed / .maternal_sharing.bed
        same = green, different = orange

Hap numbers (1/2) are only comparable inside one parent phase block, so the
colour of F1 in one block has no relation to F1 in the next; within a
block, every child uses the same F1/F2, which is what the sharing tracks use.

    transmission_bed.py -segments FAM.transmission_segments.tsv -outdir igv
"""
import argparse
import itertools
import os
from collections import defaultdict

COLOR = {("father", "1"): "31,78,160", ("father", "2"): "125,170,230",
         ("mother", "1"): "170,30,40", ("mother", "2"): "240,140,150"}
SHARE_COLOR = {"same": "40,150,60", "different": "235,130,20"}
WORD = {"father": "paternal", "mother": "maternal"}
LETTER = {"father": "F", "mother": "M"}


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-segments", required=True)
    p.add_argument("-outdir", default="igv")
    args = p.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    segs = defaultdict(list)    # (child, role) -> [(chrom, ps, start, end, hap)]
    with open(args.segments) as f:
        col = {h: i for i, h in enumerate(f.readline().rstrip("\n").split("\t"))}
        for line in f:
            x = line.rstrip("\n").split("\t")
            segs[(x[col["child"]], x[col["parent_role"]])].append(
                (x[col["chrom"]], x[col["ps"]], int(x[col["start"]]), int(x[col["end"]]), x[col["hap"]]))

    children = sorted({c for c, _ in segs})
    for c in children:
        for role in ("father", "mother"):
            path = os.path.join(args.outdir, f"{c}.{WORD[role]}_hap.bed")
            with open(path, "w") as out:
                out.write(f'track name="{c} {WORD[role]} hap" itemRgb=On\n')
                for chrom, ps, s, e, h in sorted(segs.get((c, role), [])):
                    out.write(f"{chrom}\t{s - 1}\t{e}\t{LETTER[role]}{h}_ps{ps}\t0\t.\t{s - 1}\t{e}\t{COLOR[(role, h)]}\n")

    for c1, c2 in itertools.combinations(children, 2):
        for role in ("father", "mother"):
            by_block = defaultdict(list)
            for chrom, ps, s, e, h in segs.get((c2, role), []):
                by_block[(chrom, ps)].append((s, e, h))
            rows = []
            for chrom, ps, s1, e1, h1 in segs.get((c1, role), []):
                for s2, e2, h2 in by_block.get((chrom, ps), []):
                    s, e = max(s1, s2), min(e1, e2)
                    if s <= e:
                        rows.append((chrom, s, e, "same" if h1 == h2 else "different", ps))
            path = os.path.join(args.outdir, f"{c1}__{c2}.{WORD[role]}_sharing.bed")
            with open(path, "w") as out:
                out.write(f'track name="{c1} vs {c2} {WORD[role]}" itemRgb=On\n')
                for chrom, s, e, state, ps in sorted(rows):
                    out.write(f"{chrom}\t{s - 1}\t{e}\t{state}_ps{ps}\t0\t.\t{s - 1}\t{e}\t{SHARE_COLOR[state]}\n")


if __name__ == "__main__":
    main()
