#!/usr/bin/env python3
"""
Consolidate per-caller VCFs (alignment-based and assembly-based) for a single
sample into one master VCF. Records, for every variant site, which callers
detected it, how many callers detected it, and keeps each caller's own
genotype (including phase / haplotype block, via GT + PS) as a separate
sample column so haplotype information is not lost in the merge.

Small variants (SNP/indel) are matched by exact (chrom, pos, ref, alt).
Structural variants (INFO/SVTYPE present) are matched by (chrom, svtype)
plus proximity clustering, since breakpoint coordinates rarely agree exactly
across callers. This is a lightweight positional clustering, not a full
breakend-aware SV merge (see --sv-merge-dist).

Two ways to run this:

  1. Explicit, single sample (what the Nextflow module uses):
       consolidate_variants.py --sample S1 \\
           --caller clair3_longphase:alignment:S1.longphase_sv.vcf.gz \\
           --caller sniffles:alignment:S1.sniffles.vcf.gz \\
           --caller dipcall:assembly:S1.dip.vcf.gz \\
           --caller hapdiff:assembly:S1.hapdiff.phased.vcf.gz \\
           --output S1.master.vcf

  2. Auto-discovery over a results/variants-style directory tree, for
     running standalone outside the pipeline (every sample found gets its
     own output file):
       consolidate_variants.py --input-dir /path/to/results --outdir out/

     This recursively scans --input-dir for filenames matching the
     naming convention this pipeline's variant-calling modules use
     (*.longphase_sv.vcf.gz, *.longphase.vcf.gz, *.clair3.vcf.gz,
     *.sniffles.vcf.gz, *.dip.vcf.gz, *.hapdiff.phased.vcf.gz), infers
     the sample ID from each filename, and groups files by sample ID.
     For the small-variant slot it prefers the most-refined file found
     per sample (longphase_sv > longphase > clair3) rather than using
     more than one, since those all trace back to the same clair3 calls.
"""

import argparse
import gzip
import os
import re
import sys
from collections import defaultdict


def opener(path, mode="rt"):
    if path.endswith(".gz"):
        return gzip.open(path, mode)
    return open(path, mode)


def parse_caller_arg(arg):
    parts = arg.split(":", 2)
    if len(parts) != 3:
        sys.exit(f"--caller must be NAME:TYPE:PATH, got: {arg}")
    name, ctype, path = parts
    if ctype not in ("alignment", "assembly"):
        sys.exit(f"--caller TYPE must be 'alignment' or 'assembly', got: {ctype} ({arg})")
    return name, ctype, path


SVTYPE_RE = re.compile(r"(?:^|;)SVTYPE=([^;]+)")
END_RE = re.compile(r"(?:^|;)END=(-?[0-9]+)")
SVLEN_RE = re.compile(r"(?:^|;)SVLEN=(-?[0-9.]+)")
# SV phase: in this pipeline the SV VCF is LONGPHASE_SV's phased SV output,
# which carries phased GT + FORMAT/PS (read first, below). Fallback for older
# inputs -- Sniffles --phase writes its phase-block id to INFO/PHASE instead:
# PHASE=<hp>,<phaseset>,<nSupportingReads>,<nTotalReads>,<qcHP>,<qcPhaseset>
# e.g. PHASE=1,1363,4,4,PASS,PASS -- phaseset "1363" is the same block id a
# read-based phaser like longphase would report as Clair3's PS for the same
# region. Only trust it when Sniffles' own phaseset QC flag (index 5) says PASS.
PHASE_RE = re.compile(r"(?:^|;)PHASE=([^;]+)")


def remap_gt_for_allele(gt, allele_idx):
    """Remap a multiallelic GT onto one split-out ALT allele: the given
    1-based allele index becomes '1' (this record's only ALT); any other
    non-ref allele index becomes '0' (it isn't this record's ALT, and
    isn't ref either, but a single-ALT record has no way to represent a
    third allele -- same lossy convention bcftools norm -m- uses)."""
    if not gt or set(gt) <= {"."} or gt in (".", "./.", ".|."):
        return gt
    sep = "|" if "|" in gt else "/"
    alleles = gt.replace("|", "/").split("/")
    remapped = []
    for a in alleles:
        if a == "." or a == "0":
            remapped.append(a)
        elif a == str(allele_idx):
            remapped.append("1")
        else:
            remapped.append("0")
    return sep.join(remapped)


def parse_vcf(path, caller):
    """Yield one dict per ALT allele in the VCF."""
    records = []
    with opener(path) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            chrom, pos, vid, ref, alt, qual, filt, info = f[:8]
            fmt = f[8] if len(f) > 8 else ""
            sample = f[9] if len(f) > 9 else ""
            gt, ps = "", ""
            if fmt and sample:
                keys = fmt.split(":")
                vals = sample.split(":")
                d = dict(zip(keys, vals))
                gt = d.get("GT", "")
                ps = d.get("PS", "")

            if not ps:
                m = PHASE_RE.search(info)
                if m:
                    phase_fields = m.group(1).split(",")
                    if len(phase_fields) >= 6 and phase_fields[5] == "PASS" and phase_fields[1] not in ("", "NULL"):
                        ps = phase_fields[1]

            m = SVTYPE_RE.search(info)
            svtype = m.group(1) if m else None
            m = END_RE.search(info)
            end = int(m.group(1)) if m else None
            m = SVLEN_RE.search(info)
            svlen = int(float(m.group(1))) if m else None

            alt_alleles = [a for a in alt.split(",") if a not in (".", "")]
            multiallelic = len(alt_alleles) > 1
            for i, a in enumerate(alt_alleles, start=1):
                records.append(
                    {
                        "chrom": chrom,
                        "pos": int(pos),
                        "vid": vid,
                        "ref": ref,
                        "alt": a,
                        "qual": qual,
                        "filter": filt,
                        "caller": caller,
                        "gt": remap_gt_for_allele(gt, i) if multiallelic else gt,
                        "ps": ps,
                        "svtype": svtype,
                        "end": end,
                        "svlen": svlen,
                    }
                )
    return records


# ------------------------------------------------------------------ parent of origin
#
# Trio mode only (--father-vcf/--mother-vcf given). Every site gets
# INFO/ORIGIN = paternal | maternal | both | unknown, i.e. which parental
# haplotype the child's ALT is on, so the master VCF carries haplotype
# identity for small variants and SVs in one comparable label (their PS
# values are not comparable: in trio mode small-variant blocks come from
# WhatsHap, SV blocks from LONGPHASE_SV).
#   small variants, in order:
#     homozygous                        -> both
#     parents' genotypes decide it      -> mendelian     (father 0/0 + mother
#                                          carries ALT -> maternal, etc.)
#     child's phase block               -> phase_block   (block HP1 assigned to a
#                                          parent by voting over that block's
#                                          Mendelian-informative phased het SNVs)
#   SVs: bin/sv_trio_origin.py's call, matched by Sniffles ID -> sv_trio_origin
# A site absent from a parent's Clair3 VCF is taken as hom-ref (Clair3 writes
# variant sites only). INFO/DE_NOVO: ALT in neither parent.

def gt_class(gt):
    """'ref' / 'het' / 'hom' / None (missing) for a single-ALT GT."""
    alleles = [a for a in (gt or "").replace("|", "/").split("/") if a not in (".", "")]
    if not alleles:
        return None
    nonref = [a for a in alleles if a != "0"]
    if not nonref:
        return "ref"
    return "hom" if len(nonref) == len(alleles) else "het"


def alt_origin(father, mother):
    """Which parent transmitted a child-het ALT, from parental classes, or None."""
    f_alt, m_alt = father in ("het", "hom"), mother in ("het", "hom")
    if father == "ref" and m_alt:
        return "maternal"
    if mother == "ref" and f_alt:
        return "paternal"
    if father == "hom" and mother == "het":
        return "paternal"
    if mother == "hom" and father == "het":
        return "maternal"
    return None


OTHER_PARENT = {"paternal": "maternal", "maternal": "paternal"}


def read_parent_classes(path, wanted):
    """{(chrom,pos,ref,alt): class} for wanted small-variant keys; multiallelic
    records are split per ALT, same as parse_vcf."""
    out = {}
    with opener(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t", 10)
            if len(f) < 10:
                continue
            alts = f[4].split(",")
            gt = dict(zip(f[8].split(":"), f[9].split(":"))).get("GT", "")
            for i, a in enumerate(alts, start=1):
                key = (f[0], int(f[1]), f[3], a)
                if key in wanted:
                    out[key] = gt_class(remap_gt_for_allele(gt, i) if len(alts) > 1 else gt)
    return out


def read_origin_tsv(path):
    """bin/transmission_hmm.py <child>.origin.tsv.gz ->
    ({key: (origin, source, de_novo)}, {key: (PAT_HAP, MAT_HAP)}), key = (chrom,pos,ref,alt).
    PAT_HAP / MAT_HAP = '<parent phase block>:<1|2>' or None."""
    out, haps = {}, {}
    if not path or os.path.basename(path) == "NO_FILE" or not os.path.exists(path):
        return out, haps

    def hap(ps, h):
        return f"{ps}:{h}" if ps not in (".", "") and h not in (".", "") else None

    with opener(path) as fh:
        col = {h: i for i, h in enumerate(fh.readline().rstrip("\n").split("\t"))}
        for line in fh:
            x = line.rstrip("\n").split("\t")
            key = (x[col["chrom"]], int(x[col["pos"]]), x[col["ref"]], x[col["alt"]])
            out[key] = (x[col["origin"]], x[col["origin_source"]], x[col["de_novo"]] == "1")
            ph = (hap(x[col["father_ps"]], x[col["father_hap"]]), hap(x[col["mother_ps"]], x[col["mother_hap"]]))
            if ph != (None, None):
                haps[key] = ph
    return out, haps


class ParentOrigin:
    def __init__(self, small_records, father_vcf, mother_vcf, sv_origin_tsv,
                 min_informative=3, min_agreement=0.8, origin_tsv=None):
        # small-variant ORIGIN from the transmission HMM (transmission_hmm.py)
        # when given; sites it doesn't list fall back to the rules below
        self.small_origin, self.small_haps = read_origin_tsv(origin_tsv)
        wanted = {(r["chrom"], r["pos"], r["ref"], r["alt"]) for r in small_records}
        self.father = read_parent_classes(father_vcf, wanted)
        self.mother = read_parent_classes(mother_vcf, wanted)

        # phase block -> parent of HP1 (first allele of the phased GT)
        votes = defaultdict(lambda: {"paternal": 0, "maternal": 0})
        span = {}
        for r in small_records:
            if (len(r["ref"]) != 1 or len(r["alt"]) != 1 or r["gt"] not in ("0|1", "1|0")
                    or r["ps"] in ("", ".")):
                continue
            o = self.mendelian(r)
            if o is None:
                continue
            hp1 = o if r["gt"][0] == "1" else OTHER_PARENT[o]
            bk = (r["chrom"], r["ps"])
            votes[bk][hp1] += 1
            lo, hi = span.get(bk, (r["pos"], r["pos"]))
            span[bk] = (min(lo, r["pos"]), max(hi, r["pos"]))
        self.block_hp1 = {}
        self.block_rows = []
        for bk, c in votes.items():
            n = c["paternal"] + c["maternal"]
            top = max(c, key=c.get)
            agree = c[top] / float(n)
            call = top if n >= min_informative and agree >= min_agreement else ""
            if call:
                self.block_hp1[bk] = call
            self.block_rows.append((bk[0], bk[1], span[bk][0], span[bk][1], n,
                                    c["paternal"], c["maternal"], f"{agree:.3f}", call))
        self.block_rows.sort(key=lambda r: (r[0], r[2]))

        # SV parent of origin, by Sniffles ID
        self.sv = {}
        if sv_origin_tsv and os.path.basename(sv_origin_tsv) != "NO_FILE" and os.path.exists(sv_origin_tsv):
            with open(sv_origin_tsv) as fh:
                header = fh.readline().rstrip("\n").split("\t")
                for line in fh:
                    row = dict(zip(header, line.rstrip("\n").split("\t")))
                    self.sv[row["ID"]] = (row.get("origin", ""), row.get("transmission", ""))
        sys.stderr.write(
            f"[consolidate_variants] parent of origin: {len(self.small_origin)} transmission-HMM labels, "
            f"{len(self.block_hp1)}/{len(votes)} phase blocks assigned, {len(self.sv)} SV origin calls\n")

    def parent_classes(self, r):
        key = (r["chrom"], r["pos"], r["ref"], r["alt"])
        return self.father.get(key, "ref"), self.mother.get(key, "ref")

    def mendelian(self, r):
        return alt_origin(*self.parent_classes(r))

    def site(self, site, calls):
        """(origin, source, de_novo) for one master-VCF site."""
        if site["svtype"]:
            m = calls.get("sniffles")
            if m is None:
                return "unknown", "", False
            if gt_class(m["gt"]) == "hom":
                return "both", "homozygous", False
            origin, trans = self.sv.get(m["vid"], ("", ""))
            de_novo = trans == "not_in_parents"
            return (origin, "sv_trio_origin", de_novo) if origin else ("unknown", "", de_novo)

        m = next((calls[c] for c in ("clair3_longphase", "clair3") if c in calls), None)
        if m is None:
            return "unknown", "", False
        hit = self.small_origin.get((m["chrom"], m["pos"], m["ref"], m["alt"]))
        if hit:
            return hit
        cls = gt_class(m["gt"])
        if cls == "hom":
            return "both", "homozygous", False
        if cls != "het":
            return "unknown", "", False
        f, mo = self.parent_classes(m)
        o = alt_origin(f, mo)
        if o:
            return o, "mendelian", False
        de_novo = f == "ref" and mo == "ref"
        if m["gt"] in ("0|1", "1|0") and m["ps"] not in ("", "."):
            hp1 = self.block_hp1.get((m["chrom"], m["ps"]))
            if hp1:
                return (hp1 if m["gt"][0] == "1" else OTHER_PARENT[hp1]), "phase_block", de_novo
        return "unknown", "", de_novo

    def haps(self, site, calls):
        """(PAT_HAP, MAT_HAP) for a small-variant site, from the transmission HMM."""
        if site["svtype"]:
            return None, None
        m = next((calls[c] for c in ("clair3_longphase", "clair3") if c in calls), None)
        if m is None:
            return None, None
        return self.small_haps.get((m["chrom"], m["pos"], m["ref"], m["alt"]), (None, None))

    def write_blocks(self, path, sample):
        with open(path, "w") as out:
            out.write("CHILD\tCHROM\tPS\tfirst_informative_pos\tlast_informative_pos\tn_informative\t"
                      "n_hp1_paternal\tn_hp1_maternal\tagreement\tHP1_origin\n")
            for row in self.block_rows:
                out.write(sample + "\t" + "\t".join(str(x) for x in row) + "\n")


def cluster_svs(sv_records, merge_dist):
    """Greedy proximity clustering of SV records: same chrom + svtype,
    start positions within merge_dist of the running cluster start."""
    sv_records = sorted(
        sv_records, key=lambda r: (r["chrom"], r["svtype"] or "", r["pos"])
    )
    clusters = []
    current = None
    for rec in sv_records:
        if (
            current is not None
            and rec["chrom"] == current["chrom"]
            and (rec["svtype"] or "") == (current["svtype"] or "")
            and rec["pos"] - current["cluster_pos"] <= merge_dist
        ):
            current["members"].append(rec)
            current["cluster_pos"] = rec["pos"]
        else:
            if current is not None:
                clusters.append(current)
            current = {
                "chrom": rec["chrom"],
                "svtype": rec["svtype"],
                "pos": rec["pos"],
                "cluster_pos": rec["pos"],
                "members": [rec],
            }
    if current is not None:
        clusters.append(current)
    return clusters


def build_sites(all_records, merge_dist):
    small = {}
    sv = []
    for rec in all_records:
        if rec["svtype"]:
            sv.append(rec)
        else:
            key = (rec["chrom"], rec["pos"], rec["ref"], rec["alt"])
            small.setdefault(key, []).append(rec)

    sites = []
    for (chrom, pos, ref, alt), members in small.items():
        sites.append(
            {
                "chrom": chrom,
                "pos": pos,
                "ref": ref,
                "alt": alt,
                "svtype": None,
                "end": None,
                "members": members,
            }
        )

    for cluster in cluster_svs(sv, merge_dist):
        members = cluster["members"]
        ends = [m["end"] for m in members if m["end"] is not None]
        svlens = [m.get("svlen") for m in members if m.get("svlen") is not None]
        sites.append(
            {
                "chrom": cluster["chrom"],
                "pos": min(m["pos"] for m in members),
                "ref": "N",
                "alt": f"<{cluster['svtype'] or 'SV'}>",
                "svtype": cluster["svtype"],
                "end": max(ends) if ends else None,
                # the supporting call with the largest |SVLEN| (sign kept: DEL negative)
                "svlen": max(svlens, key=abs) if svlens else None,
                "members": members,
            }
        )

    sites.sort(key=lambda s: (s["chrom"], s["pos"]))
    return sites


# (filename-suffix regex, caller name, caller type) -- checked in order, first
# match per sample wins. Grouped so the small-variant family (all downstream
# of clair3) only ever contributes one caller per sample.
SMALL_VARIANT_PATTERNS = [
    (re.compile(r"\.longphase_sv\.vcf\.gz$"), "clair3_longphase", "alignment"),
    (re.compile(r"\.longphase\.vcf\.gz$"), "clair3_longphase", "alignment"),
    (re.compile(r"\.clair3\.vcf\.gz$"), "clair3", "alignment"),
]
STANDALONE_PATTERNS = [
    (re.compile(r"\.sniffles\.vcf\.gz$"), "sniffles", "alignment"),
    (re.compile(r"\.dip\.vcf\.gz$"), "dipcall", "assembly"),
    (re.compile(r"\.hapdiff\.phased\.vcf\.gz$"), "hapdiff", "assembly"),
]
CALLER_PRIORITY = ["clair3_longphase", "clair3", "sniffles", "dipcall", "hapdiff"]


def discover_samples(input_dir):
    """Walk input_dir and group recognized per-caller VCFs by sample ID.

    Returns {sample_id: {caller_name: (type, path)}}.
    """
    all_files = []
    for root, _, files in os.walk(input_dir):
        for fname in files:
            all_files.append((fname, os.path.join(root, fname)))

    samples = defaultdict(dict)

    small_variant_done = set()
    for pattern, caller_name, ctype in SMALL_VARIANT_PATTERNS:
        for fname, path in all_files:
            m = pattern.search(fname)
            if not m or fname[: m.start()] in small_variant_done:
                continue
            sample = fname[: m.start()]
            samples[sample][caller_name] = (ctype, path)
            small_variant_done.add(sample)

    for pattern, caller_name, ctype in STANDALONE_PATTERNS:
        for fname, path in all_files:
            m = pattern.search(fname)
            if not m:
                continue
            sample = fname[: m.start()]
            samples[sample][caller_name] = (ctype, path)

    return samples


def write_master_vcf(output_path, sample, callers, caller_type, sites, origin=None):
    out = opener(output_path, "wt") if output_path.endswith(".gz") else open(
        output_path, "wt"
    )
    with out:
        out.write("##fileformat=VCFv4.2\n")
        out.write(f"##source=consolidate_variants.py (sample={sample})\n")
        out.write(
            f"##consolidate_variants_callers={','.join(f'{c}:{caller_type[c]}' for c in callers)}\n"
        )
        out.write('##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">\n')
        out.write('##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant (SV clusters: max END across supporting callers)">\n')
        out.write('##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="SV length from the supporting callers (largest |SVLEN|; insertions have END = POS, so this is their size)">\n')
        out.write('##INFO=<ID=NUM_CALLERS,Number=1,Type=Integer,Description="Number of variant callers that detected this variant">\n')
        out.write('##INFO=<ID=CALLERS,Number=.,Type=String,Description="Names of variant callers that detected this variant">\n')
        out.write('##INFO=<ID=NUM_ALIGNMENT_CALLERS,Number=1,Type=Integer,Description="Number of alignment-based callers that detected this variant">\n')
        out.write('##INFO=<ID=NUM_ASSEMBLY_CALLERS,Number=1,Type=Integer,Description="Number of assembly-based callers that detected this variant">\n')
        if origin is not None:
            out.write('##INFO=<ID=ORIGIN,Number=1,Type=String,Description="Parental haplotype carrying the ALT: paternal, maternal, both (homozygous) or unknown">\n')
            out.write('##INFO=<ID=ORIGIN_SOURCE,Number=1,Type=String,Description="How ORIGIN was assigned: mendelian, mendelian_one_parent (other parent uncalled), transmission (HMM), homozygous, phase_block, sv_trio_origin (conflict = transmission evidence disagreed)">\n')
            out.write('##INFO=<ID=DE_NOVO,Number=0,Type=Flag,Description="ALT absent from both parents">\n')
            out.write('##INFO=<ID=PAT_HAP,Number=1,Type=String,Description="Which of the father\'s two haplotypes this child carries here, as <father phase block>:<1|2> (transmission HMM). Comparable between siblings within the same father phase block">\n')
            out.write('##INFO=<ID=MAT_HAP,Number=1,Type=String,Description="Which of the mother\'s two haplotypes this child carries here, as <mother phase block>:<1|2> (transmission HMM). Comparable between siblings within the same mother phase block">\n')
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype as reported by this caller (phased with | when the caller phased it)">\n')
        out.write('##FORMAT=<ID=PS,Number=1,Type=String,Description="Phase set ID as reported by this caller, if phased">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(callers) + "\n")
        origin_counts = defaultdict(int)

        for i, site in enumerate(sites):
            calls = {}
            for m in site["members"]:
                # keep the first call seen per caller at this site
                calls.setdefault(m["caller"], m)

            detected = sorted(calls.keys(), key=callers.index)
            n_align = sum(1 for c in detected if caller_type[c] == "alignment")
            n_asm = sum(1 for c in detected if caller_type[c] == "assembly")

            if site["svtype"]:
                vid = f"{site['chrom']}_{site['pos']}_{site['svtype']}_{i}"
            else:
                vid = f"{site['chrom']}_{site['pos']}_{site['ref']}_{site['alt']}"

            info_fields = [
                f"NUM_CALLERS={len(detected)}",
                f"CALLERS={','.join(detected)}",
                f"NUM_ALIGNMENT_CALLERS={n_align}",
                f"NUM_ASSEMBLY_CALLERS={n_asm}",
            ]
            if site["svtype"]:
                info_fields.insert(0, f"SVTYPE={site['svtype']}")
                if site["end"] is not None:
                    info_fields.insert(1, f"END={site['end']}")
                if site.get("svlen") is not None:
                    info_fields.insert(2 if site["end"] is not None else 1, f"SVLEN={site['svlen']}")
            if origin is not None:
                o, src, de_novo = origin.site(site, calls)
                info_fields.append(f"ORIGIN={o}")
                if src:
                    info_fields.append(f"ORIGIN_SOURCE={src}")
                if de_novo:
                    info_fields.append("DE_NOVO")
                pat_hap, mat_hap = origin.haps(site, calls)
                if pat_hap:
                    info_fields.append(f"PAT_HAP={pat_hap}")
                if mat_hap:
                    info_fields.append(f"MAT_HAP={mat_hap}")
                origin_counts[(o, src)] += 1

            row = [
                site["chrom"],
                str(site["pos"]),
                vid,
                site["ref"],
                site["alt"],
                ".",
                ".",
                ";".join(info_fields),
                "GT:PS",
            ]
            for c in callers:
                m = calls.get(c)
                if m is None:
                    row.append("./.:.")
                else:
                    gt = m["gt"] or "./."
                    ps = m["ps"] or "."
                    row.append(f"{gt}:{ps}")
            out.write("\t".join(row) + "\n")

    sys.stderr.write(
        f"[consolidate_variants] {sample}: {len(sites)} sites from "
        f"{len(callers)} callers ({', '.join(callers)}) -> {output_path}\n"
    )
    if origin is not None:
        sys.stderr.write("[consolidate_variants] ORIGIN: " + ", ".join(
            f"{o}{'/' + s if s else ''}={n}" for (o, s), n in sorted(origin_counts.items(), key=lambda kv: -kv[1])) + "\n")


def run_explicit(args):
    callers = []
    caller_type = {}
    all_records = []
    for arg in args.caller:
        name, ctype, path = parse_caller_arg(arg)
        callers.append(name)
        caller_type[name] = ctype
        if path == "NO_FILE":
            continue
        try:
            recs = parse_vcf(path, name)
        except (FileNotFoundError, OSError):
            recs = []
        if not recs:
            continue
        all_records.extend(recs)

    sites = build_sites(all_records, args.sv_merge_dist)

    origin = None
    if args.father_vcf and args.mother_vcf and "NO_FILE" not in (
            os.path.basename(args.father_vcf), os.path.basename(args.mother_vcf)):
        small = [r for r in all_records if r["caller"] in ("clair3_longphase", "clair3") and not r["svtype"]]
        origin = ParentOrigin(small, args.father_vcf, args.mother_vcf, args.sv_origin,
                              origin_tsv=args.origin_tsv)
        if args.block_output:
            origin.write_blocks(args.block_output, args.sample)

    write_master_vcf(args.output, args.sample, callers, caller_type, sites, origin)


def run_discovery(args):
    samples = discover_samples(args.input_dir)
    if not samples:
        sys.exit(f"No recognizable caller VCFs found under {args.input_dir}")

    os.makedirs(args.outdir, exist_ok=True)

    for sample, found in sorted(samples.items()):
        callers = sorted(found.keys(), key=CALLER_PRIORITY.index)
        caller_type = {name: found[name][0] for name in callers}

        all_records = []
        for name in callers:
            _ctype, path = found[name]
            try:
                all_records.extend(parse_vcf(path, name))
            except (FileNotFoundError, OSError) as e:
                sys.stderr.write(f"[consolidate_variants] {sample}: skipping {name} ({path}): {e}\n")

        missing = [c for c in CALLER_PRIORITY if c not in callers and not (
            c in ("clair3_longphase", "clair3") and any(x in callers for x in ("clair3_longphase", "clair3"))
        )]
        if missing:
            sys.stderr.write(f"[consolidate_variants] {sample}: no VCF found for {', '.join(missing)}\n")

        sites = build_sites(all_records, args.sv_merge_dist)
        output_path = os.path.join(args.outdir, f"{sample}.master.vcf")
        write_master_vcf(output_path, sample, callers, caller_type, sites)


def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument(
        "--caller",
        action="append",
        help="NAME:TYPE:PATH, TYPE is 'alignment' or 'assembly'; repeatable. "
        "PATH of 'NO_FILE' (or a missing/empty file) is skipped. "
        "Single-sample mode; requires --sample and --output.",
    )
    mode.add_argument(
        "--input-dir",
        help="Recursively scan this directory for per-caller VCFs and "
        "auto-consolidate every sample found. Requires --outdir.",
    )
    p.add_argument("--sample", help="Sample ID (required with --caller)")
    p.add_argument("--output", help="Output VCF path, .vcf or .vcf.gz (required with --caller)")
    p.add_argument("--outdir", help="Output directory, one <sample>.master.vcf per sample (required with --input-dir)")
    p.add_argument(
        "--sv-merge-dist",
        type=int,
        default=500,
        help="Max bp between SV start positions (same chrom+SVTYPE) to be "
        "merged into one site (default: 500)",
    )
    p.add_argument("--father-vcf", help="Trio mode: father's Clair3 VCF -> INFO/ORIGIN on every site")
    p.add_argument("--mother-vcf", help="Trio mode: mother's Clair3 VCF")
    p.add_argument("--sv-origin", help="Trio mode: bin/sv_trio_origin.py output for this child (SV ORIGIN)")
    p.add_argument("--block-output", help="Trio mode: write per-phase-block HP1 parent assignments here")
    p.add_argument("--origin-tsv", help="Trio mode: bin/transmission_hmm.py <child>.origin.tsv.gz "
                   "(small-variant ORIGIN from the transmission HMM; takes precedence)")
    args = p.parse_args()

    if args.caller:
        if not (args.sample and args.output):
            p.error("--caller mode requires --sample and --output")
        run_explicit(args)
    else:
        if not args.outdir:
            p.error("--input-dir mode requires --outdir")
        run_discovery(args)


if __name__ == "__main__":
    main()
