#!/usr/bin/env python3
"""
Run every summary plot script on one results directory.

    make_summary_plots.py <results_dir> [-o OUT] [--fai ref.fa.fai] [--background] [--skip-alignment]

Writes OUT/modifier, OUT/haplotypes, OUT/qc (default OUT = <results>/summary_plots),
each with a combined PDF, png/ and tables/, then OUT/summary_plots.pptx with
every figure (needs python-pptx; --no-pptx to skip). A script that fails is
reported and the others still run.
"""
import argparse
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results")
    ap.add_argument("-o", "--outdir")
    ap.add_argument("--fai", help="reference .fai (chromosome lengths for the genome views)")
    ap.add_argument("--background", action="store_true", help="genome-wide region counts from the snpEff VCFs (slow)")
    ap.add_argument("--skip-alignment", action="store_true", help="skip the BAM-based alignment figures")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--no-pptx", action="store_true", help="don't build summary_plots.pptx")
    ap.add_argument("--family-json", help="the pipeline's family JSON (default: families from 07_haplotypes)")
    args = ap.parse_args()
    out = args.outdir or os.path.join(args.results, "summary_plots")
    fai = ["--fai", args.fai] if args.fai else []
    fam = ["--family-json", args.family_json] if args.family_json else []
    runs = [
        ("plot_read_alignment_qc.py", ["-o", os.path.join(out, "qc"), "--threads", str(args.threads)]
         + (["--skip-alignment"] if args.skip_alignment else []) + fam),
        ("plot_haplotype_qc.py", ["-o", os.path.join(out, "haplotypes")] + fai + fam),
        ("plot_modifier_summary.py", ["-o", os.path.join(out, "modifier")] + fai + fam
         + (["--background"] if args.background else [])),
    ]
    failed = []
    for script, extra in runs:
        cmd = [sys.executable, os.path.join(HERE, script), args.results] + extra
        sys.stderr.write("\n== %s\n" % " ".join(cmd))
        if subprocess.call(cmd) != 0:
            failed.append(script)
    if not args.no_pptx:
        cmd = [sys.executable, os.path.join(HERE, "make_summary_pptx.py"), out,
               "--source", os.path.abspath(args.results)]
        sys.stderr.write("\n== %s\n" % " ".join(cmd))
        if subprocess.call(cmd) != 0:
            failed.append("make_summary_pptx.py")
    if failed:
        sys.exit("failed: " + ", ".join(failed))


if __name__ == "__main__":
    main()
