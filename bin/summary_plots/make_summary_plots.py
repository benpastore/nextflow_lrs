#!/usr/bin/env python3
"""
Run every summary plot script on one results directory.

    make_summary_plots.py <results_dir> [-o OUT] [--fai ref.fa.fai] [--background] [--skip-alignment]

Writes OUT/modifier, OUT/haplotypes, OUT/qc (default OUT = <results>/summary_plots),
each with a combined PDF, png/ and tables/, then
  OUT/summary_plots.pdf   every figure in one PDF, bookmarked by section and figure
                          (vector pages merged with pypdf; without pypdf, built from the PNGs)
  OUT/summary_plots.pptx  every figure, one per slide (needs python-pptx; --no-pptx to skip)
A script that fails is reported and the others still run.
"""
import argparse
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SECTIONS = [("qc", "Reads and alignment"), ("haplotypes", "Haplotypes"), ("modifier", "Modifier evidence")]


def sections(out):
    """[(section title, report pdf, [figure dict])] for every report that wrote figures."""
    found = []
    for name, title in SECTIONS:
        d = os.path.join(out, name)
        man = os.path.join(d, "figures.json")
        if not os.path.exists(man):
            continue
        with open(man) as fh:
            figs = json.load(fh).get("figures", [])
        for f in figs:
            f["png"] = os.path.join(d, f["png"])
        if figs:
            found.append((title, os.path.join(d, name + ".pdf"), figs))
    return found


def combined_pdf(out, path):
    """Merge every report's PDF into one, with a bookmark per section and figure."""
    secs = sections(out)
    if not secs:
        sys.stderr.write("combined PDF: no figures\n")
        return False
    try:
        from pypdf import PdfReader, PdfWriter
    except ImportError:
        try:
            from PyPDF2 import PdfReader, PdfWriter
        except ImportError:
            PdfReader = None
    if PdfReader is not None:
        w = PdfWriter()
        add_mark = getattr(w, "add_outline_item", None) or getattr(w, "addBookmark")
        for title, pdf, figs in secs:
            if not os.path.exists(pdf):
                continue
            start = len(w.pages)
            for pg in PdfReader(pdf).pages:
                w.add_page(pg)
            parent = add_mark(title, start)
            for i, f in enumerate(figs[:len(w.pages) - start]):
                add_mark(f["title"], start + i, parent=parent)
        with open(path, "wb") as fh:
            w.write(fh)
        return True
    # fallback: one page per PNG (raster), section title pages in between
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.image as mpimg
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    with PdfPages(path) as pdf:
        for title, _, figs in secs:
            fig = plt.figure(figsize=(11, 8.5))
            fig.text(0.08, 0.5, title, fontsize=28, fontweight="bold", va="center")
            pdf.savefig(fig)
            plt.close(fig)
            for f in figs:
                if not os.path.exists(f["png"]):
                    continue
                img = mpimg.imread(f["png"])
                h, w = img.shape[:2]
                fig = plt.figure(figsize=(11, 11 * h / w))
                ax = fig.add_axes([0, 0, 1, 1])
                ax.imshow(img)
                ax.axis("off")
                pdf.savefig(fig, dpi=200)
                plt.close(fig)
    sys.stderr.write("combined PDF: pypdf not available, built from the PNGs\n")
    return True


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
    pdf = os.path.join(out, "summary_plots.pdf")
    try:
        if combined_pdf(out, pdf):
            sys.stderr.write("\n== combined PDF -> %s\n" % pdf)
    except Exception as e:  # never lose the deck over the PDF
        sys.stderr.write("combined PDF failed: %s\n" % e)
        failed.append("summary_plots.pdf")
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
