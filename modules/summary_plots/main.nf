// Summary figures + PowerPoint deck for the whole run (bin/summary_plots/make_summary_plots.py).
// Reads the published results directory, so it is started only after every step it
// plots has finished (the `ready` input). Output: <results>/summary_plots/
//   qc/, haplotypes/, modifier/   PDF, png/, tables/ per report
//   summary_plots.pdf             every figure in one bookmarked PDF (pypdf; else from the PNGs)
//   summary_plots.pptx            every figure, one per slide (needs python-pptx)
// A plotting failure never fails the pipeline (errorStrategy 'ignore').

process SUMMARY_PLOTS {

    label 'summary_plots'
    errorStrategy 'ignore'
    // results_dir is a val, so the container engine doesn't mount it on its own
    containerOptions { def d = file(params.results).toAbsolutePath()
                       workflow.containerEngine == 'docker' ? "-v ${d}:${d}" : "--bind ${d}" }
    publishDir "${params.results}", mode: params.publish_mode

    input:
        val(ready)                          // only a start signal
        val(results_dir)                    // absolute path of the published results
        tuple path(ref), path(fai)          // reference + .fai (chromosome lengths)
        path(scripts, stageAs: 'summary_plots_bin/*')
        path(family_json, stageAs: 'family_json/*')   // the pipeline's family JSON, or NO_FILE

    output:
        path("summary_plots"), emit: summary_plots_ch

    script:
    def extra = params.summary_plots_args ?: ''
    def fam = family_json.name != 'NO_FILE' ? "--family-json ${family_json}" : ''
    """
    #!/bin/bash
    set -euo pipefail

    set +u
    source activate rnaseq
    set -u

    # \$HOME is read-only inside the container
    export MPLCONFIGDIR=\$PWD/.matplotlib

    # published files can still be landing when this starts
    sleep ${params.summary_plots_wait != null ? params.summary_plots_wait : 60}

    # python-pptx (deck) and pypdf (combined PDF): use the container's, else install into the task dir
    export PYTHONPATH=\$PWD/.pylib\${PYTHONPATH:+:\$PYTHONPATH}
    pptx_flag=""
    if ! python3 -c 'import pptx' 2>/dev/null; then
        if ! python3 -m pip install --quiet --no-cache-dir --target \$PWD/.pylib python-pptx >pip.log 2>&1; then
            echo "WARNING: python-pptx not available and pip install failed -- figures only, no .pptx" >&2
            cat pip.log >&2 || true
            pptx_flag="--no-pptx"
        fi
    fi
    if ! python3 -c 'import pypdf' 2>/dev/null && ! python3 -c 'import PyPDF2' 2>/dev/null; then
        python3 -m pip install --quiet --no-cache-dir --target \$PWD/.pylib pypdf >>pip.log 2>&1 \
            || echo "WARNING: pypdf not available -- summary_plots.pdf is built from the PNGs" >&2
    fi

    # make_summary_plots.py exits non-zero if any report failed; keep what was made
    python3 summary_plots_bin/make_summary_plots.py \\
        ${results_dir} \\
        -o summary_plots \\
        --fai ${fai} \\
        --threads ${task.cpus} \\
        ${fam} \\
        \$pptx_flag \\
        ${extra} || echo "WARNING: some summary plots failed -- see .command.err" >&2

    test -d summary_plots
    """
}
