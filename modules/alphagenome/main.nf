// AlphaGenome scoring of mild / severe recurrent-gene variants (CHM13 -> hg38 liftover first)

process FETCH_CHM13_TO_HG38_CHAIN {

    // Fetches UCSC's CHM13 -> hg38 chain when chm13_to_hg38_chain is unset; cached.
    // Needs internet on the compute node -- otherwise download it and set chm13_to_hg38_chain.
    label 'low'
    publishDir "${params.results}/00_resources/liftover", mode: params.publish_mode

    output:
        path("chm13v2-hg38.over.chain.gz"), emit: chain_ch

    script:
    """
    #!/bin/bash
    set -euo pipefail

    wget -q -O chm13v2-hg38.over.chain.gz \\
        "https://hgdownload.soe.ucsc.edu/hubs/GCA/009/914/755/GCA_009914755.4/liftOver/chm13v2-hg38.over.chain.gz" \\
        || { echo "ERROR: failed to download the liftover chain -- if your cluster blocks internet on compute nodes, fetch it manually from a login node instead (see comment above this process in modules/alphagenome/main.nf) and set params.chm13_to_hg38_chain" >&2; exit 1; }

    # reject truncated / HTML downloads
    size=\$(stat -c%s chm13v2-hg38.over.chain.gz 2>/dev/null || stat -f%z chm13v2-hg38.over.chain.gz)
    if [ "\$size" -lt 100000 ]; then
        echo "ERROR: downloaded chain file is suspiciously small (\${size} bytes) -- likely a failed/partial download" >&2
        exit 1
    fi
    # pipefail off: head causes SIGPIPE on zcat
    if ! (set +o pipefail; zcat chm13v2-hg38.over.chain.gz | grep -v '^#' | head -n 1 | grep -q '^chain '); then
        echo "ERROR: downloaded file doesn't look like a chain file (first non-comment line isn't a 'chain' record)" >&2
        exit 1
    fi
    """
}

process LIFTOVER_ALPHAGENOME_VARIANTS {

    label 'crossmap'
    tag "${side}"
    publishDir "${params.results}/10_modifier_analysis/variants/alphagenome/${side}", mode: params.publish_mode

    input:
        val(side)            // mild / severe (candidate_variants.<side>.chm13.vcf)
        path(vcf)
        path(chain)
        tuple path(hg38_genome), path(hg38_genome_fai)
        path(flip_script)

    output:
        path("candidate_variants.hg38.vcf"), emit: lifted_vcf_ch
        path("candidate_variants.hg38.vcf.unmap"), optional: true, emit: unmapped_ch

    script:
    """
    #!/bin/bash
    set -euo pipefail

    CrossMap vcf ${chain} ${vcf} ${hg38_genome} candidate_variants.hg38.raw.vcf
    touch candidate_variants.hg38.raw.vcf.unmap

    # REF==ALT failures: lift positions in bed mode, flip_ref_alt_alleles.py rewrites alleles
    awk -F'\\t' 'BEGIN{OFS="\\t"} \$NF=="Fail(REF==ALT)" && length(\$4)==1 && length(\$5)==1 {print \$1, \$2-1, \$2, \$3, 0, "+"}' \\
        candidate_variants.hg38.raw.vcf.unmap > ref_eq_alt.chm13.bed
    if [ -s ref_eq_alt.chm13.bed ]; then
        CrossMap bed ${chain} ref_eq_alt.chm13.bed ref_eq_alt.hg38.bed
    fi
    touch ref_eq_alt.hg38.bed

    python3 ${flip_script} \\
        -original_vcf ${vcf} \\
        -lifted_vcf candidate_variants.hg38.raw.vcf \\
        -unmap_in candidate_variants.hg38.raw.vcf.unmap \\
        -lifted_bed ref_eq_alt.hg38.bed \\
        -reference ${hg38_genome} \\
        -output candidate_variants.hg38.vcf \\
        -unmap_out candidate_variants.hg38.vcf.unmap
    rm candidate_variants.hg38.raw.vcf candidate_variants.hg38.raw.vcf.unmap

    n_unmapped=0
    if [ -f candidate_variants.hg38.vcf.unmap ]; then
        n_unmapped=\$(grep -vc '^#' candidate_variants.hg38.vcf.unmap || true)
    fi
    echo "[LIFTOVER_ALPHAGENOME_VARIANTS] \${n_unmapped} variant(s) failed to lift CHM13 -> hg38 (see candidate_variants.hg38.vcf.unmap)" >&2
    """
}

process ALPHAGENOME {

    // one GPU task per alphagenome_chunk_size candidates; merged by MERGE_ALPHAGENOME_CHUNKS
    label 'alphagenome'
    tag "${side} chunk ${chunk_index + 1}/${n_chunks}"

    input:
        val(side)
        tuple val(chunk_index), val(n_chunks), path(candidate_vcf), path(vcf), path(hg38_genome), path(hg38_genome_fai)
        path(script)

    output:
        tuple val(side), path("cohort.alphagenome.chunk_*.tsv"), emit: alphagenome_chunk_ch
        tuple val(side), path("cohort.alphagenome.genes.chunk_*.tsv"), emit: alphagenome_gene_chunk_ch

    script:
    """
    #!/bin/bash
    set -euo pipefail

    # \$HOME is read-only inside the container
    export MPLCONFIGDIR=\$PWD/.matplotlib

    python3 ${script} \\
        -candidate_vcf ${candidate_vcf} \\
        -vcf ${vcf} \\
        -reference ${hg38_genome} \\
        -weights ${params.alphagenome_weights} \\
        ${params.alphagenome_resources ? "-resources ${params.alphagenome_resources}" : ''} \\
        -quantile_threshold ${params.alphagenome_quantile_threshold ?: 0.99} \\
        -chunk_index ${chunk_index} \\
        -n_chunks ${n_chunks} \\
        ${params.alphagenome_args ?: ''} \\
        -output cohort.alphagenome.chunk_${String.format('%05d', chunk_index)}.tsv \\
        -gene_output cohort.alphagenome.genes.chunk_${String.format('%05d', chunk_index)}.tsv
    """
}

process MERGE_ALPHAGENOME_CHUNKS {

    // filename order = original row order
    label 'low'
    tag "${side}"
    publishDir "${params.results}/10_modifier_analysis/variants/alphagenome/${side}", mode: params.publish_mode

    input:
        tuple val(side), path(chunks)

    output:
        path("cohort.alphagenome.tsv"), emit: alphagenome_ch
        path("cohort.alphagenome.genes.tsv"), emit: alphagenome_gene_ch

    script:
    """
    #!/bin/bash
    set -euo pipefail

    merge() {  # merge <chunk glob prefix> <output>
        files=\$(ls \$1.chunk_*.tsv | sort)
        head -n 1 \$(echo "\$files" | head -n 1) > \$2
        for f in \$files; do
            tail -n +2 "\$f" >> \$2
        done
        echo "[MERGE_ALPHAGENOME_CHUNKS] \$2: \$(echo "\$files" | wc -l) chunk(s), \$(( \$(wc -l < \$2) - 1 )) row(s)" >&2
    }
    merge cohort.alphagenome cohort.alphagenome.tsv
    merge cohort.alphagenome.genes cohort.alphagenome.genes.tsv
    """
}

process ALPHAGENOME_API {

    // Hosted-API alternative to ALPHAGENOME. Needs internet and the secret:
    //   nextflow secrets set ALPHAGENOME_API_KEY <key>
    label 'alphagenome_api'
    tag "${side}"
    publishDir "${params.results}/10_modifier_analysis/variants/alphagenome_api/${side}", mode: params.publish_mode
    secret 'ALPHAGENOME_API_KEY'

    input:
        val(side)
        path(candidate_vcf)
        path(vcf)
        tuple path(hg38_genome), path(hg38_genome_fai)
        path(script)

    output:
        path("cohort.alphagenome_api.tsv"), emit: alphagenome_api_ch
        path("cohort.alphagenome_api.genes.tsv"), emit: alphagenome_api_gene_ch

    script:
    """
    #!/bin/bash
    set -euo pipefail

    # \$HOME is read-only inside the container
    export MPLCONFIGDIR=\$PWD/.matplotlib

    python3 ${script} \\
        -backend api \\
        -candidate_vcf ${candidate_vcf} \\
        -vcf ${vcf} \\
        -reference ${hg38_genome} \\
        -quantile_threshold ${params.alphagenome_quantile_threshold ?: 0.99} \\
        ${params.alphagenome_args ?: ''} \\
        -output cohort.alphagenome_api.tsv \\
        -gene_output cohort.alphagenome_api.genes.tsv
    """
}
