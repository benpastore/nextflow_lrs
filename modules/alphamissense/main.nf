// AlphaMissense lookup for the candidate VCFs (SNVs in coding sequence only); independent of AlphaGenome

process PREPARE_ALPHAMISSENSE_INDEX {

    // built once, published under alphamissense_index_dir
    label 'alphamissense_index'
    publishDir "${params.alphamissense_index_dir ?: "${params.results}/00_resources/alphamissense"}", mode: params.publish_mode

    input:
        path(alphamissense_tsv)
        path(script)

    output:
        tuple path("*.tabix.tsv.gz"), path("*.tabix.tsv.gz.tbi"), emit: index_ch

    script:
    def stem = alphamissense_tsv.name.replaceAll(/\.tsv(\.gz)?$/, '')
    """
    #!/bin/bash
    set -euo pipefail

    python3 ${script} -input ${alphamissense_tsv} -output ${stem}.tabix.tsv
    """
}

process LIFTOVER_ALPHAMISSENSE_VARIANTS {

    // SNVs only; REF==ALT failures stay unmapped (nothing to score)
    label 'crossmap'
    tag "${side}"
    publishDir "${params.results}/10_modifier_analysis/variants/alphamissense/${side}", mode: params.publish_mode

    input:
        val(side)            // mild / severe
        path(vcf)
        path(chain)
        tuple path(hg38_genome), path(hg38_genome_fai)

    output:
        path("candidate_snvs.hg38.vcf"), emit: lifted_vcf_ch
        path("candidate_snvs.hg38.vcf.unmap"), emit: unmapped_ch

    script:
    """
    #!/bin/bash
    set -euo pipefail

    awk -F'\\t' '/^#/ || (length(\$4)==1 && length(\$5)==1)' ${vcf} > candidate_snvs.chm13.vcf
    CrossMap vcf ${chain} candidate_snvs.chm13.vcf ${hg38_genome} candidate_snvs.hg38.vcf
    touch candidate_snvs.hg38.vcf.unmap

    n_in=\$(grep -vc '^#' candidate_snvs.chm13.vcf || true)
    n_unmapped=\$(grep -vc '^#' candidate_snvs.hg38.vcf.unmap || true)
    echo "[LIFTOVER_ALPHAMISSENSE_VARIANTS] \${n_unmapped}/\${n_in} SNV(s) not lifted CHM13 -> hg38 (see candidate_snvs.hg38.vcf.unmap)" >&2
    """
}

process ALPHAMISSENSE {

    // crossmap container: has pysam for the tabix lookup
    label 'crossmap'
    tag "${side}"
    publishDir "${params.results}/10_modifier_analysis/variants/alphamissense/${side}", mode: params.publish_mode

    input:
        val(side)
        path(candidate_vcf, stageAs: 'candidate/*')
        path(hg38_vcf, stageAs: 'hg38/*')
        path(unmap, stageAs: 'unmap/*')
        tuple path(alphamissense_tsv), path(alphamissense_tbi)
        path(gene_tsv, stageAs: 'gene/*')
        path(script)

    output:
        path("cohort.alphamissense.tsv"), emit: alphamissense_ch

    script:
    """
    #!/bin/bash
    set -euo pipefail

    python3 ${script} \\
        -candidate_vcf ${candidate_vcf} \\
        -hg38_vcf ${hg38_vcf} \\
        -unmap ${unmap} \\
        -alphamissense ${alphamissense_tsv} \\
        -gene_tsv ${gene_tsv} \\
        -output cohort.alphamissense.tsv
    """
}
