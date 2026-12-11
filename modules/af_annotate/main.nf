// gnomAD NFE + 1000 Genomes EUR allele frequencies into each child's snpEff VCF (no filtering)

process ANNOTATE_AF {

    label 'cohort_python'
    publishDir "${params.results}/06_variants/snpeff_af", mode: params.publish_mode

    input:
        path(manifest)                          // sampleID<TAB>snpEff VCF name
        path(vcfs)
        path(kg_af_vcf, stageAs: 'kg_af/*')     // or NO_FILE
        path(modifier_common)
        path(script)

    output:
        path("*.snpeff.af.vcf.gz"), emit: af_vcfs_ch

    script:
    def kg_arg = kg_af_vcf.toString().tokenize('/')[-1] != 'NO_FILE' ? "-kg_af_vcf ${kg_af_vcf}" : ''
    """
    #!/bin/bash
    set -euo pipefail

    set +u
    source activate rnaseq
    set -u

    python3 ${script} \\
        -manifest ${manifest} \\
        ${params.gnomad_chm13_vcf ? "-gnomad_vcf ${params.gnomad_chm13_vcf}" : ""} \\
        ${kg_arg}
    """
}
