// MODIFIER_VARIANTS: per discordant family, mild child vs severe sib(s) -> passing genes
// GENE_RECURRENCE:   mild children per gene; recurrent genes -> AlphaGenome / AlphaMissense VCFs

process MODIFIER_VARIANTS {

    label 'cohort_python'
    publishDir "${params.results}/10_modifier_analysis/variants/families", mode: params.publish_mode

    input:
        val(sample_vcf_args)                    // -sample_vcf S=... (+ -sample_gvcf S=gvcf/... per severe child)
        path(vcfs)
        path(gvcfs, stageAs: 'gvcf/*')          // severe children's Clair3 gVCFs (may be empty)
        path(family_json)
        path(ibd_segments, stageAs: 'ibd/*')    // cohort.sib_ibd_segments.tsv, or NO_FILE
        path(primary_variants, stageAs: 'primary/*')  // chrom pos ref alt, or NO_FILE
        path(gtf)
        path(modifier_common)
        path(cnv_repeat_common)
        path(script)

    output:
        // <family>/<file>, published as families/<family>/<file>
        path("*/*.passing_genes.tsv"), emit: genes_ch
        path("*/*.modifier_variants.tsv.gz"), emit: variants_ch
        path("*/*.gene_variants.tsv.gz"), emit: gene_variants_ch
        path("*/*.mild.vcf.gz*"), emit: mild_vcf_ch
        path("*/*.severe.vcf.gz*"), emit: severe_vcf_ch
        path("*/*.modifier_summary.tsv"), emit: summary_ch

    script:
    def af = params.modifier_max_af
    def af_chet = params.modifier_max_af_compound_het
    def af_args = ((af != null && af.toString() != '') ? "-max_af ${af}" : '') +
                  ((af_chet != null && af_chet.toString() != '') ? " -max_af_compound_het ${af_chet}" : '')
    """
    #!/bin/bash
    set -euo pipefail

    set +u
    source activate rnaseq
    set -u

    python3 ${script} \\
        -family_json ${family_json} \\
        ${sample_vcf_args} \\
        -ibd_segments ${ibd_segments} \\
        -primary_variants ${primary_variants} \\
        -gtf ${gtf} \\
        -sv_match_dist ${params.modifier_sv_match_dist} ${params.modifier_exclude_intergenic ? '-exclude_intergenic' : ''} \\
        ${af_args} \\
        -absent_min_gq ${params.modifier_absent_min_gq ?: 0}

    # bgzip + tabix if they work in this container, else gzip
    use_bgzip=0
    if command -v bgzip >/dev/null 2>&1 && printf '' | bgzip -c >/dev/null 2>&1; then use_bgzip=1; fi
    for f in */*.mild.vcf */*.severe.vcf; do
        if [ \$use_bgzip -eq 1 ]; then
            bgzip -f "\$f"
            if command -v tabix >/dev/null 2>&1; then tabix -f -p vcf "\$f.gz" || true; fi
        else
            gzip -f "\$f"
        fi
    done
    """
}

process GENE_RECURRENCE {

    label 'cohort_python'
    publishDir "${params.results}/10_modifier_analysis/variants", mode: params.publish_mode

    input:
        path(passing_genes, stageAs: 'genes/*')
        path(gene_variants, stageAs: 'gene_variants/*')
        path(script)

    output:
        path("cohort.passing_genes.tsv"), emit: passing_genes_ch
        path("cohort.gene_recurrence.tsv"), emit: recurrence_ch
        path("cohort.candidate_gene_variants.tsv.gz"), emit: candidate_table_ch
        path("candidate_variants.mild.chm13.vcf"), emit: mild_candidate_vcf_ch
        path("candidate_variants.severe.chm13.vcf"), emit: severe_candidate_vcf_ch

    script:
    def max_af = params.modifier_candidate_max_af != null && params.modifier_candidate_max_af != '' ? "-max_af ${params.modifier_candidate_max_af}" : ''
    """
    #!/bin/bash
    set -euo pipefail

    set +u
    source activate rnaseq
    set -u

    python3 ${script} \\
        -passing_genes ${passing_genes} \\
        -gene_variants ${gene_variants} \\
        -min_mild ${params.modifier_min_mild} \\
        ${max_af}
    """
}

// Final mild vs severe summary per (pair, gene) + gene ranking; every input optional (NO_FILE)

process MODIFIER_INTEGRATION {

    label 'cohort_python'
    publishDir "${params.results}/10_modifier_analysis", mode: params.publish_mode

    input:
        path(family_json)
        path(gtf, stageAs: 'gtf/*')
        path(ibd_segments, stageAs: 'sharing/*')
        path(linkage, stageAs: 'linkage/*')
        path(passing_genes, stageAs: 'variants/*')
        path(modifier_variants, stageAs: 'variant_tables/*')
        path(repeat_pairs, stageAs: 'repeat/*')
        path(cnv_pairs, stageAs: 'cnv/*')
        path(methylation, stageAs: 'methylation/*')
        path(modifier_common)
        path(cnv_repeat_common)
        path(script)

    output:
        path("cohort.modifier_evidence.tsv"), emit: evidence_ch
        path("cohort.modifier_gene_ranking.tsv"), emit: ranking_ch
        path("cohort.parent_of_origin.tsv"), emit: parent_of_origin_ch

    script:
    """
    #!/bin/bash
    set -euo pipefail

    set +u
    source activate rnaseq
    set -u

    python3 ${script} \\
        -family_json ${family_json} \\
        -gtf ${gtf} \\
        -ibd_segments ${ibd_segments} \\
        -linkage ${linkage} \\
        -passing_genes ${passing_genes} \\
        -modifier_variants variant_tables/* \\
        -repeat_pairs ${repeat_pairs} \\
        -cnv_pairs ${cnv_pairs} \\
        -methylation ${methylation} \\
        -output_prefix cohort
    """
}
