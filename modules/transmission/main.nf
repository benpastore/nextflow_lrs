// Transmission inference + parent of origin (bin/transmission_hmm.py), per
// family, on the WhatsHap pedigree-phased family VCF:
//   - HMM per child x parent: which of the parent's two phased haplotypes
//     the child inherited along each chromosome (segments; a switch inside
//     a parent phase block = crossover)
//   - per child: every ALT site labelled paternal / maternal / both /
//     unknown (mendelian, homozygous, or transmission), read by
//     CONSOLIDATE_VARIANTS into INFO/ORIGIN

process TRANSMISSION_HMM {

    label 'cohort_python'
    tag "${family}"
    publishDir "${params.results}/07_haplotypes/transmission", mode: params.publish_mode

    input:
        tuple val(family), val(father), val(mother), val(children), path(family_vcf), path(family_tbi)
        path(script)
        path(bed_script)

    output:
        tuple val(family), path("${family}.transmission_segments.tsv"), emit: segments_ch
        path("${family}.transmission_summary.tsv"), emit: summary_ch
        path("*.origin.tsv.gz"), emit: origin_ch
        // IGV tracks: per child paternal / maternal haplotype, per sib pair same / different
        path("igv_${family}/*.bed"), emit: igv_bed_ch

    script:
    def kids = (children instanceof List ? children : [children]).join(',')
    """
    #!/bin/bash
    set -euo pipefail

    set +u
    source activate rnaseq
    set -u

    python3 ${script} \\
        -vcf ${family_vcf} \\
        -father ${father} \\
        -mother ${mother} \\
        -children ${kids} \\
        -output_prefix ${family} \\
        -error ${params.transmission_error ?: 0.01} \\
        -recomb_rate ${params.transmission_recomb_rate ?: 1e-8} \\
        -exclude_chroms ${params.hap_exclude_chroms ?: 'chrX,chrY,chrM'}

    python3 ${bed_script} -segments ${family}.transmission_segments.tsv -outdir igv_${family}
    """
}

// Mild vs severe haplotype sharing from the transmission segments (all
// families at once; bin/sib_sharing.py): per discordant pair and parent,
// same / different parental copy -- in hap-ibd's old formats, read by
// modifier_variants.py (INFO/IBD*, severe-status correction) and
// methylation_compare.py -- plus the discordant-sib linkage scan.

process SIB_SHARING {

    label 'cohort_python'
    publishDir "${params.results}/07_haplotypes/sharing", mode: params.publish_mode

    input:
        path(family_json)
        path(segments, stageAs: 'segments/*')
        path(script)

    output:
        path("cohort.sib_parent_segments.tsv"), emit: parent_segments_ch
        path("cohort.sib_ibd_segments.tsv"), emit: ibd_segments_ch
        path("cohort.sib_ibd_summary.tsv"), emit: summary_ch
        path("cohort.discordant_linkage.tsv"), emit: linkage_ch

    script:
    """
    #!/bin/bash
    set -euo pipefail

    set +u
    source activate rnaseq
    set -u

    python3 ${script} \\
        -family_json ${family_json} \\
        -segments segments/* \\
        -window_bp ${params.sharing_window_bp ?: 1000000} \\
        -output_prefix cohort
    """
}
