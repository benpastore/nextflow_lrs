// Transmission HMM per family (all children jointly, parent phase errors repaired): inherited parental
// haplotype per child + parent of origin per ALT site + Mendelian error QC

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
        path("${family}.parent_phase_flips.tsv"), emit: phase_flips_ch     // repaired parent phase errors
        path("${family}.mendelian_errors.tsv"), emit: mendelian_ch         // genotype QC per trio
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
        -min_gq ${params.transmission_min_gq != null ? params.transmission_min_gq : 20} \\
        -min_segment_bp ${params.transmission_min_segment_bp != null ? params.transmission_min_segment_bp : 1000000} \\
        -phase_error_rate ${params.transmission_phase_error_rate ?: 1e-8} \\
        -min_segment_sites ${params.transmission_min_segment_sites != null ? params.transmission_min_segment_sites : 20} \\
        -max_segment_mismatch ${params.transmission_max_segment_mismatch != null ? params.transmission_max_segment_mismatch : 0.25} \\
        -exclude_chroms ${params.hap_exclude_chroms ?: 'chrX,chrY,chrM'}

    python3 ${bed_script} -segments ${family}.transmission_segments.tsv -outdir igv_${family}
    """
}

// Sibling sharing (same / different parental copy) + discordant-sib linkage scan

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
