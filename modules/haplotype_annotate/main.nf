// HP-tag haplotype annotation for Straglr / Spectre (no native phasing)

process HAPLOTYPE_ANNOTATE_STRAGLR {

    tag "$sampleID"
    // needs python3 + samtools
    label 'low'

    publishDir "${params.results}/06_variants/straglr", mode: params.publish_mode

    input:
        tuple val(sampleID), path(tsv), path(bed), path(bam), path(bai)
        path(script)

    output:
        tuple val(sampleID), path("*.straglr.haplotagged.tsv"), emit: straglr_haplotagged_ch

    script:
    """
    #!/bin/bash
    set -euo pipefail

    set +u
    source activate rnaseq
    set -u

    name=\$(basename ${tsv} .straglr.tsv)

    python3 ${script} \\
        --bam ${bam} \\
        --calls ${tsv} \\
        --mode straglr \\
        --output \${name}.straglr.haplotagged.tsv \\
        --flank ${params.haplotype_flank_bp ?: 1000}
    """
}

process HAPLOTYPE_ANNOTATE_SPECTRE {

    tag "$sampleID"
    label 'low' // see HAPLOTYPE_ANNOTATE_STRAGLR above

    input:
        tuple val(sampleID), path(bed_gz), path(bed_gz_tbi), path(bam), path(bai)
        path(script)

    output:
        tuple val(sampleID), path("*.spectre.haplotagged.bed"), emit: spectre_haplotagged_raw_ch

    script:
    """
    #!/bin/bash
    set -euo pipefail

    set +u
    source activate rnaseq
    set -u

    name=\$(basename ${bed_gz} .spectre.bed.gz)

    zcat ${bed_gz} > \${name}.spectre.bed

    python3 ${script} \\
        --bam ${bam} \\
        --calls \${name}.spectre.bed \\
        --mode spectre \\
        --output \${name}.spectre.haplotagged.bed \\
        --flank ${params.haplotype_flank_bp ?: 1000}
    """
}

process INDEX_SPECTRE_HAPLOTAGGED_BED {

    tag "$sampleID"
    // rnaseq container's bgzip is broken: compress in the bcftools container
    label "bcftools"
    publishDir "${params.results}/06_variants/spectre", mode: params.publish_mode

    input:
        tuple val(sampleID), path(bed)

    output:
        tuple val(sampleID), path("*.spectre.haplotagged.bed.gz"), path("*.spectre.haplotagged.bed.gz.tbi"), emit: spectre_haplotagged_ch

    script:
    """
    #!/bin/bash
    set -euo pipefail

    bgzip -f ${bed}
    tabix -f -0 -s 1 -b 2 -e 3 ${bed}.gz
    """
}
