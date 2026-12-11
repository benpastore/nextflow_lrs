process CONSOLIDATE_VARIANTS {

    tag "$sampleID"
    label 'low'
    errorStrategy 'ignore'

    publishDir "${params.results}/06_variants/consolidated", mode: params.publish_mode

    // With parents: adds INFO/ORIGIN (transmission HMM first, then parental VCFs). Alignment calls only.
    input:
        tuple val(sampleID),
            val(clair3_longphase_vcf),
            val(sniffles_vcf),
            val(father_vcf),
            val(mother_vcf),
            val(sv_origin),
            val(origin_tsv)      // transmission_hmm.py <child>.origin.tsv.gz, or NO_FILE
        path(script)

    output:
        tuple val(sampleID), path("*.master.vcf"), emit: consolidated_ch
        tuple val(sampleID), path("*.phase_block_origin.tsv"), optional: true, emit: phase_block_origin_ch

    script:
    def trio = file(father_vcf.toString()).name != 'NO_FILE' && file(mother_vcf.toString()).name != 'NO_FILE'
    def has_origin = file(origin_tsv.toString()).name != 'NO_FILE'
    def trio_args = trio ? "--father-vcf ${father_vcf} --mother-vcf ${mother_vcf} --sv-origin ${sv_origin} --block-output ${sampleID}.phase_block_origin.tsv" +
                           (has_origin ? " --origin-tsv ${origin_tsv}" : "") : ""
    """
    #!/bin/bash
    set -euo pipefail

    # conda activate hooks break under set -u
    set +u
    source activate rnaseq
    set -u

    python3 ${script} \\
        --sample ${sampleID} \\
        --caller clair3_longphase:alignment:${clair3_longphase_vcf} \\
        --caller sniffles:alignment:${sniffles_vcf} \\
        ${trio_args} \\
        --output ${sampleID}.master.vcf
    """
}
