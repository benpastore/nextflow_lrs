// HERRO GPU self-correction of ONT reads

process HERRO_PREPROCESS {

    tag "$sampleID"
    label 'herro_preprocess'

    input:
        tuple val(sampleID), val(unal_bam), val(fastq)

    output:
        tuple val(sampleID), path("${sampleID}.herro_preprocessed.fastq.gz"), emit: preprocessed_ch

    script:
    // HERRO's parts-to-split knob, bounds memory
    def parts = params.herro_preprocess_parts ?: 4
    """
    #!/bin/bash
    set -euo pipefail

    /opt/herro/scripts/preprocess.sh \\
        ${fastq} \\
        ${sampleID}.herro_preprocessed \\
        ${task.cpus} \\
        ${parts}
    """
}

process HERRO_ALIGN_BATCHES {

    tag "$sampleID"
    label 'herro_align'

    input:
        tuple val(sampleID), path(preprocessed_fastq)

    output:
        tuple val(sampleID), path(preprocessed_fastq), path("${sampleID}_alignment_batches"), emit: batches_ch

    script:
    """
    #!/bin/bash
    set -euo pipefail

    seqkit seq -ni ${preprocessed_fastq} > ${sampleID}.read_ids.txt

    mkdir -p ${sampleID}_alignment_batches
    /opt/herro/scripts/create_batched_alignments.sh \\
        ${preprocessed_fastq} \\
        ${sampleID}.read_ids.txt \\
        ${task.cpus} \\
        ${sampleID}_alignment_batches
    """
}

process HERRO_INFERENCE {

    tag "$sampleID"
    label 'herro_inference'

    input:
        tuple val(sampleID), path(preprocessed_fastq), path(alignment_batches)

    output:
        tuple val(sampleID), path("*.herro.corrected.fastq.gz"), emit: herro_ch

    script:
    """
    #!/bin/bash
    set -euo pipefail

    herro inference \\
        --read-alns ${alignment_batches} \\
        -t ${task.cpus} \\
        -d ${params.herro_gpu_ids ?: '0'} \\
        -m ${params.herro_model} \\
        -b ${params.herro_batch_size ?: 64} \\
        ${preprocessed_fastq} \\
        ${sampleID}.herro.corrected.fasta

    # HERRO writes FASTA; keep the .fastq.gz name so downstream prefixes stay clean
    gzip -c ${sampleID}.herro.corrected.fasta > ${sampleID}.herro.corrected.fastq.gz
    """
}
