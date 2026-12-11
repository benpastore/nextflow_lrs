
process MINIMAP2_INDEX { 
    label 'minimap2'
    publishDir "${index_dir}", mode: 'copy'

    input: 
        path genome
        val index_dir

    output: 
        path("*.mmi"), emit: minimap_index

    script: 
    """
    set -euo pipefail

    idx="${index_dir}/${genome.simpleName}.mmi"

    if [[ -s "\$idx" ]]; then
        ln -s "\$idx" ${genome.simpleName}.mmi
    else
        minimap2 -d ${genome.simpleName}.mmi ${genome}
    fi
    """
}

process MINIMAP2_ALIGN { 

    label 'minimap2'

    publishDir "${params.results}/05_alignment/minimap2", mode : 'copy'

    input : 
        path index 
        tuple val(sampleID), val(fastq) 
    
    output : 
        tuple val(sampleID), path("*.sorted.bam"), path("*.sorted.bam.bai"), emit : bam_ch

    script :
    """
    #!/bin/bash
    set -euo pipefail

    name=\$(basename ${fastq} .fastq.gz)

    # no -y: HERRO reads carry no real MM/ML tags. Piped to sort to avoid a huge SAM.
    minimap2 \\
        -t ${task.cpus} \\
        -x map-ont \\
        -a \\
        -Y \\
        --MD \\
        ${index} \\
        ${fastq} \\
      | samtools sort -@ ${task.cpus} -o \${name}.minimap2.sorted.bam -

    samtools index -@ ${task.cpus} \${name}.minimap2.sorted.bam

    samtools view -@ ${task.cpus} -s 42.10 -b \${name}.minimap2.sorted.bam > \${name}.minimap2.sorted.10pct.bam
    
    samtools index -@ ${task.cpus} \${name}.minimap2.sorted.10pct.bam

    """

}

process MINIMAP2_ALIGN_METHYLATION {

    label 'minimap2'

    publishDir "${params.results}/05_alignment/minimap2_methylation", mode : 'copy'

    input :
        path index
        tuple val(sampleID), val(fastq)

    output :
        tuple val(sampleID), path("*.sorted.bam"), path("*.sorted.bam.bai"), emit : bam_ch

    script :
    """
    #!/bin/bash
    set -euo pipefail

    name=\$(basename ${fastq} .fastq.gz)

    # raw reads: -y keeps MM/ML methylation tags (no HP tags; see TRANSFER_HP_TAGS)
    minimap2 \\
        -t ${task.cpus} \\
        -x map-ont \\
        -a \\
        -Y \\
        -y \\
        --MD \\
        ${index} \\
        ${fastq} \\
      | samtools sort -@ ${task.cpus} -o \${name}.minimap2.sorted.bam -

    samtools index -@ ${task.cpus} \${name}.minimap2.sorted.bam
    """

}

process MAP_ASM_TO_REF {

    tag "$sampleID"
    label 'minimap2'

    publishDir "${params.results}/05_alignment/minimap2_map_asm_to_ref", mode : 'copy'

    input:
        path ref_mmi 
        tuple val(sampleID), val(reads), val(hap1_fa), val(hap2_fa)
    

    output:
    tuple val(sampleID),
          path("${sampleID}.hap1.ref.bam"),
          path("${sampleID}.hap1.ref.bam.bai"),
          path("${sampleID}.hap2.ref.bam"),
          path("${sampleID}.hap2.ref.bam.bai"),
          emit: hap_bams

    script:
    """
    #!/bin/bash
    set -euo pipefail

    minimap2 -ax asm20 -t ${task.cpus} ${ref_mmi} ${hap1_fa} \
      | samtools sort -@ ${task.cpus} -o ${sampleID}.hap1.ref.bam

    samtools index -@ ${task.cpus} ${sampleID}.hap1.ref.bam

    minimap2 -ax asm20 -t ${task.cpus} ${ref_mmi} ${hap2_fa} \
      | samtools sort -@ ${task.cpus} -o ${sampleID}.hap2.ref.bam

    samtools index -@ ${task.cpus} ${sampleID}.hap2.ref.bam
    """
}