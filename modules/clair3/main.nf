process CLAIR3 {

    label 'clair3'
    tag "${sampleID}"
    publishDir "${params.results}/06_variants/clair3", mode: params.publish_mode

    input:
        tuple val(ref), val(ref_fai)
        tuple val(sampleID), val(bam), val(bai)

    output:
        tuple val(sampleID), path("*.clair3.vcf.gz"), path("*.clair3.vcf.gz.tbi"), emit : clair3_ch
        // gVCF (reference blocks with GQ): tells "confidently hom-ref" apart
        // from "no data" when the family is merged (FAMILY_VCF). The plain
        // VCF is still written -- longphase and everything else use it.
        tuple val(sampleID), path("*.clair3.gvcf.gz"), emit : clair3_gvcf_ch

    script:
    """
    #!/bin/bash -euo pipefail

    name=\$(basename ${bam} .bam)

    MODEL_NAME=${params.clair3_model}
    /opt/bin/run_clair3.sh \\
        --bam_fn=${bam} \\
        --ref_fn=${ref} \\
        --threads=${task.cpus} \\
        --platform=ont \\
        --model_path=/opt/models/\${MODEL_NAME} \\
        --output=\$(pwd) \\
        --include_all_ctgs \\
        --sample_name=${sampleID} \\
        --gvcf \\
        --use_gpu

    mv merge_output.vcf.gz \$name.clair3.vcf.gz
    mv merge_output.vcf.gz.tbi \$name.clair3.vcf.gz.tbi
    mv merge_output.gvcf.gz \$name.clair3.gvcf.gz
    """
}
