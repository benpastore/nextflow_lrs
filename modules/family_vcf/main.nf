// One multi-sample VCF per family (both parents + every child) for
// WhatsHap pedigree phasing (WHATSHAP_PHASE_FAMILY):
//   1. each member's Clair3 VCF: PASS calls only, left-aligned and split to
//      biallelic records (bcftools norm -m -any), so the same variant has the
//      same representation in every member
//   2. bcftools merge -m none (records stay biallelic)
//   3. a member with no call at a site: 0/0 if that member's Clair3 gVCF
//      is confidently hom-ref there (GQ >= params.gvcf_min_gq), otherwise
//      left missing (bin/fill_gvcf_refcalls.py)

process FAMILY_VCF {

    label 'whatshap'      // bcftools + python3
    tag "${family}"
    publishDir "${params.results}/06_variants/family_vcf", mode: params.publish_mode

    input:
        tuple val(ref), val(ref_fai)
        tuple val(family), val(samples), path(vcfs, stageAs: 'vcf/*'), path(gvcfs, stageAs: 'gvcf/*')
        path(script)

    output:
        tuple val(family), path("${family}.family.vcf.gz"), path("${family}.family.vcf.gz.tbi"), emit: family_vcf_ch

    script:
    def ss = samples instanceof List ? samples : [samples]
    def vl = vcfs instanceof List ? vcfs : [vcfs]
    def gl = gvcfs instanceof List ? gvcfs : [gvcfs]
    def triples = [ss, vl, gl].transpose().collect { s, v, g -> "${s}:${v}:${g}" }.join(' ')
    def min_gq = params.gvcf_min_gq ?: 20
    """
    #!/bin/bash
    set -euo pipefail

    mkdir -p norm gidx
    norm_list=()
    gvcf_args=()
    for t in ${triples}; do
        s=\${t%%:*}; rest=\${t#*:}; v=\${rest%%:*}; g=\${rest#*:}

        got=\$(bcftools query -l "\$v" | tr '\\n' ',' | sed 's/,\$//')
        if [ "\$got" != "\$s" ]; then
            echo "[FAMILY_VCF] \$v sample column is '\$got', expected '\$s' (family.json ID)" >&2
            exit 1
        fi

        # 1) PASS only, left-align, split multiallelics
        bcftools view -f PASS,. -Ou "\$v" \\
            | bcftools norm -f ${ref} -c w -m -any -Oz -o "norm/\$s.vcf.gz"
        bcftools index -f -t "norm/\$s.vcf.gz"
        norm_list+=("norm/\$s.vcf.gz")

        # gVCF must be bgzipped + indexed for per-chromosome queries
        bcftools view -Oz -o "gidx/\$s.gvcf.gz" "\$g"
        bcftools index -f -t "gidx/\$s.gvcf.gz"
        gvcf_args+=(-gvcf "\$s=gidx/\$s.gvcf.gz")
    done

    # 2) merge, keeping records biallelic
    bcftools merge -m none --threads ${task.cpus} -Oz -o merged.vcf.gz "\${norm_list[@]}"
    bcftools index -f -t merged.vcf.gz

    # 3) missing -> 0/0 where the gVCF says confidently reference
    python3 ${script} -vcf merged.vcf.gz "\${gvcf_args[@]}" -min_gq ${min_gq} \\
        | bcftools view -Oz -o ${family}.family.vcf.gz
    bcftools index -f -t ${family}.family.vcf.gz

    rm -rf norm gidx merged.vcf.gz merged.vcf.gz.tbi
    """
}
