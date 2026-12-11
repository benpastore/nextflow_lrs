// 1000 Genomes EUR allele frequencies on CHM13 (sites-only VCF for ANNOTATE_AF); built once

process KG_AF_SITES {

    // one task per per-chromosome 1KGP VCF
    tag "${vcf.name}"
    label 'kg_af'

    input:
        path(vcf)
        path(panel)

    output:
        path("${stem}.EUR.sites.vcf.gz"), emit: sites_ch

    script:
    // not simpleName: per-chromosome files share the first dot-prefix
    stem = vcf.name.replaceAll(/\.vcf(\.gz)?$/, '')
    """
    #!/bin/bash
    set -euo pipefail

    # unrelated EUR samples
    awk 'NR == 1 { for (i = 1; i <= NF; i++) c[\$i] = i
                   if (!c["SampleID"] || !c["Superpopulation"] || !c["FatherID"] || !c["MotherID"]) {
                       print "ERROR: panel needs SampleID/FatherID/MotherID/Superpopulation columns" > "/dev/stderr"; exit 1 }
                   next }
         \$c["Superpopulation"] == "EUR" && \$c["FatherID"] == "0" && \$c["MotherID"] == "0" { print \$c["SampleID"] }' \\
        ${panel} > eur_samples.txt
    echo "[KG_AF_SITES] \$(wc -l < eur_samples.txt) unrelated EUR sample(s) in the panel" >&2

    # subset -> one ALT per record -> AF/AC/AN over the subset -> sites only
    bcftools view --threads ${task.cpus} -S eur_samples.txt --force-samples -Ou ${vcf} \\
        | bcftools norm -m- -Ou \\
        | bcftools +fill-tags -Ou -- -t AF,AC,AN \\
        | bcftools annotate -x ^INFO/AF,INFO/AC,INFO/AN -Ou \\
        | bcftools view -G --threads ${task.cpus} -Oz -o ${stem}.EUR.sites.vcf.gz
    """
}

process KG_AF_MERGE {

    label 'kg_af'
    publishDir "${params.kg_af_dir ?: "${params.results}/00_resources/1kg_chm13"}", mode: params.publish_mode

    input:
        path(sites)

    output:
        tuple path("1kgp.chm13.EUR.sites.vcf.gz"), path("1kgp.chm13.EUR.sites.vcf.gz.tbi"), emit: kg_af_ch

    script:
    """
    #!/bin/bash
    set -euo pipefail

    # natural sort keeps chromosomes contiguous (chr1, chr2, ..., chr10, ...)
    bcftools concat --threads ${task.cpus} -Oz -o 1kgp.chm13.EUR.sites.vcf.gz \$(ls -v *.EUR.sites.vcf.gz)
    bcftools index -t 1kgp.chm13.EUR.sites.vcf.gz
    """
}
