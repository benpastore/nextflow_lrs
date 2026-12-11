
process WHATSHAP_PHASE {

    label 'whatshap'
    tag "${sampleID}"
    publishDir "${params.results}/variants/whatshap_phased", mode: params.publish_mode

    input:
        tuple val(ref), val(ref_fai)
        tuple val(sampleID), val(vcf), val(tbi), val(bam), val(bai)

    output:
        tuple val(sampleID), val(bam), val(bai), path("*whatshapphase.vcf.gz"), path("*whatshapphase.vcf.gz.tbi"), emit : whatshap_phase_ch

    script:
    """
    #!/bin/bash

    name=\$(basename ${vcf} .vcf.gz)

    whatshap phase \\
      --reference ${ref} \\
      --output \$name.whatshapphase.vcf.gz \\
      --ignore-read-groups \\
      ${vcf} \\
      ${bam}

    bcftools index -f -t \$name.whatshapphase.vcf.gz

    """
}

process WHATSHAP_HAPLOTAG {
    
    label 'whatshap'
    tag "${sampleID}"
    publishDir "${params.results}/alignment/whatshap_haplotagged", mode: params.publish_mode

    input:
        tuple val(ref), val(ref_fai)
        tuple val(sampleID), val(bam), val(bai), val(phased_vcf), val(phased_tbi)

    output:
        tuple val(sampleID), path("*.happlotagged.bam"), path("*.happlotagged.bam.bai"), emit : whathap_haplotag_ch

    script:
    """
    #!/bin/bash

    name=\$(basename ${bam} .bam)

    whatshap haplotag \\
      --reference ${ref} \\
      --ignore-read-groups \\
      --output \$name.happlotagged.bam \\
      --output-haplotag-list \$name.happlotagged.tsv \\
      ${phased_vcf} \\
      ${bam}

    samtools index \$name.happlotagged.bam
    """
}


process WHATSHAP_PHASE_FAMILY {

    label 'whatshap'
    tag "${family}"
    publishDir "${params.results}/06_variants/whatshap_family_phased", mode: params.publish_mode

    // Pedigree phasing of a whole family in one whatshap run, per chromosome, then
    // split into one VCF per child (replaces longphase for these children).
    input:
        tuple val(ref), val(ref_fai)
        tuple val(family), val(father), val(mother), val(children),
            val(members), val(member_bams),       // every member + its BAM (same order)
            path(family_vcf), path(family_tbi)     // FAMILY_VCF

    output:
        tuple path("*.trio.whatshapphase.vcf.gz"), path("*.trio.whatshapphase.vcf.gz.tbi"), emit : child_vcfs_ch
        tuple val(family), path("${family}.family.whatshapphase.vcf.gz"), path("${family}.family.whatshapphase.vcf.gz.tbi"), emit : family_vcf_ch
        tuple val(family), path("${family}.recombination.tsv"), emit : recombination_ch

    script:
    def kids     = children instanceof List ? children : [children]
    def mem      = members instanceof List ? members : [members]
    def mem_bams = member_bams instanceof List ? member_bams : [member_bams]
    def ped_rows = kids.collect { c -> "${family}\\t${c}\\t${father}\\t${mother}\\t0\\t0" }.join("\\n")
    // "sample:bam" pairs; parents' reads only with params.whatshap_family_parent_reads
    def bam_pairs = [mem, mem_bams].transpose()
        .findAll { s, b -> s in kids || params.whatshap_family_parent_reads }
        .collect { s, b -> "${s}:${b}" }.join(' ')
    def n_jobs = Math.max(1, Math.min(task.cpus as int, (params.whatshap_family_jobs ?: 6) as int))
    """
    #!/bin/bash
    set -euo pipefail

    # 1) pedigree: every child of this father/mother pair
    printf "${ped_rows}\\n" > ${family}.ped
    printf "%s\\t%s\\t0\\t0\\t1\\t0\\n" "${family}" "${father}" >> ${family}.ped
    printf "%s\\t%s\\t0\\t0\\t2\\t0\\n" "${family}" "${mother}" >> ${family}.ped

    # 2) multi-sample VCF from FAMILY_VCF
    ln -sf ${family_vcf} family.vcf.gz
    ln -sf ${family_tbi} family.vcf.gz.tbi
    in_vcf=\$(bcftools query -l family.vcf.gz | tr '\\n' ' ')
    for s in ${kids.join(' ')} ${father} ${mother}; do
        if ! echo " \$in_vcf " | grep -q " \$s "; then
            echo "[WHATSHAP_PHASE_FAMILY] \$s missing from ${family_vcf} (has: \$in_vcf)" >&2
            exit 1
        fi
    done

    # 3) every BAM needs an @RG with SM = sample
    bams=()
    for pair in ${bam_pairs}; do
        s=\${pair%%:*}; b=\${pair#*:}
        if python3 -c "
import pysam, sys
rgs = pysam.AlignmentFile('\$b').header.to_dict().get('RG', [])
sys.exit(0 if any(rg.get('SM') == '\$s' for rg in rgs) else 1)
"; then
            bams+=("\$b")
        else
            echo "[WHATSHAP_PHASE_FAMILY] \$b has no @RG SM:\$s -- adding one" >&2
            python3 -c "
import pysam
pysam.addreplacerg('-@', '${task.cpus}', '-r', 'ID:\$s', '-r', 'SM:\$s', '-m', 'overwrite_all',
                   '-o', 'rg_\$s.bam', '\$b', catch_stdout=False)
pysam.index('-@', '${task.cpus}', 'rg_\$s.bam')
"
            bams+=("rg_\$s.bam")
        fi
    done

    # 4) phase per chromosome, ${n_jobs} at a time
    mkdir -p chunks
    phase_chrom() {
        c=\$1
        bcftools view -r "\$c" -Oz -o "chunks/in.\$c.vcf.gz" family.vcf.gz
        bcftools index -f -t "chunks/in.\$c.vcf.gz"
        # --recombination-list crashes on chromosomes with nothing phased (e.g. chrM): retry without it
        if whatshap phase \\
              --ped ${family}.ped \\
              --reference ${ref} \\
              --chromosome "\$c" \\
              --output "chunks/out.\$c.vcf.gz" \\
              --recombination-list "chunks/recomb.\$c.tsv" \\
              "chunks/in.\$c.vcf.gz" \\
              "\${bams[@]}" > "chunks/\$c.log" 2>&1; then
            touch "chunks/\$c.done"
        else
            echo "[WHATSHAP_PHASE_FAMILY] \$c failed with --recombination-list; retrying without it" >&2
            rm -f "chunks/out.\$c.vcf.gz" "chunks/recomb.\$c.tsv"
            whatshap phase \\
              --ped ${family}.ped \\
              --reference ${ref} \\
              --chromosome "\$c" \\
              --output "chunks/out.\$c.vcf.gz" \\
              "chunks/in.\$c.vcf.gz" \\
              "\${bams[@]}" > "chunks/\$c.log" 2>&1 \\
              && touch "chunks/\$c.done"
        fi
    }
    chroms=\$(bcftools index -s family.vcf.gz | cut -f1)
    for c in \$chroms; do
        while [ "\$(jobs -rp | wc -l)" -ge ${n_jobs} ]; do sleep 5; done
        phase_chrom "\$c" &
    done
    wait || true
    failed=0
    for c in \$chroms; do
        if [ ! -e "chunks/\$c.done" ]; then
            echo "[WHATSHAP_PHASE_FAMILY] whatshap failed on \$c:" >&2
            tail -20 "chunks/\$c.log" >&2 || true
            failed=1
        fi
    done
    [ \$failed -eq 0 ] || exit 1

    bcftools concat -Oz -o ${family}.family.whatshapphase.vcf.gz \$(for c in \$chroms; do echo "chunks/out.\$c.vcf.gz"; done)
    bcftools index -f -t ${family}.family.whatshapphase.vcf.gz

    # 4b) whatshap crossovers, one table per family (not used downstream)
    : > ${family}.recombination.tsv
    hdr=0
    for c in \$chroms; do
        f="chunks/recomb.\$c.tsv"
        [ -s "\$f" ] || continue
        if [ \$hdr -eq 0 ]; then grep '^#' "\$f" >> ${family}.recombination.tsv || true; hdr=1; fi
        grep -v '^#' "\$f" >> ${family}.recombination.tsv || true
    done
    echo "[WHATSHAP_PHASE_FAMILY] \$(grep -vc '^#' ${family}.recombination.tsv || true) recombination events in ${family}.recombination.tsv" >&2

    # 5) split: child column only, sites where the child carries ALT
    for child in ${kids.join(' ')}; do
        bcftools view -s "\$child" ${family}.family.whatshapphase.vcf.gz \\
            | bcftools view -i 'GT="alt"' -Oz -o "\$child.trio.whatshapphase.vcf.gz"
        bcftools index -f -t "\$child.trio.whatshapphase.vcf.gz"
    done

    # 6) how much got phased, per member
    for s in ${kids.join(' ')} ${father} ${mother}; do
        bcftools view -s "\$s" ${family}.family.whatshapphase.vcf.gz \\
            | bcftools query -i 'TYPE="snp" && GT="het"' -f '[%GT]\\n' \\
            | awk -v s="\$s" '{ if (\$1 ~ /\\|/) p++; n++ } END { printf "[WHATSHAP_PHASE_FAMILY] %s: %d / %d het SNVs phased (%.1f%%)\\n", s, p, n, n ? 100*p/n : 0 }' >&2
    done
    rm -rf chunks rg_*.bam rg_*.bam.bai
    """
}
