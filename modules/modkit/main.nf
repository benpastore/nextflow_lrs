process TRANSFER_HP_TAGS {

    tag "$sampleID"
    label 'samtools_high'

    // Copy HP tags from the phased HERRO bam onto the raw-read bam (which has MM/ML tags).
    // HERRO split reads (:0, :1) map back to the raw read; first fragment wins.
    input:
        tuple val(sampleID), path(phased_bam), path(phased_bai), path(raw_bam), path(raw_bai)

    output:
        tuple val(sampleID), path("${sampleID}.raw.haplotagged.bam"), path("${sampleID}.raw.haplotagged.bam.bai"), emit: haplotagged_ch

    script:
    """
    #!/bin/bash
    set -euo pipefail

    samtools view ${phased_bam} \\
      | awk 'BEGIN{FS=OFS="\\t"} {
            n = split(\$1, a, ":"); base = a[1];
            if (base in seen) next;
            for (i = 12; i <= NF; i++) {
                if (\$i ~ /^HP:i:/) { print base, \$i; seen[base] = 1; next }
            }
        }' > read_hp_map.tsv

    samtools view -h -@ ${task.cpus} ${raw_bam} \\
      | awk -v OFS='\\t' -v map=read_hp_map.tsv '
            BEGIN {
                while ((getline line < map) > 0) {
                    split(line, a, "\\t"); hp[a[1]] = a[2]
                }
            }
            /^@/ { print; next }
            { if (\$1 in hp) print \$0, hp[\$1]; else print \$0 }
        ' \\
      | samtools view -b -@ ${task.cpus} -o ${sampleID}.raw.haplotagged.bam -

    samtools index -@ ${task.cpus} ${sampleID}.raw.haplotagged.bam
    """
}

process MODKIT_PILEUP {

    tag "$sampleID"
    label 'modkit'

    publishDir "${params.results}/07_methylation/modkit", mode: params.publish_mode

    // Per-haplotype CpG methylation pileup on the raw-read bam (needs MM/ML tags kept).
    input:
        tuple val(sampleID), val(bam), val(bai)
        tuple val(ref), val(ref_fai)

    // --phased writes hp1 / hp2 / combined; renamed to fixed names, missing -> empty.
    output:
        tuple val(sampleID),
            path("${sampleID}.modkit.hp1.bed.gz"),
            path("${sampleID}.modkit.hp2.bed.gz"),
            path("${sampleID}.modkit.combined.bed.gz"), emit: modkit_ch

    script:
    """
    #!/bin/bash
    set -euo pipefail

    modkit pileup \\
        ${bam} \\
        modkit_out \\
        --ref ${ref} \\
        --modified-bases 5mC 5hmC \\
        --cpg \\
        --combine-strands \\
        --phased \\
        --threads ${task.cpus} \\
        --log-filepath ${sampleID}.modkit.log

    if [ ! -d modkit_out ]; then
        echo "modkit did not write a phased output directory (modkit_out)" >&2
        exit 1
    fi
    ls -l modkit_out >&2
    for out in hp1 hp2 combined; do
        f=\$(ls modkit_out/*\${out}*.bedmethyl* 2>/dev/null | head -n 1 || true)
        if [ -n "\$f" ]; then
            case "\$f" in
                *.gz) cp "\$f" ${sampleID}.modkit.\$out.bed.gz ;;
                *)    gzip -c "\$f" > ${sampleID}.modkit.\$out.bed.gz ;;
            esac
        else
            echo "warning: no \$out bedmethyl in modkit_out, writing an empty file" >&2
            printf '' | gzip -c > ${sampleID}.modkit.\$out.bed.gz
        fi
    done
    """
}
