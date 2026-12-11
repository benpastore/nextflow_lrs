nextflow.enable.dsl=2

include { YAK_COUNT } from '../modules/yak/main.nf'
include { minimap2 } from './ont.nf'
include { clair3 } from './ont.nf'
include { sniffles } from './ont.nf'

// Split parents out of ont_ch. Parents get only: yak dbs (trio-binning),
// minimap2 + Clair3 (pedigree phasing), Sniffles (SV origin).
workflow trio_family {

    take:
        family_json  // path to JSON: {"child": {"father": "...", "mother": "..."}}, or false/"" to disable
        ont_ch        // tuple(sampleID, unal_bam, fastq) -- every sample (children + parents), post-HERO
        reference_index    // minimap2 .mmi index
        samtools_fai_index // tuple(ref, ref_fai)

    main:
        def families = family_json ? new groovy.json.JsonSlurper().parse(file(family_json, checkIfExists: true)) : [:]
        trio_rows = families.collect { child, parents -> tuple(child, parents.father, parents.mother) }
        trio_ch = Channel.from(trio_rows)

        parent_ids = (trio_rows.collect { it[1] } + trio_rows.collect { it[2] }).unique()

        parent_ont_ch = ont_ch.filter { sampleID, bam, fastq -> sampleID in parent_ids }
        non_parent_ont_ch = ont_ch.filter { sampleID, bam, fastq -> !(sampleID in parent_ids) }

        // yak k-mer dbs for hifiasm trio-binning
        YAK_COUNT( parent_ont_ch.map { sampleID, bam, fastq -> tuple(sampleID, [fastq]) } )
        yak_ch = YAK_COUNT.out.yak_ch

        // genotype VCF for whatshap pedigree phasing
        minimap2( reference_index, parent_ont_ch.map { sampleID, bam, fastq -> tuple(sampleID, fastq) } )
        clair3( samtools_fai_index, minimap2.out.bams )
        parent_vcf_ch = clair3.out.clair3_ch.map { sampleID, vcf, tbi -> tuple(sampleID, vcf) }

        // parental SVs for SV_TRIO_ORIGIN
        sniffles( minimap2.out.bams )
        parent_sv_ch = sniffles.out.sniffles_ch.map { sampleID, vcf, tbi -> tuple(sampleID, vcf) }

        // look children up in a map, not join(): join() drops later children sharing a parent
        yak_map_ch = yak_ch
            .toList()
            .map { list -> list.collectEntries { sampleID, yak -> [(sampleID): yak] } }

        trio_yak_ch = trio_ch
            .combine( yak_map_ch )
            .map { child, father, mother, yak_map -> tuple(child, yak_map[father], yak_map[mother]) }

        vcf_map_ch = parent_vcf_ch
            .toList()
            .map { list -> list.collectEntries { sampleID, vcf -> [(sampleID): vcf] } }

        trio_phasing_ch = trio_ch
            .combine( vcf_map_ch )
            .map { child, father, mother, vcf_map -> tuple(child, father, mother, vcf_map[father], vcf_map[mother]) }

        sv_map_ch = parent_sv_ch
            .toList()
            .map { list -> list.collectEntries { sampleID, vcf -> [(sampleID): vcf] } }

        trio_sv_ch = trio_phasing_ch
            .combine( sv_map_ch )
            .map { child, father, mother, father_vcf, mother_vcf, sv_map ->
                tuple(child, father, mother, father_vcf, mother_vcf, sv_map[father], sv_map[mother])
            }

    emit:
        trio_assembly     = trio_yak_ch        // tuple(child, paternal_yak, maternal_yak)
        trio_phasing      = trio_phasing_ch    // tuple(child, father, mother, father_vcf, mother_vcf)
        trio_sv           = trio_sv_ch         // tuple(child, father, mother, father_vcf, mother_vcf, father_sv_vcf, mother_sv_vcf)
        parent_vcf        = parent_vcf_ch      // tuple(parentID, clair3 vcf) -- for sibling haplotype sharing
        parent_gvcf       = clair3.out.clair3_gvcf_ch  // tuple(parentID, clair3 gvcf) -- for FAMILY_VCF
        parent_bam        = minimap2.out.bams  // tuple(parentID, bam, bai) -- reads for joint family phasing
        non_parent_ont_ch = non_parent_ont_ch  // tuple(sampleID, unal_bam, fastq) -- everyone except parents
}
