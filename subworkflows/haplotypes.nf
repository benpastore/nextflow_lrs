nextflow.enable.dsl=2

// Mild vs severe sibling haplotype sharing with hap-ibd. See modules/haplotype/main.nf.
include { ORIENT_PHASE; HAP_IBD; IBD_SEGMENTS; MILD_HAPLOTYPE_VARIANTS } from '../modules/haplotype/main.nf'

workflow haplotype_analysis {

    take :
        family_json
        family_vcf       // tuple(family, family.whatshapphase.vcf.gz, tbi) -- WHATSHAP_PHASE_FAMILY
        samtools_fai_index

    main :
        // 1. orient each child's phase paternal|maternal, children only
        ORIENT_PHASE( family_vcf, family_json, file("${params.bin}/orient_family_phase.py") )

        // 2. hap-ibd per family (haplotype 1 = paternal, 2 = maternal)
        HAP_IBD( ORIENT_PHASE.out.oriented_ch, samtools_fai_index )

        // 3. per mild x severe pair, per parent: shared / not_shared, IBD0/1/2
        fam_ch = ORIENT_PHASE.out.oriented_ch.join( HAP_IBD.out.ibd_ch )
        IBD_SEGMENTS(
            family_json,
            fam_ch.map { fam, vcf, ibd -> fam }.collect(),
            fam_ch.map { fam, vcf, ibd -> vcf }.collect(),
            fam_ch.map { fam, vcf, ibd -> ibd }.collect(),
            file("${params.bin}/hapibd_segments.py")
        )

    emit :
        parent_segments_ch = IBD_SEGMENTS.out.parent_segments_ch   // per parent: shared / not_shared
        ibd_segments_ch    = IBD_SEGMENTS.out.ibd_segments_ch      // IBD0/1/2
        ibd_summary_ch     = IBD_SEGMENTS.out.ibd_summary_ch       // genome fractions per pair
}

// Mild-child variants on a parental copy the severe sibling didn't inherit.
workflow mild_haplotype_variants {

    take :
        family_json
        variant_vcf      // tuple(childID, annotated master VCF)
        parent_segments  // cohort.sib_parent_segments.tsv

    main :
        manifest = variant_vcf
            .map { sid, vcf -> "${sid}\t${vcf.name}" }
            .collectFile(name: 'mild_variants_vcf_manifest.tsv', newLine: true, sort: true)
        MILD_HAPLOTYPE_VARIANTS(
            family_json, manifest, variant_vcf.map { sid, vcf -> vcf }.collect(),
            parent_segments, file("${params.bin}/mild_haplotype_variants.py")
        )

    emit :
        variants_ch = MILD_HAPLOTYPE_VARIANTS.out.variants_ch
        genes_ch    = MILD_HAPLOTYPE_VARIANTS.out.genes_ch
}

// Variant-based modifier search: mild vs severe per family, then recurrence across mild children
include { MODIFIER_VARIANTS; GENE_RECURRENCE } from '../modules/modifier/main.nf'

workflow modifier_analysis {

    take :
        family_json      // path to family.json
        variant_vcf      // tuple(childID, annotated master VCF: ORIGIN + ANN + AF)
        ibd_segments     // cohort.sib_ibd_segments.tsv (sib_sharing.py), or NO_FILE
        primary_variants // chrom pos ref alt of the primary disease variant(s), or NO_FILE
        gtf              // gene model on the reference (protein-coding = has CDS)
        gvcf             // tuple(childID, Clair3 gVCF): "absent in the severe sib" needs a confident hom-ref call

    main :
        // one cohort task; severe children of concordant families are extra controls
        def fam = new groovy.json.JsonSlurper().parseText(family_json.text)
        child_ch = variant_vcf
            .filter { sid, vcf -> fam[sid] && fam[sid].phenotype in ['mild', 'severe'] }
            .toSortedList { a, b -> a[0] <=> b[0] }
        // severe children's gVCFs (staged under gvcf/); none when --modifier_absent_min_gq is 0
        def use_gvcf = params.modifier_absent_min_gq != null && params.modifier_absent_min_gq.toString() != '' &&
                       params.modifier_absent_min_gq.toString().toDouble() > 0
        gvcf_ch = (use_gvcf ? gvcf : Channel.empty())
            .filter { sid, g -> fam[sid] && fam[sid].phenotype == 'severe' }
            .toSortedList { a, b -> a[0] <=> b[0] }
        // both sides wrapped in a list: combine concatenates its two items, so [kids] + [gv] = [kids, gv]
        sample_args = child_ch.map { [it] }.combine( gvcf_ch.map { [it] } ).map { kids, gv ->
            (kids.collect { sid, vcf -> "-sample_vcf ${sid}=${vcf.name}" } +
             gv.collect { sid, g -> "-sample_gvcf ${sid}=gvcf/${g.name}" }).join(' ') }
        vcf_files = child_ch.map { kids -> kids.collect { sid, vcf -> vcf } }
        gvcf_files = gvcf_ch.map { gv -> gv.collect { sid, g -> g } }

        // NO_FILE = variant matching only
        MODIFIER_VARIANTS(
            sample_args, vcf_files, gvcf_files, family_json, ibd_segments, primary_variants, gtf,
            file("${params.bin}/_modifier_common.py"),
            file("${params.bin}/_cnv_repeat_common.py"),
            file("${params.bin}/modifier_variants.py")
        )

        GENE_RECURRENCE(
            MODIFIER_VARIANTS.out.genes_ch.collect(),
            MODIFIER_VARIANTS.out.gene_variants_ch.collect(),
            file("${params.bin}/gene_recurrence.py")
        )

    emit :
        passing_genes_ch        = GENE_RECURRENCE.out.passing_genes_ch
        modifier_variants_ch    = MODIFIER_VARIANTS.out.variants_ch   // every <mild>.modifier_variants.tsv.gz
        recurrence_ch           = GENE_RECURRENCE.out.recurrence_ch
        // AlphaGenome / AlphaMissense input: every mild / severe variant in the recurrent genes
        mild_candidate_vcf_ch   = GENE_RECURRENCE.out.mild_candidate_vcf_ch
        severe_candidate_vcf_ch = GENE_RECURRENCE.out.severe_candidate_vcf_ch
}

// Mild vs severe promoter methylation per parental haplotype
include { METHYLATION_COMPARE } from '../modules/methylation_compare/main.nf'

workflow methylation_compare {

    take :
        family_json
        modkit_beds      // tuple(childID, hp1.bed.gz, hp2.bed.gz, combined.bed.gz)
        phased_vcf       // tuple(childID, longphase_sv vcf, tbi) -- source of the HP tags
        parent_vcf       // tuple(parentID, clair3 vcf)
        parent_segments  // cohort.sib_parent_segments.tsv
        gtf

    main :
        child_ch = modkit_beds.join( phased_vcf.map { sid, vcf, tbi -> tuple(sid, vcf) } )
        manifest = child_ch
            .map { sid, hp1, hp2, ung, vcf -> "${sid}\t${hp1.name}\t${hp2.name}\t${ung.name}\t${vcf.name}" }
            .collectFile(name: 'methylation_manifest.tsv', newLine: true, sort: true)
        child_files = child_ch.flatMap { sid, hp1, hp2, ung, vcf -> [hp1, hp2, ung, vcf] }.collect()

        parent_manifest = parent_vcf
            .map { sid, vcf -> "${sid}\t${vcf.name}" }
            .collectFile(name: 'methylation_parent_manifest.tsv', newLine: true, sort: true)

        METHYLATION_COMPARE(
            family_json, manifest, child_files,
            parent_manifest, parent_vcf.map { sid, vcf -> vcf }.collect(),
            parent_segments, gtf,
            file("${params.bin}/_modifier_common.py"),
            file("${params.bin}/_cnv_repeat_common.py"),
            file("${params.bin}/methylation_compare.py")
        )

    emit :
        promoter_methylation_ch = METHYLATION_COMPARE.out.promoter_methylation_ch
        flagged_ch              = METHYLATION_COMPARE.out.flagged_ch
}
