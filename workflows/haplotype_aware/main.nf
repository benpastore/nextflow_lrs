#!/usr/bin/env nextflow

/*
 Long-read sequencing pipeline -- Ben Pastore (pastore.28@osu.edu)

 1. reads        basecall / trim -> QC -> HERRO
 2. family       split parents out (alignment + Clair3 + Sniffles only)
 3. alignment    minimap2 -> Clair3 + Sniffles -> longphase
 4. trio         family VCF -> WhatsHap --ped -> transmission HMM, SV origin, sib sharing
 5. master VCF   consolidate -> snpEff -> population AF
 6. modifiers    mild vs severe variants -> recurrence -> AlphaGenome / AlphaMissense
 7. comparisons  methylation, repeats, CNV, paraphase
 8. integration  gene ranking + parent of origin (<results>/10_modifier_analysis)
 9. summary      figures + PowerPoint deck (<results>/summary_plots)
*/

def helpMessage() {
    log.info"""
    ========================================================================================
                            haplotype_aware long-read sequencing pipeline
    ========================================================================================
    Usage:
        nextflow main.nf -profile cluster --design design.csv --genome ref.fa --results results/
        nextflow main.nf -profile cluster --pod5_design pod5_design.csv --genome ref.fa --results results/

    Mandatory arguments:
    --results [dir]                     Results directory
    --genome [file]                     Reference fasta (T2T-CHM13 by default -- see nextflow.config)
    -profile [str]                      local / cluster
    --design [file]                     Tab-separated: SAMPLE, ONT (fastq), ONT_UNAL_BAM (rows per sample are merged;
                                         ONT_UNAL_BAM = NA or empty -> built from the fastq)
      or --pod5_design [file]           Comma-separated: sample,pod5 directory -- basecalls with dorado (wins if both set)

    Basecalling / trimming:
    --dorado_basecall_model [str]       dorado model, pod5 entry only (default 'sup,5mCG_5hmCG')
    --default_dorado_seq_kit [str]      Kit for dorado trim/basecaller (default 'SQK-LSK114')

    Error correction (HERRO):
    --herro_model [file]                HERRO R10.4.1 model weights
    --herro_gpu_ids [str] / --herro_batch_size [int] / --herro_preprocess_parts [int]

    Families:
    --family_json [file]                {"child": {"father": "...", "mother": "...", "phenotype": "mild|severe"}}
                                         Parents are ordinary rows in the same design file.
    --run_trio_analysis [bool]          Use the parents (family phasing, parent of origin, sibling
                                         haplotype sharing) (default: false)

    Sibling IBD with hap-ibd (<results>/07_haplotypes):
    --hapibd_jar [file]                 hap-ibd.jar (required with --run_trio_analysis)
    --hapibd_min_seed / --hapibd_min_extend / --hapibd_min_output [cM]   hap-ibd segment lengths (2.0 / 1.0 / 2.0)
    --hapibd_max_gap [bp]               hap-ibd max-gap (default 1000)
    --hapibd_min_gq [int]               drop child hets below this GQ before hap-ibd (default 20)
    --hapibd_bridge_cm [cM]             not_shared gaps shorter than this between shared segments are bridged (2.0)
    --hap_exclude_chroms [str]          Not scanned (default 'chrX,chrY,chrM')

    Modifier search (<results>/10_modifier_analysis/variants; needs --run_trio_analysis + --run_snpeff):
    --run_modifier_analysis [bool]      Run it (default: true)
    --modifier_sv_match_dist [bp]       SVs of the same type within this distance match (500)
    --modifier_exclude_intergenic [bool] regulatory rule skips variants with no gene within 5 kb (true)
    --modifier_max_af [AF]              rules use only variants with population AF below this (0.3; '' = no cap)
    --modifier_max_af_compound_het [AF] compound-het hets: AF cap ('' = same as --modifier_max_af)
    --modifier_absent_min_gq [GQ]       'absent in severe' needs a gVCF hom-ref call with GQ >= this (20; 0 = off)
    --modifier_min_mild [int]           Mild children a gene must pass in for AlphaGenome / AlphaMissense (2)
    --modifier_candidate_max_af [float] AlphaGenome / AlphaMissense input only: drop variants with every
                                         annotated AF >= this (default "" = no filter)
    --run_alphagenome / --run_alphagenome_api [bool]   AlphaGenome local / hosted API (default: false)
    --alphamissense_tsv [file]          AlphaMissense table; set = run AlphaMissense

    Optional branches:
    --assemble_genome [bool]            hifiasm assembly -> dipcall/hapdiff (default: false)
    --run_methylation [bool]            Raw-read alignment + modkit per haplotype (default: false); with
                                         --run_trio_analysis also mild vs severe promoter methylation per
                                         parental haplotype (<results>/10_modifier_analysis/methylation)
    --run_snpeff [bool]                 snpEff + population AF annotation of the master VCFs (default: true)
    --run_cnv_compare / --run_repeat_compare [bool]   mild vs severe Spectre / Straglr comparison
    --run_read_length_plot [bool]       Read-length histogram + N50 per sample (default: true)
    --run_summary_plots [bool]          Summary figures + summary_plots.pptx at the end (<results>/summary_plots)
                                         (default: true); --summary_plots_args passes options, e.g. "--background"

    See nextflow.config for every remaining option (paraphase, 1000 Genomes AF,
    CNV/repeat/methylation thresholds, ...).
    --help                              Show this message
    """.stripIndent()
}

if (params.help) {
    helpMessage()
    exit 0
}

params.bin = "${params.base}/../../bin"
params.index = "${params.base}/index"

nextflow.enable.dsl=2

/* modules */
include { DESIGN_INPUT } from '../../modules/parse_design/main.nf'
include { MERGE_INPUTS; FASTQ_TO_UNAL_BAM; SAMTOOLS_CONVERT_BAM_TO_FASTQ; INDEX_REFERENCE } from '../../modules/samtools/main.nf'
include { DORADO_TRIM } from '../../modules/dorado/main.nf'
include { NANOPLOT_RAW } from '../../modules/nanoplot/main.nf'
include { READ_LENGTH_PLOT } from '../../modules/read_length_plot/main.nf'
include { WHATSHAP_PHASE_FAMILY } from '../../modules/whatshap/main.nf'
include { SV_TRIO_ORIGIN } from '../../modules/sv_trio_origin/main.nf'
include { FAMILY_VCF } from '../../modules/family_vcf/main.nf'
include { TRANSMISSION_HMM; SIB_SHARING } from '../../modules/transmission/main.nf'
include { MODIFIER_INTEGRATION } from '../../modules/modifier/main.nf'
include { SUMMARY_PLOTS } from '../../modules/summary_plots/main.nf'

/* subworkflows */
include { pod5_basecall } from '../../subworkflows/pod5.nf'
include { herro_correction } from '../../subworkflows/herro.nf'
include { trio_family } from '../../subworkflows/trio.nf'
include { assembly } from '../../subworkflows/assembly.nf'
include { minimap2_index; minimap2; minimap2_methylation; clair3; sniffles; longphase_sv;
          straglr; haplotype_annotate_straglr; spectre; haplotype_annotate_spectre; cnv_compare;
          repeat_compare; paraphase; methylation_haplotag; modkit; consolidate_variants; snpeff;
          kg_af } from '../../subworkflows/ont.nf'
include { haplotype_analysis; modifier_analysis; methylation_compare } from '../../subworkflows/haplotypes.nf'
include { allele_frequency; modifier_annotation } from '../../subworkflows/annotation.nf'

workflow parse_design {
    take :
        data

    main :
        DESIGN_INPUT( data )

        rows = DESIGN_INPUT.out.fastq_ch
            .splitCsv( header: ['sample', 'ont', 'unal_bam'], sep: ",", skip: 1 )
            .map { row -> [ row.sample.trim(), row.ont.trim(), (row.unal_bam ?: '').trim() ] }
            .branch { s, ont, bam ->
                build: bam.toUpperCase() in ['', 'NA', 'NAN', 'NONE']
                given: true }

        // no unaligned BAM in the design -> build one from the fastq
        FASTQ_TO_UNAL_BAM( rows.build.map { s, ont, bam -> tuple(s, file(ont, checkIfExists: true)) } )

        ont = rows.given
            .map { s, ont, bam -> tuple(s, file(ont, checkIfExists: true), file(bam, checkIfExists: true)) }
            .mix( FASTQ_TO_UNAL_BAM.out.unal_bam_ch )
            .groupTuple()

        MERGE_INPUTS( ont )

    emit :
        ont = MERGE_INPUTS.out.merged_inputs_ch
}

/*
//////////////////////// MAIN WORKFLOW ////////////////////////
*/

workflow {

    if (!params.pod5_design && !params.design) { exit 1, 'Neither --design nor --pod5_design specified!' }
    if (!params.genome) { exit 1, 'Genome fasta not specified!' }
    ch_genome = file(params.genome, checkIfExists: true)

    run_trio = params.run_trio_analysis && params.family_json
    if (params.run_trio_analysis && !params.family_json) {
        log.warn "--run_trio_analysis is set but --family_json is not -- running without trio analysis"
    }
    if (!params.gnomad_chm13_vcf) {
        log.warn "params.gnomad_chm13_vcf not set -- no gnomAD allele frequencies"
    }
    if (!params.kg_af_vcf && !params.kg_chm13_vcfs) {
        log.info "1000 Genomes CHM13 AF not configured (kg_chm13_vcfs / kg_af_vcf) -- allele frequencies come from gnomAD only"
    }

    // reference indexes: minimap2 .mmi (alignment) and samtools .fai
    minimap2_index( params.genome, params.index )
    reference_index = minimap2_index.out.index
    INDEX_REFERENCE( params.genome )
    samtools_fai_index = INDEX_REFERENCE.out.ref_indexed_ch

    ////////////////// 1. READS: input -> trim -> QC -> HERRO /////////////////////
    if (params.pod5_design) {
        pod5_basecall( params.pod5_design )
        ont_reads = pod5_basecall.out.ont
    } else {
        parse_design( params.design )
        ont_reads = parse_design.out.ont
    }
    if (params.debug) { ont_reads.view() }

    DORADO_TRIM( ont_reads )
    SAMTOOLS_CONVERT_BAM_TO_FASTQ( DORADO_TRIM.out.dorado_trim_output_ch )
    ont_ch = SAMTOOLS_CONVERT_BAM_TO_FASTQ.out.samtool_convert_unalbam2fastq   // (sid, unal_bam, fastq)

    NANOPLOT_RAW( ont_ch )
    // every output the summary plots (9) read; they start once all of these exist
    summary_wait_ch = NANOPLOT_RAW.out[0]
    if (params.run_read_length_plot) {
        READ_LENGTH_PLOT( ont_ch, file("${params.bin}/plot_read_length.py") )
        summary_wait_ch = summary_wait_ch.mix( READ_LENGTH_PLOT.out.stats_ch, READ_LENGTH_PLOT.out.counts_ch )
    }

    // methylation needs the raw (pre-HERRO) reads -- HERRO drops the MM/ML tags
    if (params.run_methylation) {
        minimap2_methylation( reference_index, ont_ch.map { sid, unal_bam, fastq -> tuple(sid, fastq) } )
    }

    herro_correction( ont_ch )
    reads_ch = herro_correction.out.ont_ch

    ////////////////// 2. FAMILY: split parents out /////////////////////
    // below runs on children only
    if (run_trio) {
        trio_family( params.family_json, reads_ch, reference_index, samtools_fai_index )
        reads_ch = trio_family.out.non_parent_ont_ch
    }

    ////////////////// (optional) ASSEMBLY -- not merged into the master VCF /////////////////////
    if (params.assemble_genome) {
        assembly( reads_ch, run_trio ? trio_family.out.trio_assembly : Channel.empty(),
                  reference_index, samtools_fai_index )
    }

    ////////////////// 3. ALIGNMENT, VARIANT CALLING, PHASING /////////////////////
    minimap2( reference_index, reads_ch.map { sid, unal_bam, fastq -> tuple(sid, fastq) } )
    clair3( samtools_fai_index, minimap2.out.bams )
    summary_wait_ch = summary_wait_ch.mix( minimap2.out.bams )

    sniffles( minimap2.out.bams )

    // longphase phases SNVs + SVs together and haplotags the BAM
    longphase_sv( samtools_fai_index,
                  clair3.out.clair3_ch.join( sniffles.out.sniffles_ch ).join( minimap2.out.bams ) )
    phased_bam_ch = longphase_sv.out.longphase_sv_ch          // (sid, bam, bai)
    phased_vcf_ch = longphase_sv.out.longphase_sv_vcf_ch      // (sid, vcf, tbi)
    phased_sv_ch  = longphase_sv.out.longphase_sv_sv_vcf_ch   // (sid, vcf, tbi) phased SVs

    ////////////////// 4. FAMILY PHASING + PARENT OF ORIGIN (trio families only) /////////////////////
    // Without parents the longphase VCFs go straight to consolidation.
    small_vcf_ch   = phased_vcf_ch.map { sid, vcf, tbi -> tuple(sid, vcf) }   // (child, small-variant VCF)
    parent_pair_ch = Channel.empty()   // (child, [father_vcf, mother_vcf])
    sv_origin_ch   = Channel.empty()   // (child, sv_trio_origin.tsv)
    origin_ch      = Channel.empty()   // (child, origin.tsv.gz)
    sib_ibd_ch     = Channel.value(file("NO_FILE"))   // cohort.sib_ibd_segments.tsv
    sib_parent_ch  = Channel.value(file("NO_FILE"))   // cohort.sib_parent_segments.tsv
    sib_linkage_ch = Channel.value(file("NO_FILE"))   // cohort.discordant_linkage.tsv
    if (run_trio) {
        // families keyed "<father>_<mother>"
        def fam_json = new groovy.json.JsonSlurper().parseText(file(params.family_json, checkIfExists: true).text)
        def families = [:]
        fam_json.each { child, p ->
            if (!(p instanceof Map) || !p.father || !p.mother) return
            def fid = "${p.father}_${p.mother}".toString()
            if (!families.containsKey(fid)) families[fid] = [father: p.father.toString(), mother: p.mother.toString(), children: []]
            families[fid].children << child.toString()
        }
        def member_rows = families.collectMany { fid, f ->
            ([f.father, f.mother] + f.children).collect { s -> tuple(s, fid) } }
        family_meta_ch = Channel.fromList( families.collect { fid, f -> tuple(fid, f.father, f.mother, f.children) } )

        // every member (children + parents): (sample, vcf, gvcf, bam)
        member_ch = clair3.out.clair3_ch.map { s, vcf, tbi -> tuple(s, vcf) }
            .mix( trio_family.out.parent_vcf )
            .join( clair3.out.clair3_gvcf_ch.mix( trio_family.out.parent_gvcf ) )
            .join( minimap2.out.bams.map { s, bam, bai -> tuple(s, bam) }
                   .mix( trio_family.out.parent_bam.map { s, bam, bai -> tuple(s, bam) } ) )

        // (family, [samples], [vcfs], [gvcfs], [bams], father, mother, children); both parents + >= 1 child
        family_ch = Channel.fromList( member_rows )
            .combine( member_ch, by: 0 )
            .map { s, fid, vcf, gvcf, bam -> tuple(fid, s, vcf, gvcf, bam) }
            .groupTuple()
            .join( family_meta_ch )
            .filter { fid, ss, vcfs, gvcfs, bams, father, mother, kids ->
                father in ss && mother in ss && kids.any { it in ss } }
            .map { fid, ss, vcfs, gvcfs, bams, father, mother, kids ->
                tuple(fid, ss, vcfs, gvcfs, bams, father, mother, kids.findAll { it in ss }) }

        // 4a merge member VCFs (gVCF fills hom-ref)
        FAMILY_VCF( samtools_fai_index,
                    family_ch.map { fid, ss, vcfs, gvcfs, bams, f, m, kids -> tuple(fid, ss, vcfs, gvcfs) },
                    file("${params.bin}/fill_gvcf_refcalls.py") )

        // 4b pedigree phasing
        WHATSHAP_PHASE_FAMILY( samtools_fai_index,
            family_ch.map { fid, ss, vcfs, gvcfs, bams, f, m, kids -> tuple(fid, f, m, kids, ss, bams) }
                .join( FAMILY_VCF.out.family_vcf_ch ) )
        trio_small_ch = WHATSHAP_PHASE_FAMILY.out.child_vcfs_ch       // -> (child, vcf)
            .flatMap { vcfs, tbis ->
                def vl = vcfs instanceof List ? vcfs : [vcfs]
                vl.collect { v -> tuple(v.name - '.trio.whatshapphase.vcf.gz', v) } }
        // WhatsHap VCF replaces longphase where available
        small_vcf_ch = small_vcf_ch.join( trio_small_ch, remainder: true )
            .filter { it[1] != null }
            .map { it -> tuple(it[0], it.size() > 2 && it[2] != null ? it[2] : it[1]) }

        // 4c parent of origin per small variant
        TRANSMISSION_HMM(
            family_ch.map { fid, ss, vcfs, gvcfs, bams, f, m, kids -> tuple(fid, f, m, kids) }
                .join( WHATSHAP_PHASE_FAMILY.out.family_vcf_ch ),
            file("${params.bin}/transmission_hmm.py"),
            file("${params.bin}/transmission_bed.py") )
        origin_ch = TRANSMISSION_HMM.out.origin_ch
            .flatten()
            .map { f -> tuple(f.name - '.origin.tsv.gz', f) }

        // 4e sibling sharing + linkage scan
        SIB_SHARING( file(params.family_json),
                     TRANSMISSION_HMM.out.segments_ch.map { fid, tsv -> tsv }.collect(),
                     file("${params.bin}/sib_sharing.py") )
        sib_ibd_ch     = SIB_SHARING.out.ibd_segments_ch
        sib_parent_ch  = SIB_SHARING.out.parent_segments_ch
        sib_linkage_ch = SIB_SHARING.out.linkage_ch
        summary_wait_ch = summary_wait_ch.mix( TRANSMISSION_HMM.out.segments_ch, TRANSMISSION_HMM.out.origin_ch,
                                               sib_ibd_ch, sib_linkage_ch )

        // 4d parent of origin per SV
        SV_TRIO_ORIGIN(
            phased_sv_ch.map { sid, vcf, tbi -> tuple(sid, vcf) }
                .join( phased_vcf_ch.map { sid, vcf, tbi -> tuple(sid, vcf) } )
                .join( trio_family.out.trio_sv ),
            file("${params.bin}/sv_trio_origin.py") )
        sv_origin_ch = SV_TRIO_ORIGIN.out.sv_trio_origin_ch.map { sid, tsv, blocks -> tuple(sid, tsv) }

        parent_pair_ch = trio_family.out.trio_phasing
            .map { child, father, mother, father_vcf, mother_vcf -> tuple(child, [father_vcf, mother_vcf]) }
    }

    ////////////////// 5. MASTER VCF: CONSOLIDATE -> SNPEFF -> ALLELE FREQUENCY /////////////////////
    no_file = file("NO_FILE")
    consolidate_variants(
        small_vcf_ch
            .join( phased_sv_ch.map { sid, vcf, tbi -> tuple(sid, vcf) } )
            .join( parent_pair_ch, remainder: true )
            .join( sv_origin_ch, remainder: true )
            .join( origin_ch, remainder: true )
            // drop right-only items (e.g. children with no reads)
            .filter { it.size() > 2 && it[1] != null && it[2] != null }
            .map { it ->
                def parents = it.size() > 3 ? it[3] : null
                def sv_tsv  = it.size() > 4 ? it[4] : null
                def org_tsv = it.size() > 5 ? it[5] : null
                tuple(it[0], it[1], it[2],
                      parents ? parents[0] : no_file, parents ? parents[1] : no_file,
                      sv_tsv ?: no_file, org_tsv ?: no_file) }
    )
    summary_wait_ch = summary_wait_ch.mix( consolidate_variants.out.consolidated_ch )

    if (params.run_snpeff) {
        if (!params.snpeff_db) { exit 1, 'params.snpeff_db not set!' }
        if (!params.snpeff_data_dir) { exit 1, 'params.snpeff_data_dir not set!' }

        snpeff( consolidate_variants.out.consolidated_ch, ch_genome,
                params.snpeff_gtf ? file(params.snpeff_gtf, checkIfExists: true) : file("NO_FILE") )

        kg_af_vcf_ch = Channel.value(file("NO_FILE"))
        if (params.kg_af_vcf || params.kg_chm13_vcfs) {
            kg_af()
            kg_af_vcf_ch = kg_af.out.kg_af_ch
        }
        allele_frequency( snpeff.out.snpeff_vcf_ch, kg_af_vcf_ch )
        summary_wait_ch = summary_wait_ch.mix( allele_frequency.out.af_vcf )
    }

    def cmp_gtf_path = params.cnv_repeat_gtf ?: params.snpeff_gtf

    // inputs of the final integration (8); NO_FILE = that analysis didn't run
    int_passing_ch  = Channel.value(file("NO_FILE"))
    int_variants_ch = Channel.value(file("NO_FILE"))
    int_repeat_ch   = Channel.value(file("NO_FILE"))
    int_cnv_ch      = Channel.value(file("NO_FILE"))
    int_meth_ch     = Channel.value(file("NO_FILE"))

    ////////////////// 6. MODIFIER ANALYSIS (trio families only) /////////////////////
    if (run_trio) {

        if (params.run_modifier_analysis) {
            if (!params.run_snpeff) {
                log.warn "--run_modifier_analysis needs snpEff annotation (--run_snpeff) -- skipping the modifier search"
            } else {
                if (!cmp_gtf_path) { exit 1, 'params.cnv_repeat_gtf (or params.snpeff_gtf) must be set for run_modifier_analysis' }
                modifier_analysis(
                    file(params.family_json), allele_frequency.out.af_vcf,
                    sib_ibd_ch,
                    params.primary_variants ? file(params.primary_variants, checkIfExists: true) : file("NO_FILE"),
                    file(cmp_gtf_path, checkIfExists: true),
                    clair3.out.clair3_gvcf_ch          // (child, gVCF): confident "absent" in the severe sib
                )
                int_passing_ch  = modifier_analysis.out.passing_genes_ch
                int_variants_ch = modifier_analysis.out.modifier_variants_ch
                summary_wait_ch = summary_wait_ch.mix( modifier_analysis.out.passing_genes_ch,
                                                       modifier_analysis.out.modifier_variants_ch )

                // 6c. AlphaGenome / AlphaMissense on recurrent genes
                if (params.run_alphagenome || params.run_alphagenome_api || params.alphamissense_tsv) {
                    modifier_annotation(
                        modifier_analysis.out.mild_candidate_vcf_ch,
                        modifier_analysis.out.severe_candidate_vcf_ch,
                        samtools_fai_index
                    )
                }
            }
        }
    }

    ////////////////// 7. OTHER MILD vs SEVERE COMPARISONS /////////////////////
    // 7a. METHYLATION -- modkit per haplotype on raw reads
    if (params.run_methylation) {
        methylation_haplotag( phased_bam_ch, minimap2_methylation.out.bams )
        modkit( methylation_haplotag.out.haplotagged, samtools_fai_index )

        if (run_trio) {
            if (!cmp_gtf_path) { exit 1, 'params.cnv_repeat_gtf (or params.snpeff_gtf) must be set for run_methylation' }
            methylation_compare(
                file(params.family_json), modkit.out.modkit, phased_vcf_ch,
                trio_family.out.parent_vcf, sib_parent_ch,
                file(cmp_gtf_path, checkIfExists: true)
            )
            int_meth_ch = methylation_compare.out.flagged_ch
            summary_wait_ch = summary_wait_ch.mix( int_meth_ch )
        }
    }

    // 7b. REPEAT EXPANSIONS -- Straglr
    straglr( phased_bam_ch, samtools_fai_index )
    haplotype_annotate_straglr( straglr.out.straglr.join( phased_bam_ch ) )
    if (params.family_json && params.run_repeat_compare) {
        repeat_compare(
            file(params.family_json),
            straglr.out.straglr,
            cmp_gtf_path ? file(cmp_gtf_path, checkIfExists: true) : file("NO_FILE"),
            params.repeat_known_loci_bed ? file(params.repeat_known_loci_bed, checkIfExists: true) : file("NO_FILE")
        )
        int_repeat_ch = repeat_compare.out.repeat_pairs_ch
        summary_wait_ch = summary_wait_ch.mix( repeat_compare.out.repeat_gene_summary_ch, int_repeat_ch )
    }

    // 7c. CNV -- Spectre
    spectre( phased_bam_ch, samtools_fai_index )
    haplotype_annotate_spectre( spectre.out.spectre_bed_ch.join( phased_bam_ch ) )
    if (params.family_json && params.run_cnv_compare) {
        if (!cmp_gtf_path) { exit 1, 'params.cnv_repeat_gtf (or params.snpeff_gtf) must be set for run_cnv_compare' }
        cnv_compare( file(params.family_json), spectre.out.spectre_vcf_ch, file(cmp_gtf_path, checkIfExists: true) )
        int_cnv_ch = cnv_compare.out.cnv_pairs_ch
        summary_wait_ch = summary_wait_ch.mix( cnv_compare.out.cnv_gene_cn_ch, cnv_compare.out.cnv_gene_summary_ch, int_cnv_ch )
    }

    // 7d. PARAPHASE
    paraphase( phased_bam_ch, samtools_fai_index )

    ////////////////// 8. INTEGRATION (trio families only) /////////////////////
    if (run_trio && cmp_gtf_path) {
        MODIFIER_INTEGRATION(
            file(params.family_json), file(cmp_gtf_path, checkIfExists: true),
            sib_ibd_ch, sib_linkage_ch,
            int_passing_ch, int_variants_ch,
            int_repeat_ch, int_cnv_ch, int_meth_ch,
            file("${params.bin}/_modifier_common.py"),
            file("${params.bin}/_cnv_repeat_common.py"),
            file("${params.bin}/modifier_integration.py")
        )
        summary_wait_ch = summary_wait_ch.mix( MODIFIER_INTEGRATION.out.evidence_ch, MODIFIER_INTEGRATION.out.ranking_ch )
    }

    ////////////////// 9. SUMMARY FIGURES + POWERPOINT /////////////////////
    // <results>/summary_plots: qc/, haplotypes/, modifier/ and summary_plots.pptx
    if (params.run_summary_plots) {
        SUMMARY_PLOTS(
            summary_wait_ch.collect().map { 'ready' },
            file(params.results).toAbsolutePath().toString(),
            samtools_fai_index,
            files("${params.bin}/summary_plots/*.py"),
            params.family_json ? file(params.family_json, checkIfExists: true) : file("NO_FILE")
        )
    }
}
