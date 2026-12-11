#!/usr/bin/env nextflow

/*
========================================================================================
                         long read sequencing pipeline
========================================================================================
Ben Pastore
pastore.28@osu.edu

Flow (each stage is a numbered section in the workflow below):
  1. reads        parse design / basecall pod5 -> dorado trim -> QC -> HERRO correction
  2. family       split parents out (family.json); parents get alignment + Clair3 + Sniffles only
  3. alignment    minimap2 -> Clair3 + Sniffles -> longphase (SNV+SV phased together)
                  -> per child: phased SNV VCF, phased SV VCF, haplotagged BAM
  4. trio phasing Clair3 VCF + gVCF per member -> bcftools norm + merge (FAMILY_VCF)
                  -> WhatsHap --ped (the child's final phased small-variant VCF)
                  -> transmission HMM: parent of origin per small variant (TRANSMISSION_HMM);
                  SV parent of origin (SV_TRIO_ORIGIN). Both feed INFO/ORIGIN in stage 5.
                  Sibling sharing (SIB_SHARING): per mild / severe pair and parent, same or
                  different parental copy, + discordant-sib linkage scan.
  5. master VCF   consolidate (small variants + SVs, INFO/ORIGIN, PAT_HAP/MAT_HAP) -> snpEff
                  -> population AF
  6. modifiers    6b variants   per family, the mild child's passing genes vs the severe sib
                                (homozygous / compound het / regulatory; the severe sib's
                                status corrected by shared parental copies), then recurrence
                                across mild children
                  6c scoring    AlphaGenome / AlphaMissense on every mild and severe variant
                                in the recurrent genes (two deduplicated VCFs)
  7. other mild vs severe comparisons (each optional)
                  7a methylation  modkit per haplotype -> promoter 5mC per parental copy
                  7b repeats      Straglr (+ haplotype) -> repeat-expansion comparison
                  7c CNV          Spectre (+ haplotype) -> copy-number comparison
                  7d paraphase    paralog / segmental-duplication genes (per sample)
  8. integration  every mild vs severe result per (pair, gene) + sharing (was the
                  difference inherited?) + linkage p -> gene ranking, parent of origin

  With parents:
    FAMILY_VCF -> WHATSHAP_PHASE_FAMILY -> TRANSMISSION_HMM -> SIB_SHARING --------------+
                        |                       | (origin per child)                       |
                        +-> child VCFs --+      v                                          +-> MODIFIER_VARIANTS -> GENE_RECURRENCE
    SV_TRIO_ORIGIN ----------------------+-> CONSOLIDATE (INFO/ORIGIN) -> SNPEFF -> AF ----+     -> AlphaGenome / AlphaMissense
    SIB_SHARING -> METHYLATION_COMPARE
    MODIFIER_VARIANTS + REPEAT/CNV/METHYLATION_COMPARE + SIB_SHARING -> MODIFIER_INTEGRATION
  (assembly: off by default, --assemble_genome true; see subworkflows/assembly.nf)
  Final mild vs severe outputs, <results>/10_modifier_analysis/:
    cnv/  repeat_expansion/  methylation/  variants/
    cohort.modifier_evidence.tsv  cohort.modifier_gene_ranking.tsv  cohort.parent_of_origin.tsv
----------------------------------------------------------------------------------------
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
    --design [file]                     Comma-separated: sample, ONT fastq, ONT unaligned bam (rows per sample are merged)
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
include { MERGE_INPUTS; SAMTOOLS_CONVERT_BAM_TO_FASTQ; INDEX_REFERENCE } from '../../modules/samtools/main.nf'
include { DORADO_TRIM } from '../../modules/dorado/main.nf'
include { NANOPLOT_RAW } from '../../modules/nanoplot/main.nf'
include { READ_LENGTH_PLOT } from '../../modules/read_length_plot/main.nf'
include { WHATSHAP_PHASE_FAMILY } from '../../modules/whatshap/main.nf'
include { SV_TRIO_ORIGIN } from '../../modules/sv_trio_origin/main.nf'
include { FAMILY_VCF } from '../../modules/family_vcf/main.nf'
include { TRANSMISSION_HMM; SIB_SHARING } from '../../modules/transmission/main.nf'
include { MODIFIER_INTEGRATION } from '../../modules/modifier/main.nf'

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

        ont = DESIGN_INPUT.out.fastq_ch
            .splitCsv( header: ['sample', 'ont', 'unal_bam'], sep: ",", skip: 1 )
            .map { row -> [ row.sample, file(row.ont), file(row.unal_bam) ] }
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
    if (params.run_read_length_plot) {
        READ_LENGTH_PLOT( ont_ch, file("${params.bin}/plot_read_length.py") )
    }

    // methylation needs the raw (pre-HERRO) reads -- HERRO drops the MM/ML tags
    if (params.run_methylation) {
        minimap2_methylation( reference_index, ont_ch.map { sid, unal_bam, fastq -> tuple(sid, fastq) } )
    }

    herro_correction( ont_ch )
    reads_ch = herro_correction.out.ont_ch

    ////////////////// 2. FAMILY: split parents out /////////////////////
    // Parents only get alignment + Clair3 + Sniffles (inside trio_family);
    // everything below runs on children only.
    if (run_trio) {
        trio_family( params.family_json, reads_ch, reference_index, samtools_fai_index )
        reads_ch = trio_family.out.non_parent_ont_ch
    }

    ////////////////// (optional) ASSEMBLY -- off by default /////////////////////
    // Standalone branch: dipcall / hapdiff calls are published under
    // 04_assembly / 06_variants but are NOT merged into the alignment-based
    // master VCF (stage 5) -- the two call sets are kept separate.
    if (params.assemble_genome) {
        assembly( reads_ch, run_trio ? trio_family.out.trio_assembly : Channel.empty(),
                  reference_index, samtools_fai_index )
    }

    ////////////////// 3. ALIGNMENT, VARIANT CALLING, PHASING /////////////////////
    minimap2( reference_index, reads_ch.map { sid, unal_bam, fastq -> tuple(sid, fastq) } )
    clair3( samtools_fai_index, minimap2.out.bams )

    // SVs called unphased on the same minimap2 BAM as Clair3
    sniffles( minimap2.out.bams )

    // ONE longphase run phases SNVs/indels + SVs together and haplotags the
    // BAM; its BAM / SNV VCF / SV VCF (same phase blocks) feed everything below
    longphase_sv( samtools_fai_index,
                  clair3.out.clair3_ch.join( sniffles.out.sniffles_ch ).join( minimap2.out.bams ) )
    phased_bam_ch = longphase_sv.out.longphase_sv_ch          // (sid, bam, bai)
    phased_vcf_ch = longphase_sv.out.longphase_sv_vcf_ch      // (sid, vcf, tbi)
    phased_sv_ch  = longphase_sv.out.longphase_sv_sv_vcf_ch   // (sid, vcf, tbi) phased SVs

    ////////////////// 4. FAMILY PHASING + PARENT OF ORIGIN (trio families only) /////////////////////
    // Without parents: the longphase VCFs (single-individual, read-based
    // phase) go straight to consolidation and there is no INFO/ORIGIN.
    // With parents, per family (father + mother + all their children):
    //  4a FAMILY_VCF       every member's Clair3 VCF: PASS, bcftools norm
    //                      (left-align, split multiallelics), bcftools merge;
    //                      missing GT -> 0/0 where the member's gVCF is
    //                      confidently hom-ref (else stays missing)
    //  4b WHATSHAP_PHASE_FAMILY  family.ped + whatshap phase --ped with every
    //                      member's reads -> phased family VCF + one phased
    //                      VCF per child (replaces the longphase VCF)
    //  4c TRANSMISSION_HMM which parental haplotype each child inherited
    //                      along each chromosome (HMM), then every child ALT
    //                      site labelled paternal / maternal / both / unknown
    //  4d SV_TRIO_ORIGIN   SVs (WhatsHap can't phase them): is the SV in the
    //                      father's / mother's Sniffles calls, + its longphase
    //                      haplotype mapped to a parent
    //  4e SIB_SHARING      per mild x severe pair and parent: same / different
    //                      parental copy (feeds 6 and 7a) + linkage scan
    // 4c + 4d become INFO/ORIGIN in consolidation (5).
    small_vcf_ch   = phased_vcf_ch.map { sid, vcf, tbi -> tuple(sid, vcf) }   // (child, small-variant VCF)
    parent_pair_ch = Channel.empty()   // (child, [father_vcf, mother_vcf])
    sv_origin_ch   = Channel.empty()   // (child, sv_trio_origin.tsv)
    origin_ch      = Channel.empty()   // (child, origin.tsv.gz)
    // sibling sharing (4e); NO_FILE when there are no families
    sib_ibd_ch     = Channel.value(file("NO_FILE"))   // cohort.sib_ibd_segments.tsv
    sib_parent_ch  = Channel.value(file("NO_FILE"))   // cohort.sib_parent_segments.tsv
    sib_linkage_ch = Channel.value(file("NO_FILE"))   // cohort.discordant_linkage.tsv
    if (run_trio) {
        // families from family.json, keyed "<father>_<mother>"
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

        // (family, [samples], [vcfs], [gvcfs], [bams], father, mother, children)
        // -- only families with both parents and >= 1 child sequenced
        family_ch = Channel.fromList( member_rows )
            .combine( member_ch, by: 0 )
            .map { s, fid, vcf, gvcf, bam -> tuple(fid, s, vcf, gvcf, bam) }
            .groupTuple()
            .join( family_meta_ch )
            .filter { fid, ss, vcfs, gvcfs, bams, father, mother, kids ->
                father in ss && mother in ss && kids.any { it in ss } }
            .map { fid, ss, vcfs, gvcfs, bams, father, mother, kids ->
                tuple(fid, ss, vcfs, gvcfs, bams, father, mother, kids.findAll { it in ss }) }

        // 4a
        FAMILY_VCF( samtools_fai_index,
                    family_ch.map { fid, ss, vcfs, gvcfs, bams, f, m, kids -> tuple(fid, ss, vcfs, gvcfs) },
                    file("${params.bin}/fill_gvcf_refcalls.py") )

        // 4b
        WHATSHAP_PHASE_FAMILY( samtools_fai_index,
            family_ch.map { fid, ss, vcfs, gvcfs, bams, f, m, kids -> tuple(fid, f, m, kids, ss, bams) }
                .join( FAMILY_VCF.out.family_vcf_ch ) )
        trio_small_ch = WHATSHAP_PHASE_FAMILY.out.child_vcfs_ch       // -> (child, vcf)
            .flatMap { vcfs, tbis ->
                def vl = vcfs instanceof List ? vcfs : [vcfs]
                vl.collect { v -> tuple(v.name - '.trio.whatshapphase.vcf.gz', v) } }
        // children in a phased family use the WhatsHap VCF, others keep longphase
        small_vcf_ch = small_vcf_ch.join( trio_small_ch, remainder: true )
            .filter { it[1] != null }
            .map { it -> tuple(it[0], it.size() > 2 && it[2] != null ? it[2] : it[1]) }

        // 4c
        TRANSMISSION_HMM(
            family_ch.map { fid, ss, vcfs, gvcfs, bams, f, m, kids -> tuple(fid, f, m, kids) }
                .join( WHATSHAP_PHASE_FAMILY.out.family_vcf_ch ),
            file("${params.bin}/transmission_hmm.py"),
            file("${params.bin}/transmission_bed.py") )
        origin_ch = TRANSMISSION_HMM.out.origin_ch
            .flatten()
            .map { f -> tuple(f.name - '.origin.tsv.gz', f) }

        // 4e sibling sharing: per mild x severe pair and parent, same /
        //    different parental copy, + the discordant-sib linkage scan
        SIB_SHARING( file(params.family_json),
                     TRANSMISSION_HMM.out.segments_ch.map { fid, tsv -> tsv }.collect(),
                     file("${params.bin}/sib_sharing.py") )
        sib_ibd_ch     = SIB_SHARING.out.ibd_segments_ch
        sib_parent_ch  = SIB_SHARING.out.parent_segments_ch
        sib_linkage_ch = SIB_SHARING.out.linkage_ch

        // 4d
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
    // 5a consolidate: small variants (small_vcf_ch) + SVs (phased_sv_ch) ->
    //    <child>.master.vcf, one row per site, INFO/ORIGIN with parents
    // 5b snpEff: + INFO/ANN.  5c allele frequency: + gnomAD / 1000 Genomes AF.
    no_file = file("NO_FILE")
    consolidate_variants(
        small_vcf_ch
            .join( phased_sv_ch.map { sid, vcf, tbi -> tuple(sid, vcf) } )
            .join( parent_pair_ch, remainder: true )
            .join( sv_origin_ch, remainder: true )
            .join( origin_ch, remainder: true )
            // remainder also emits right-only items (e.g. a family.json child
            // with no reads) -- drop those; index rather than destructure
            .filter { it.size() > 2 && it[1] != null && it[2] != null }
            .map { it ->
                def parents = it.size() > 3 ? it[3] : null
                def sv_tsv  = it.size() > 4 ? it[4] : null
                def org_tsv = it.size() > 5 ? it[5] : null
                tuple(it[0], it[1], it[2],
                      parents ? parents[0] : no_file, parents ? parents[1] : no_file,
                      sv_tsv ?: no_file, org_tsv ?: no_file) }
    )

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
    }

    // gene model for every mild vs severe comparison below
    def cmp_gtf_path = params.cnv_repeat_gtf ?: params.snpeff_gtf

    // inputs of the final integration (8); NO_FILE = that analysis didn't run
    int_passing_ch  = Channel.value(file("NO_FILE"))
    int_variants_ch = Channel.value(file("NO_FILE"))
    int_repeat_ch   = Channel.value(file("NO_FILE"))
    int_cnv_ch      = Channel.value(file("NO_FILE"))
    int_meth_ch     = Channel.value(file("NO_FILE"))

    ////////////////// 6. MODIFIER ANALYSIS (trio families only) /////////////////////
    if (run_trio) {

        // (hap-ibd sibling IBD, haplotype_analysis, is replaced by SIB_SHARING (4e))
        // haplotype_analysis( file(params.family_json), WHATSHAP_PHASE_FAMILY.out.family_vcf_ch, samtools_fai_index )

        // Modifier analysis: the severe sib's status at each mild variant
        // is corrected by which parental copies the sibs share (4e);
        // optional cis / trans to the primary disease variant
        if (params.run_modifier_analysis) {
            if (!params.run_snpeff) {
                log.warn "--run_modifier_analysis needs snpEff annotation (--run_snpeff) -- skipping the modifier search"
            } else {
                if (!cmp_gtf_path) { exit 1, 'params.cnv_repeat_gtf (or params.snpeff_gtf) must be set for run_modifier_analysis' }
                modifier_analysis(
                    file(params.family_json), allele_frequency.out.af_vcf,
                    sib_ibd_ch,
                    params.primary_variants ? file(params.primary_variants, checkIfExists: true) : file("NO_FILE"),
                    file(cmp_gtf_path, checkIfExists: true)
                )
                int_passing_ch  = modifier_analysis.out.passing_genes_ch
                int_variants_ch = modifier_analysis.out.modifier_variants_ch

                // 6c. ALPHAGENOME / ALPHAMISSENSE
                // every mild / severe variant in the genes passing in >=
                // modifier_min_mild mild children, one chain per side; each
                // tool's per-variant output as is
                // (<results>/10_modifier_analysis/variants/<tool>/{mild,severe})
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
    // Each starts from the stage 3 haplotagged BAM; the per-sample calls run
    // for every child, the mild vs severe comparison needs --family_json.
    // Results: <results>/10_modifier_analysis/{methylation,repeat_expansion,cnv}

    // 7a. METHYLATION -- modkit per haplotype on the raw (pre-HERRO) reads,
    //     HP tags copied over from the phased BAM; then (trio families) mild
    //     vs severe promoter 5mC, combined and per parental copy, each copy
    //     labelled shared / not_shared from the 6a segments
    if (params.run_methylation) {
        methylation_haplotag( phased_bam_ch, minimap2_methylation.out.bams )
        modkit( methylation_haplotag.out.haplotagged, samtools_fai_index )

        // mild vs severe, per parental copy, each copy labelled shared /
        // not_shared from the 4e sibling sharing
        if (run_trio) {
            if (!cmp_gtf_path) { exit 1, 'params.cnv_repeat_gtf (or params.snpeff_gtf) must be set for run_methylation' }
            methylation_compare(
                file(params.family_json), modkit.out.modkit, phased_vcf_ch,
                trio_family.out.parent_vcf, sib_parent_ch,
                file(cmp_gtf_path, checkIfExists: true)
            )
            int_meth_ch = methylation_compare.out.flagged_ch
        }
    }

    // 7b. REPEAT EXPANSIONS -- Straglr, haplotype from the BAM's HP tags,
    //     then mild vs severe per locus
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
    }

    // 7c. CNV -- Spectre, haplotype from the BAM's HP tags, then mild vs
    //     severe gene copy number
    spectre( phased_bam_ch, samtools_fai_index )
    haplotype_annotate_spectre( spectre.out.spectre_bed_ch.join( phased_bam_ch ) )
    if (params.family_json && params.run_cnv_compare) {
        if (!cmp_gtf_path) { exit 1, 'params.cnv_repeat_gtf (or params.snpeff_gtf) must be set for run_cnv_compare' }
        cnv_compare( file(params.family_json), spectre.out.spectre_vcf_ch, file(cmp_gtf_path, checkIfExists: true) )
        int_cnv_ch = cnv_compare.out.cnv_pairs_ch
    }

    // 7d. PARAPHASE -- paralog / segmental-duplication genes, per sample
    paraphase( phased_bam_ch, samtools_fai_index )

    ////////////////// 8. INTEGRATION (trio families only) /////////////////////
    // Every mild vs severe result per (pair, gene) -- variants (6), repeats
    // (7b), CNV (7c), methylation (7a), whichever ran -- with the sibs'
    // sharing there (IBD2 = the difference wasn't inherited), the linkage
    // p, a gene ranking and the candidates' parent of origin
    // (<results>/10_modifier_analysis/cohort.modifier_*.tsv)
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
    }
}
