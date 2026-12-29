/*
    Subworkflow for amplicon and non-amplicon consensus sequence generation for Nanopore data

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// Clair3 model
include { ARTIC_GET_MODELS } from '../../../modules/local/artic/get_model/main'

// Read QC
include { ARTIC_GUPPYPLEX } from '../../../modules/local/artic/guppyplex/main'
include { CHOPPER } from '../../../modules/local/chopper/main'

// Alignment
include { MINIMAP2_ALIGN } from '../../../modules/local/minimap2/main'

// Amplicon Specific Tools
include { ARTIC_ALIGN_TRIM } from '../../../modules/local/artic/align_trim/main'
include { SPLIT_BED_BY_POOL } from '../../../modules/local/custom/utils.nf'
include { CREATE_TILING_BED } from '../../../modules/local/custom/utils.nf'
include { ARTIC_VCF_MERGE } from '../../../modules/local/artic/vcf_merge/main'
include { ARTIC_MAKE_DEPTH_MASK } from '../../../modules/local/artic/make_depth_mask/main'

// Variant Calling & Handling
include { CLAIR3_VARIANTS } from '../../../modules/local/clair3/main'
include { ARTIC_VCF_FILTER } from '../../../modules/local/artic/vcf_filter/main'
include { CUSTOM_MAKE_DEPTH_MASK } from '../../../modules/local/artic/make_depth_mask/main'

// Consensus Generation
// ARTIC_MASK removed: use original reference FASTA directly
include { BCFTOOLS_NORM } from '../../../modules/local/bcftools/norm/main'
include { BCFTOOLS_CONSENSUS } from '../../../modules/local/bcftools/consensus/main'

// Artic Analysis Pipeline
include { ARTIC_MINION } from '../../../modules/local/artic/minion/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow WF_NANOPORE_CONSENSUS {

    take:
    ch_fastqs       // channel: [ val(meta), file(fastqs) ]
    ch_reference    // channel: [ val(meta), file(reference) ]
    ch_fai          // channel: [ file(fai) ]
    ch_primer_bed   // channel: [ file(primer.bed) ]
    ch_amplicon_bed // channel: [ file(amplicon.bed) ]

    main:

    // Tool version tracking
    ch_versions = channel.empty()

    // Clair3 model
    ch_model = channel.empty()

    if ( params.local_model ) {
        ch_model = file(params.local_model, type: 'dir', checkIfExists: true)
    } else {
        ARTIC_GET_MODELS(params.model)
        ch_model = ARTIC_GET_MODELS.out.model
    }

    // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ //
    // Read QC and Statistics
    // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ //

    // Filter reads by read lengths
    ARTIC_GUPPYPLEX(
        ch_fastqs
    )

    ch_fastqs = ARTIC_GUPPYPLEX.out.fastq
    ch_versions = ch_versions.mix(ARTIC_GUPPYPLEX.out.versions)

    // Filter reads by quality
    CHOPPER(
        ch_fastqs
    )

    ch_versions = ch_versions.mix(CHOPPER.out.versions)
    ch_fastqs = CHOPPER.out.fastq

    // Pass/fail reads based on count after length and quality filtering
    ch_fastqs
        .branch { _meta, fastq ->
            empty: !fastq.exists() || fastq.size() < 50 || fastq.countFastq() < params.min_reads
            pass: true
        }
        .set { ch_filtered_fastqs }

    if ( !params.use_artic_tool ) {

        // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ //
        // Alignment
        // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ //

        // Align reads to the original reference
        MINIMAP2_ALIGN(
            ch_filtered_fastqs.pass,
            ch_reference
        )

        ch_versions = ch_versions.mix(MINIMAP2_ALIGN.out.versions)

        ch_bam = MINIMAP2_ALIGN.out.bam

        ch_clair3_input = ch_bam
            .map { meta, bam, bai ->
                tuple(meta, bam, bai, '', [])
            }

        if ( params.primer_bed ) {

            // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ //
         
