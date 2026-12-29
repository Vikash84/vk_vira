/*
 * Nanopore consensus sequence generation
 *
 * Modified to use the ORIGINAL reference FASTA directly.
 *
 * Clair3 -> ARTIC_VCF_FILTER -> BCFTOOLS_NORM
 *        -> BCFTOOLS_CONSENSUS
 *
 * Consensus:
 *   - Original reference FASTA
 *   - PASS variants
 *   - Low-coverage masking
 *   - No ARTIC_MASK preprocessing
 */

// Clair3 model
include { ARTIC_GET_MODELS } from '../../../modules/local/artic/get_model/main'

// Read QC
include { ARTIC_GUPPYPLEX } from '../../../modules/local/artic/guppyplex/main'
include { CHOPPER } from '../../../modules/local/chopper/main'

// Alignment
include { MINIMAP2_ALIGN } from '../../../modules/local/minimap2/main'

// Amplicon-specific tools
include { ARTIC_ALIGN_TRIM } from '../../../modules/local/artic/align_trim/main'
include { SPLIT_BED_BY_POOL } from '../../../modules/local/custom/utils.nf'
include { CREATE_TILING_BED } from '../../../modules/local/custom/utils.nf'
include { ARTIC_VCF_MERGE } from '../../../modules/local/artic/vcf_merge/main'
include { ARTIC_MAKE_DEPTH_MASK } from '../../../modules/local/artic/make_depth_mask/main'

// Variant calling and filtering
include { CLAIR3_VARIANTS } from '../../../modules/local/clair3/main'
include { ARTIC_VCF_FILTER } from '../../../modules/local/artic/vcf_filter/main'
include { CUSTOM_MAKE_DEPTH_MASK } from '../../../modules/local/artic/make_depth_mask/main'

// Consensus generation
include { BCFTOOLS_NORM } from '../../../modules/local/bcftools/norm/main'
include { BCFTOOLS_CONSENSUS } from '../../../modules/local/bcftools/consensus/main'

// Alternative ARTIC workflow
include { ARTIC_MINION } from '../../../modules/local/artic/minion/main'


workflow WF_NANOPORE_CONSENSUS {

    take:
    ch_fastqs
    ch_reference
    ch_fai
    ch_primer_bed
    ch_amplicon_bed

    main:

    // --------------------------------------------------
    // Tool version tracking
    // --------------------------------------------------

    ch_versions = channel.empty()

    // --------------------------------------------------
    // Clair3 model
    // --------------------------------------------------

    ch_model = channel.empty()

    if ( params.local_model ) {

        ch_model = file(
            params.local_model,
            type: 'dir',
            checkIfExists: true
        )

    } else {

        ARTIC_GET_MODELS(params.model)

        ch_model = ARTIC_GET_MODELS.out.model
    }

    // --------------------------------------------------
    // Read filtering
    // --------------------------------------------------

    ARTIC_GUPPYPLEX(
        ch_fastqs
    )

    ch_fastqs = ARTIC_GUPPYPLEX.out.fastq

    ch_versions = ch_versions.mix(
        ARTIC_GUPPYPLEX.out.versions
    )

    CHOPPER(
        ch_fastqs
    )

    ch_fastqs = CHOPPER.out.fastq

    ch_versions = ch_versions.mix(
        CHOPPER.out.versions
    )

    // --------------------------------------------------
    // Check minimum read count
    // --------------------------------------------------

    ch_fastqs
        .branch { meta, fastq ->

            empty:
                !fastq.exists() ||
                fastq.size() < 50 ||
                fastq.countFastq() < params.min_reads

            pass:
                true

        }
        .set { ch_filtered_fastqs }


    // ==================================================
    // CLAIR3 CONSENSUS WORKFLOW
    // ==================================================

    if ( !params.use_artic_tool ) {

        // ----------------------------------------------
        // Alignment
        // ----------------------------------------------

        MINIMAP2_ALIGN(
            ch_filtered_fastqs.pass,
            ch_reference
        )

        ch_versions = ch_versions.mix(
            MINIMAP2_ALIGN.out.versions
        )

        ch_bam = MINIMAP2_ALIGN.out.bam

        ch_clair3_input = ch_bam
            .map { meta, bam, bai ->

                tuple(
                    meta,
                    bam,
                    bai,
                    '',
                    []
                )
            }

        // ----------------------------------------------
        // Amplicon-specific processing
        // ----------------------------------------------

        if ( params.primer_bed ) {

            ARTIC_ALIGN_TRIM(
                ch_bam,
                ch_primer_bed,
                'primers',
                params.platform
            )

            ch_bam = ARTIC_ALIGN_TRIM.out.bam

            ch_versions = ch_versions.mix(
                ARTIC_ALIGN_TRIM.out.versions
            )

            if ( !params.no_pool_split ) {

                SPLIT_BED_BY_POOL(
                    ch_amplicon_bed
                )

                ch_bed_pools = SPLIT_BED_BY_POOL.out.bed
                    .flatten()
                    .map { bed ->

                        [
                            bed.baseName.replaceAll(
                                ~/\.bed$/,
                                ''
                            ),
                            file(bed)
                        ]
                    }

            } else {

                CREATE_TILING_BED(
                    ch_amplicon_bed
                )

                ch_bed_pools = CREATE_TILING_BED.out.bed
                    .map { bed ->

                        [
                            bed.baseName.replaceAll(
                                ~/\.bed$/,
                                ''
                            ),
                            file(bed)
                        ]
                    }
            }

            ch_clair3_input = ch_bam
                .combine(ch_bed_pools)
        }

        // ----------------------------------------------
        // Clair3 variant calling
        // ----------------------------------------------

        CLAIR3_VARIANTS(
            ch_clair3_input,
            ch_reference,
            ch_fai,
            ch_model,
            params.no_pool_split
        )

        ch_primary_vcf = CLAIR3_VARIANTS.out.vcf

        ch_versions = ch_versions.mix(
            CLAIR3_VARIANTS.out.versions
        )

        // ----------------------------------------------
        // Merge VCFs for amplicon data
        // ----------------------------------------------

        if ( params.primer_bed ) {

            ARTIC_VCF_MERGE(
                ch_primary_vcf.groupTuple(),
                ch_primer_bed
            )

            ch_primary_vcf = ARTIC_VCF_MERGE.out.vcf

            ch_versions = ch_versions.mix(
                ARTIC_VCF_MERGE.out.versions
            )
        }

        // ----------------------------------------------
        // Filter variants
        // ----------------------------------------------

        ARTIC_VCF_FILTER(
            ch_primary_vcf
        )

        ch_versions = ch_versions.mix(
            ARTIC_VCF_FILTER.out.versions
        )

        // ----------------------------------------------
        // Generate low-coverage mask
        // ----------------------------------------------

        if ( params.primer_bed ) {

            ARTIC_MAKE_DEPTH_MASK(
                ch_bam,
                ch_reference
            )

            ch_depth_mask =
                ARTIC_MAKE_DEPTH_MASK.out.coverage_mask

            ch_versions = ch_versions.mix(
                ARTIC_MAKE_DEPTH_MASK.out.versions
            )

        } else {

            CUSTOM_MAKE_DEPTH_MASK(
                ch_bam,
                ch_reference
            )

            ch_depth_mask =
                CUSTOM_MAKE_DEPTH_MASK.out.coverage_mask

            ch_versions = ch_versions.mix(
                CUSTOM_MAKE_DEPTH_MASK.out.versions
            )
        }

        // ==================================================
        // MODIFIED CONSENSUS GENERATION
        // ==================================================

        /*
         * IMPORTANT:
         *
         * Use ORIGINAL reference instead of:
         *
         * ARTIC_MASK.out.preconsensus
         *
         * Failed variants are not used to modify the
         * reference before consensus generation.
         */

        // ----------------------------------------------
        // Normalize PASS variants using original reference
        // ----------------------------------------------

        BCFTOOLS_NORM(
            ch_reference
                .join(
                    ARTIC_VCF_FILTER.out.pass_vcf,
                    by: [0]
                )
        )

        ch_versions = ch_versions.mix(
            BCFTOOLS_NORM.out.versions
        )

        // ----------------------------------------------
        // Generate consensus
        // ----------------------------------------------

        BCFTOOLS_CONSENSUS(
            ch_reference
                .join(
                    ch_depth_mask,
                    by: [0]
                )
                .join(
                    BCFTOOLS_NORM.out.vcf,
                    by: [0]
                )
                .map { meta, fasta, mask, vcf, tbi ->

                    [
                        meta,
                        vcf,
                        tbi,
                        fasta,
                        mask
                    ]
                }
        )

        ch_consensus =
            BCFTOOLS_CONSENSUS.out.consensus

        ch_versions = ch_versions.mix(
            BCFTOOLS_CONSENSUS.out.versions
        )

        // ----------------------------------------------
        // Export PASS VCF
        // ----------------------------------------------

        ch_vcf = ARTIC_VCF_FILTER.out.pass_vcf
            .map { meta, vcf, tbi ->

                [
                    meta,
                    vcf
                ]
            }

    } else {

        // ==================================================
        // ORIGINAL ARTIC MINION WORKFLOW
        // ==================================================

        ARTIC_MINION(
            ch_filtered_fastqs.pass,
            ch_reference,
            ch_primer_bed,
            ch_model
        )

        ch_consensus = ARTIC_MINION.out.consensus

        ch_bam = ARTIC_MINION.out.bam

        ch_vcf = ARTIC_MINION.out.vcf

        ch_versions = ch_versions.mix(
            ARTIC_MINION.out.versions
        )
    }

    // ==================================================
    // OUTPUT CHANNELS
    // ==================================================

    emit:

    consensus = ch_consensus

    bam = ch_bam

    vcf = ch_vcf

    empty_filtered_fastqs = ch_filtered_fastqs.empty

    versions = ch_versions
}
