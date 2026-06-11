/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { INPUT_CHECK          } from '../subworkflows/local/input_check'
include { FASTP                } from '../modules/local/fastp/fastp'
include { BOWTIE2_HOST         } from '../modules/local/bowtie2_host/bowtie2_host'
include { GENERATE_SAMPLESHEET } from '../modules/local/generate_samplesheet/generate_samplesheet'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    WORKFLOW DEFINITION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PREPROCESSING {

    main:

    def ch_versions = channel.empty()

    //
    // SUBWORKFLOW: Read in samplesheet and create channel
    //
    INPUT_CHECK()
    ch_versions = ch_versions.mix(INPUT_CHECK.out.versions)

    //
    // MODULE: QC trimming with fastp
    //
    FASTP(INPUT_CHECK.out.reads)
    ch_versions = ch_versions.mix(FASTP.out.versions)

    //
    // MODULE: Host filtering 
    //
    if (params.host_filtering) {
        BOWTIE2_HOST(FASTP.out.reads)
        final_reads = BOWTIE2_HOST.out.reads
        ch_versions = ch_versions.mix(BOWTIE2_HOST.out.versions)
    } else {
        final_reads = FASTP.out.reads
    }

    //
    // PROCESS: Generate samplesheet CSV for downstream analysis
    //
    GENERATE_SAMPLESHEET(final_reads.collect())

    emit:
    reads    = final_reads             // channel: [ val(sample_id), path(reads) ]
    fastp_json = FASTP.out.json        // channel: [ val(sample_id), path(json) ]
    fastp_html = FASTP.out.html        // channel: [ val(sample_id), path(html) ]
    samplesheet = GENERATE_SAMPLESHEET.out.samplesheet  // channel: [ path(samplesheet.csv) ]
    versions = ch_versions             // channel: [ versions.yml ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
