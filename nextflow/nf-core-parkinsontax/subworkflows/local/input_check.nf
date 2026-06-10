/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW DEFINITION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow INPUT_CHECK {

    main:

    def ch_versions = channel.empty()
    
    //
    // Create channel from input files
    //
    if (params.single_end) {
        Channel
            .fromPath([
                "${params.data_dir}/*.fastq.gz",
                "${params.data_dir}/*.fq.gz"
            ])
            .map { file -> 
                def sample_id = file.baseName.replaceAll(/\.(fastq|fq)(\.gz)?$/, '')
                tuple(sample_id, file) 
            }
            .set { raw_reads }
    } else {
        Channel // Search for paired-end files with various naming conventions: Illumina-style (_R1_001.fastq.gz), generic (_1.fastq.gz), and others
            .fromFilePairs([
                "${params.data_dir}/*_R{1,2}_001.fastq.gz",
                "${params.data_dir}/*_{1,2}.fastq.gz",
                "${params.data_dir}/*_R{1,2}.fastq.gz",
                "${params.data_dir}/*_R{1,2}_001.fq.gz",
                "${params.data_dir}/*_{1,2}.fq.gz",
                "${params.data_dir}/*_R{1,2}.fq.gz"
            ])
            .ifEmpty { error "Cannot find any read files in ${params.data_dir}!" } // Error handling if no files are found
            .set { raw_reads }
    }

    emit: // Emit channels for downstream processes
    reads    = raw_reads              // channel: [ val(sample_id), path(reads) ]
    versions = ch_versions            // channel: [ versions.yml ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
