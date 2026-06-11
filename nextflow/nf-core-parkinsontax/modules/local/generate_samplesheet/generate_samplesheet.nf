/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PROCESS DEFINITION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process GENERATE_SAMPLESHEET {
    tag "samplesheet"
    publishDir "${params.outdir}/pipeline_info", mode: 'copy'

    input:
    tuple val(sample_id), path(reads)

    output:
    path("samplesheet.csv"), emit: samplesheet

    script:
    def read_list = reads instanceof List ? reads : [reads]
    def fastq_1 = read_list[0]
    def fastq_2 = read_list.size() > 1 ? read_list[1] : ""
    
    """
    echo "sample,fastq_1,fastq_2" > samplesheet.csv
    if [ -z "$fastq_2" ]; then
        echo "${sample_id},${fastq_1}," >> samplesheet.csv
    else
        echo "${sample_id},${fastq_1},${fastq_2}" >> samplesheet.csv
    fi
    
    cat samplesheet.csv
    """
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
