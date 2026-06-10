process FASTP {
    tag "$sample_id"
    cpus 6
    publishDir "${params.outdir}/qc_trimmed", mode: 'link'

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path("${sample_id}_filtered_R*.fastq.gz"), emit: reads
    tuple val(sample_id), path("${sample_id}_fastp.json"), emit: json
    tuple val(sample_id), path("${sample_id}.html"), emit: html

    script:
    def quality_threshold = params.quality_threshold ?: 20
    def min_length = params.min_length ?: 50
    
    if (params.single_end) {
        """
        fastp \
            -i ${reads[0]} \
            -o ${sample_id}_filtered_R1.fastq.gz \
            --json ${sample_id}_fastp.json \
            --html ${sample_id}.html \
            --cut_front \
            -l ${min_length} \
            -3 \
            -M ${quality_threshold} \
            -r \
            -w ${task.cpus}
        """
    } else {
        """
        fastp \
            -i ${reads[0]} \
            -I ${reads[1]} \
            -o ${sample_id}_filtered_R1.fastq.gz \
            -O ${sample_id}_filtered_R2.fastq.gz \
            --json ${sample_id}_fastp.json \
            --html ${sample_id}.html \
            --cut_front \
            -l ${min_length} \
            -3 \
            -M ${quality_threshold} \
            -r \
            -w ${task.cpus}
        """
    }
}