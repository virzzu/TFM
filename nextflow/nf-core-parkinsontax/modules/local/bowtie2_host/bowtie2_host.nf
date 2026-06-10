process BOWTIE2_HOST {
    tag "$sample_id"
    cpus params.cpus
    scratch true
    memory "24G"
    publishDir "${params.outdir}/host_filtered", mode: 'link'

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path("${sample_id}_hostclean_R*.fastq.gz"), emit: reads
    tuple val(sample_id), path("log/${sample_id}_hostclean.log"), emit: log

    script:
    def log_out = "log/${sample_id}_hostclean.log"

    if (params.single_end) {
        """
        mkdir -p "log"

        bowtie2 -mm \
            -x ${params.host_index}/human \
            -U ${reads[0]} \
            --un-gz ${sample_id}_hostclean_R1.fastq.gz \
            -p ${task.cpus} \
            -S /dev/null \
            2> $log_out
        """
    } else {
        """
        mkdir -p "log"

        bowtie2 -mm \
            -x ${params.host_index}/human \
            -1 ${reads[0]} -2 ${reads[1]} \
            --un-conc-gz ${sample_id}_hostclean_R%.fastq.gz \
            -p ${task.cpus} \
            -S /dev/null \
            2> $log_out
        """
    }
}
