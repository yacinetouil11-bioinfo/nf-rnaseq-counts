process FASTQC {
    tag "${sample} lane ${lane}"
    label 'small'
    container 'quay.io/biocontainers/fastqc:0.13.0--hdfd78af_0'

    input:
    tuple val(sample), val(single_end), val(lane), path(reads, stageAs: 'input/*')

    output:
    path '*_fastqc.zip', emit: zip

    script:
    def files = reads instanceof List ? reads : [reads]
    def links = files.withIndex().collect { read, i -> "ln -s ${read} ${sample}_L${lane}_R${i + 1}.fastq.gz" }.join('\n    ')
    """
    ${links}
    fastqc --quiet --threads ${task.cpus} *.fastq.gz
    """
}
