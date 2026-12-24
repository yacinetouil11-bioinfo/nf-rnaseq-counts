process FASTP {
    tag "${sample} lane ${lane}"
    label 'medium'
    container 'quay.io/biocontainers/fastp:1.4.0--h43da1c4_0'

    input:
    tuple val(sample), val(single_end), val(lane), path(reads, stageAs: 'input/*')

    output:
    tuple val(sample), val(single_end), val(lane), path("${sample}_L${lane}_R*.trimmed.fastq.gz"), emit: reads
    path "${sample}_L${lane}.fastp.json", emit: json

    script:
    def name = "${sample}_L${lane}"
    def files = single_end
        ? "--in1 ${name}_R1.fastq.gz --out1 ${name}_R1.trimmed.fastq.gz"
        : "--in1 ${name}_R1.fastq.gz --in2 ${name}_R2.fastq.gz --out1 ${name}_R1.trimmed.fastq.gz --out2 ${name}_R2.trimmed.fastq.gz --detect_adapter_for_pe"
    // fastp and MultiQC take the sample name from the file name
    def links = (single_end ? [reads] : reads).withIndex().collect { read, i -> "ln -s ${read} ${name}_R${i + 1}.fastq.gz" }.join('\n    ')
    """
    ${links}
    fastp ${files} --json ${name}.fastp.json --html ${name}.fastp.html --length_required 25 --thread ${task.cpus}
    """
}
