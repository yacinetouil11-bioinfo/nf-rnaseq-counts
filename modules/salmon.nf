process SALMON_INDEX {
    label 'large'
    container 'quay.io/biocontainers/salmon:2.11.0--hfa8f182_0'

    input:
    path transcripts
    path genome
    val kmer

    output:
    path 'index', emit: index

    script:
    """
    for fasta in ${transcripts} ${genome}; do gzip -cdf \$fasta; done > gentrome.fa
    gzip -cdf ${genome} | grep '^>' | cut -d ' ' -f 1 | tr -d '>' > decoys.txt
    salmon index --transcripts gentrome.fa --decoys decoys.txt --kmerLen ${kmer} --index index --threads ${task.cpus}
    rm gentrome.fa
    """
}

process SALMON_QUANT {
    tag "${sample}"
    label 'large'
    container 'quay.io/biocontainers/salmon:2.11.0--hfa8f182_0'

    input:
    tuple val(sample), val(single_end), path(reads)
    path index
    path gtf

    output:
    path "${sample}", emit: quant

    script:
    def sorted = (reads instanceof List ? reads : [reads]).sort { read -> read.name }
    def files = single_end
        ? "--unmatedReads ${sorted.join(' ')}"
        : "--mates1 ${sorted.findAll { read -> read.name.contains('_R1.') }.join(' ')} --mates2 ${sorted.findAll { read -> read.name.contains('_R2.') }.join(' ')}"
    """
    salmon quant --index ${index} --libType A ${files} --geneMap ${gtf} --ignoreTxVersion \\
        --output ${sample} --threads ${task.cpus} --no-progress
    """
}
