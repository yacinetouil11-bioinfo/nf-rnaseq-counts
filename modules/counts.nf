process MERGE_COUNTS {
    label 'small'
    container 'quay.io/biocontainers/pandas:2.2.1'

    input:
    path quants
    path fastp
    path samples
    val min_mapping_rate
    val min_reads

    output:
    path '*.tsv', emit: tables

    script:
    """
    merge_counts.py --samples ${samples} --min-mapping-rate ${min_mapping_rate} --min-reads ${min_reads}
    """
}
