process MULTIQC {
    label 'small'
    container 'quay.io/biocontainers/multiqc:1.35--pyhdfd78af_2'

    input:
    path files

    output:
    path 'multiqc_report.html', emit: report

    script:
    """
    multiqc --quiet .
    """
}
