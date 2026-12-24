process CHECK_SAMPLES {
    label 'small'
    container 'quay.io/biocontainers/pandas:2.2.1'

    input:
    path sheet

    output:
    path 'samples.csv', emit: csv

    script:
    """
    check_samples.py ${sheet} samples.csv
    """
}
