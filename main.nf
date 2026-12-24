#!/usr/bin/env nextflow

include { CHECK_SAMPLES } from './modules/samples'
include { FASTQC        } from './modules/fastqc'
include { FASTP         } from './modules/fastp'
include { SALMON_INDEX  } from './modules/salmon'
include { SALMON_QUANT  } from './modules/salmon'
include { MERGE_COUNTS  } from './modules/counts'
include { MULTIQC       } from './modules/multiqc'

params {
    // CSV with columns sample, lane, fastq_1, fastq_2 (fastq_2 is empty for single-end reads)
    input: Path

    // One or more transcript FASTA files, separated by commas
    transcripts: String

    // Genome FASTA, used as decoy
    genome: Path

    // Annotation with gene_id and transcript_id
    gtf: Path

    outdir: String = 'results'

    // Shorter k-mers are better for reads under 75 bases
    kmer: Integer = 31

    // Samples below these values are flagged in sample_qc.tsv
    min_mapping_rate: Float = 60.0
    min_reads: Integer = 1000000
}

workflow {
    main:
    CHECK_SAMPLES(params.input)

    // One element per lane: [sample, single_end, lane, reads]
    lanes = CHECK_SAMPLES.out.csv
        .splitCsv(header: true)
        .map { row ->
            def reads = [row.fastq_1, row.fastq_2].findAll { name -> name }.collect { name -> resolve(name) }
            tuple(row.sample, reads.size() == 1, row.lane, reads)
        }

    FASTQC(lanes)
    FASTP(lanes)

    transcripts = channel.fromList(params.transcripts.tokenize(',')).map { name -> file(name, checkIfExists: true) }.collect()
    SALMON_INDEX(transcripts, params.genome, params.kmer)

    // Lanes of the same sample are quantified together
    samples = FASTP.out.reads
        .groupTuple(by: [0, 1])
        .map { sample, single_end, _lane, reads -> tuple(sample, single_end, reads.flatten()) }
    SALMON_QUANT(samples, SALMON_INDEX.out.index, params.gtf)

    MERGE_COUNTS(
        SALMON_QUANT.out.quant.collect(),
        FASTP.out.json.collect(),
        CHECK_SAMPLES.out.csv,
        params.min_mapping_rate,
        params.min_reads,
    )

    MULTIQC(
        FASTQC.out.zip
            .mix(FASTP.out.json, SALMON_QUANT.out.quant)
            .collect()
    )

    publish:
    tables = MERGE_COUNTS.out.tables
    salmon = SALMON_QUANT.out.quant
    report = MULTIQC.out.report
}

output {
    tables {
        path 'counts'
    }
    salmon {
        path 'salmon'
    }
    report {
        path 'multiqc'
    }
}

// Paths in the sample sheet can be relative to the sheet
def resolve(name) {
    def absolute = name.startsWith('/') || name.contains('://')
    return file(absolute ? name : "${file(params.input).parent}/${name}", checkIfExists: true)
}
