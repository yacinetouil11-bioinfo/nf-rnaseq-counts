# RNA-seq reads to gene counts

A Nextflow pipeline that takes FASTQ files and returns gene count tables, a quality report, and one line of quality control per sample. It was checked against published counts from a yeast knockout experiment.

![Pipeline against published counts](validation/comparison.png)

## Steps

1. Check the sample sheet and report every problem at once
2. FastQC on the raw reads
3. Trim adapters and low-quality ends with fastp
4. Quantify with Salmon, with the genome as decoy; lanes of one sample are combined here
5. Merge samples into gene tables and flag samples with few reads or a low mapping rate
6. Collect all reports with MultiQC

Single-end and paired-end samples can be in the same run. The library type is detected for each sample.

## Usage

Nextflow 26.04 or later, with Docker, Apptainer or conda.

```bash
nextflow run yacinetouil11-bioinfo/nf-rnaseq-counts -profile docker \
    --input samples.csv \
    --transcripts cdna.fa.gz,ncrna.fa.gz \
    --genome genome.fa.gz \
    --gtf genes.gtf.gz
```

Try it first with the small test set in this repository: `nextflow run yacinetouil11-bioinfo/nf-rnaseq-counts -profile test,docker`

### Sample sheet

```csv
sample,lane,fastq_1,fastq_2
control_1,1,control_1_L1_R1.fastq.gz,control_1_L1_R2.fastq.gz
control_1,2,control_1_L2_R1.fastq.gz,control_1_L2_R2.fastq.gz
treated_1,1,treated_1_R1.fastq.gz,treated_1_R2.fastq.gz
```

Leave `fastq_2` empty for single-end reads. Paths can be relative to the sheet.

### Options

| Option | Default | |
|---|---|---|
| `--outdir` | `results` | Output folder |
| `--kmer` | 31 | Salmon k-mer length. Use a smaller odd number, such as 23, for reads under 75 bases |
| `--min_reads` | 1000000 | Samples with fewer reads are flagged |
| `--min_mapping_rate` | 60 | Samples below this percentage are flagged |

### Output

| File | Content |
|---|---|
| `counts/gene_counts.tsv` | Estimated reads per gene and sample |
| `counts/gene_tpm.tsv` | Transcripts per million |
| `counts/gene_lengths.tsv` | Effective gene lengths, for use as offsets in DESeq2 or edgeR |
| `counts/sample_qc.tsv` | Reads, reads after trimming, mapping rate, library type, status |
| `salmon/` | Full Salmon output, which can be read by tximport |
| `multiqc/multiqc_report.html` | Quality report |

## Validation

The yeast experiment of Gierliński et al. compares wild-type cells with cells in which the SNF2 gene was deleted. The pipeline was run on 4 samples of each type, with two sequencing lanes per sample, and compared with the counts published by the authors.

- For the 4,872 expressed genes that do not share reads with another gene, expression agrees with a correlation of 0.99 in every sample.
- Each of the 8 samples matches its own published replicate better than any of the other 95.
- Changes after the deletion agree with a correlation of 0.99 for these genes, and 0.94 when all expressed genes are included.
- SNF2 falls from about 160 counts per million to below 2.
- 407 genes differ more than two-fold from the published counts. 94% of them overlap another gene or share reads with a similar one, against 11% of the other genes. The authors used htseq-count, which leaves such reads out, while Salmon divides them between the genes.

The automatic tests also use simulated reads with a known number per gene. The pipeline returns the exact number for 83 of 85 genes, and is within 2 reads for the other two.

The run takes about two minutes on a 16-core laptop. To repeat it (1.4 GB of downloads):

```bash
bash validation/download.sh
cd validation
ref=reference/Saccharomyces_cerevisiae.R64-1-1
nextflow run .. -profile docker --input samples.csv --kmer 23 \
    --transcripts $ref.cdna.all.fa.gz,$ref.ncrna.fa.gz \
    --genome $ref.dna.toplevel.fa.gz --gtf $ref.63.gtf.gz
python compare.py    # needs pandas and matplotlib
```

## Limitations

- Reads are assigned to known transcripts. New genes, splice junctions and variants are not reported, and there are no BAM files.
- Counts for genes that share most of their sequence are estimates.
- Validated on single-end yeast data. Paired-end reads are tested only with simulated data.
- For large studies or many options, [nf-core/rnaseq](https://nf-co.re/rnaseq) is the better choice.

## References

- Gierliński M et al. 2015, *Bioinformatics*, PMID [26206307](https://pubmed.ncbi.nlm.nih.gov/26206307/) (data: ENA PRJEB5348, counts: figshare 1425502 and 1425503)
- Patro R et al. 2017, *Nat Methods*, PMID [28263959](https://pubmed.ncbi.nlm.nih.gov/28263959/) (Salmon)

Code: MIT licence.
