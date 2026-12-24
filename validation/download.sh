#!/usr/bin/env bash
# Yeast data for the validation run: 16 FASTQ files (1.4 GB), Ensembl 116 reference, published counts
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p fastq reference published

ensembl=https://ftp.ensembl.org/pub/release-116
species=saccharomyces_cerevisiae
name=Saccharomyces_cerevisiae.R64-1-1
for file in \
    "fasta/$species/cdna/$name.cdna.all.fa.gz" \
    "fasta/$species/ncrna/$name.ncrna.fa.gz" \
    "fasta/$species/dna/$name.dna.toplevel.fa.gz" \
    "gtf/$species/$name.63.gtf.gz"; do
    curl -fL --retry 5 -C - "$ensembl/$file" -o "reference/$(basename "$file")"
done

curl -fL --retry 5 https://ndownloader.figshare.com/files/3338096 -o published/WT_raw.tsv
curl -fL --retry 5 https://ndownloader.figshare.com/files/3338105 -o published/Snf2_raw.tsv

cut -d ' ' -f 3 fastq.md5 | while read -r file; do
    run=$(basename "$file" .fastq.gz)
    curl -fL --retry 5 -C - "https://ftp.sra.ebi.ac.uk/vol1/fastq/${run:0:6}/$run/$run.fastq.gz" -o "$file"
done
md5sum -c fastq.md5
