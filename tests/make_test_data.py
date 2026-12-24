"""Make the small test set: yeast chromosome I, real single-end reads and simulated pairs.

Usage: python tests/make_test_data.py REFERENCE_DIR FASTQ_DIR
"""

import gzip
import random
import sys
from pathlib import Path

import pandas as pd

OUT = Path(__file__).parent / "data"
LANES = {
    ("wt_1", "1"): "ERR458493",
    ("wt_1", "2"): "ERR458494",
    ("snf2_1", "1"): "ERR458500",
}
READS_PER_LANE = 12000
K = 25


def fasta(path):
    name, parts = None, []
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                if name:
                    yield name, "".join(parts)
                name, parts = line[1:].strip(), []
            else:
                parts.append(line.strip())
    yield name, "".join(parts)


def reverse_complement(sequence):
    return sequence[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


def write(name, text):
    with open(OUT / name, "wb") as raw, gzip.GzipFile("", "wb", fileobj=raw, mtime=0) as handle:
        handle.write(text.encode())


def main():
    reference, fastq = map(Path, sys.argv[1:3])
    OUT.mkdir(exist_ok=True)
    random.seed(1)

    genome = next(s for n, s in fasta(next(reference.glob("*.dna.toplevel.fa.gz"))) if n.split()[0] == "I")
    write("genome.fa.gz", f">I\n{genome}\n")
    transcripts = {n: s for n, s in fasta(next(reference.glob("*.cdna.all.fa.gz"))) if ":R64-1-1:I:" in n}
    write("transcripts.fa.gz", "".join(f">{n}\n{s}\n" for n, s in transcripts.items()))
    with gzip.open(next(reference.glob("*.gtf.gz")), "rt") as handle:
        write("genes.gtf.gz", "".join(line for line in handle if line.startswith(("#", "I\t"))))

    # Real reads that share a k-mer with a chromosome I transcript
    kmers = set()
    for sequence in transcripts.values():
        for strand in (sequence, reverse_complement(sequence)):
            kmers.update(strand[i : i + K] for i in range(len(strand) - K + 1))
    sheet = []
    for (sample, lane), run in LANES.items():
        kept = []
        with gzip.open(fastq / f"{run}.fastq.gz", "rt") as handle:
            while len(kept) < READS_PER_LANE and (header := handle.readline()):
                record = [header, handle.readline(), handle.readline(), handle.readline()]
                if record[1][:K] in kmers or record[1].strip()[-K:] in kmers:
                    kept.append("".join(record))
        write(f"{sample}_L{lane}.fastq.gz", "".join(kept))
        sheet.append((sample, lane, f"{sample}_L{lane}.fastq.gz", ""))
        print(sample, lane, len(kept), "reads")

    # Simulated pairs with a known number of fragments per gene
    truth, pairs = {}, []
    for header, sequence in transcripts.items():
        gene = next(field[5:] for field in header.split() if field.startswith("gene:"))
        if len(sequence) < 400:
            continue
        truth[gene] = random.choice([0, 20, 50, 100, 300])
        for _ in range(truth[gene]):
            size = random.randint(180, 320)
            start = random.randint(0, len(sequence) - size)
            fragment = sequence[start : start + size]
            pairs.append((reverse_complement(fragment)[:75], fragment[:75]))
    random.shuffle(pairs)
    for mate in (0, 1):
        records = [f"@sim{i}/{mate + 1}\n{pair[mate]}\n+\n{'I' * 75}\n" for i, pair in enumerate(pairs)]
        write(f"simulated_R{mate + 1}.fastq.gz", "".join(records))
    sheet.append(("simulated", "1", "simulated_R1.fastq.gz", "simulated_R2.fastq.gz"))
    pd.Series(truth, name="fragments").rename_axis("gene_id").to_csv(OUT / "simulated_truth.tsv", sep="\t")
    pd.DataFrame(sheet, columns=["sample", "lane", "fastq_1", "fastq_2"]).to_csv(
        OUT / "samples.csv", index=False, lineterminator="\n"
    )
    print("simulated", len(pairs), "pairs")


if __name__ == "__main__":
    main()
