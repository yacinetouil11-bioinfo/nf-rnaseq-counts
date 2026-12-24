#!/usr/bin/env python3
"""Combine Salmon results into gene tables and one line of quality control per sample."""

import argparse
import json
from pathlib import Path

import pandas as pd


def gene_table(folders, column):
    """Genes x samples table of one column of quant.genes.sf."""
    columns = {
        folder.name: pd.read_csv(folder / "quant.genes.sf", sep="\t", index_col="Name")[column]
        for folder in folders
    }
    return pd.DataFrame(columns).fillna(0).sort_index().rename_axis("gene_id")


def read_totals(files):
    """Reads before and after trimming, summed over the lanes of each sample."""
    rows = []
    for path in files:
        summary = json.loads(path.read_text())["summary"]
        rows.append(
            {
                "sample": path.name.removesuffix(".fastp.json").rsplit("_L", 1)[0],
                "reads": summary["before_filtering"]["total_reads"],
                "reads_after_trimming": summary["after_filtering"]["total_reads"],
            }
        )
    return pd.DataFrame(rows).groupby("sample").sum()


def mapping_info(folder):
    info = json.loads((folder / "aux_info" / "meta_info.json").read_text())
    library = json.loads((folder / "lib_format_counts.json").read_text())
    return {"mapping_rate": round(info["percent_mapped"], 2), "library_type": library["expected_format"]}


def flag(row, min_mapping_rate, min_reads):
    reasons = []
    if row["reads"] < min_reads:
        reasons.append("few reads")
    if row["mapping_rate"] < min_mapping_rate:
        reasons.append("low mapping rate")
    return ", ".join(reasons) or "ok"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=Path, required=True)
    parser.add_argument("--min-mapping-rate", type=float, required=True)
    parser.add_argument("--min-reads", type=int, required=True)
    args = parser.parse_args()

    order = pd.read_csv(args.samples, dtype=str)["sample"].unique()
    folders = [Path(sample) for sample in order]

    gene_table(folders, "NumReads").round(3).to_csv("gene_counts.tsv", sep="\t")
    gene_table(folders, "TPM").round(4).to_csv("gene_tpm.tsv", sep="\t")
    gene_table(folders, "EffectiveLength").round(2).to_csv("gene_lengths.tsv", sep="\t")

    quality = read_totals(Path().glob("*.fastp.json")).loc[order]
    quality = quality.join(pd.DataFrame({f.name: mapping_info(f) for f in folders}).T)
    quality["status"] = quality.apply(flag, axis=1, args=(args.min_mapping_rate, args.min_reads))
    quality.to_csv("sample_qc.tsv", sep="\t")


if __name__ == "__main__":
    main()
