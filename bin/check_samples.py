#!/usr/bin/env python3
"""Check a sample sheet and write it with one row per lane."""

import re
import sys

import pandas as pd

REQUIRED = ["sample", "fastq_1"]


def check(table):
    """Return the cleaned table, or raise ValueError with every problem found."""
    missing = [column for column in REQUIRED if column not in table]
    if missing:
        raise ValueError(f"missing column: {', '.join(missing)}")

    table = table.apply(lambda column: column.str.strip())
    if "fastq_2" not in table:
        table["fastq_2"] = ""
    if "lane" not in table:
        table["lane"] = (table.groupby("sample").cumcount() + 1).astype(str)

    problems = []
    if table.empty:
        problems.append("the sheet has no samples")
    for line, row in enumerate(table.itertuples(), start=2):
        if not re.fullmatch(r"[A-Za-z0-9_-]+", row.sample):
            problems.append(f"line {line}: sample '{row.sample}' must use only letters, digits, - and _")
        if not re.fullmatch(r"[A-Za-z0-9]+", row.lane):
            problems.append(f"line {line}: lane '{row.lane}' must use only letters and digits")
        for name in [row.fastq_1] + ([row.fastq_2] if row.fastq_2 else []):
            if not name.endswith((".fastq.gz", ".fq.gz")):
                problems.append(f"line {line}: '{name}' does not end in .fastq.gz or .fq.gz")

    for sample, lane in table.loc[table.duplicated(["sample", "lane"]), ["sample", "lane"]].to_numpy():
        problems.append(f"sample {sample} has lane {lane} more than once")
    files = pd.concat([table["fastq_1"], table["fastq_2"]])
    files = files[files != ""]
    for name in files[files.duplicated()].unique():
        problems.append(f"file '{name}' is used more than once")
    paired = (table["fastq_2"] != "").groupby(table["sample"]).nunique()
    for sample in paired.index[paired > 1]:
        problems.append(f"sample {sample} mixes single-end and paired-end lanes")

    if problems:
        raise ValueError("\n".join(problems))
    return table[["sample", "lane", "fastq_1", "fastq_2"]]


if __name__ == "__main__":
    try:
        cleaned = check(pd.read_csv(sys.argv[1], dtype=str, keep_default_na=False))
    except ValueError as error:
        sys.exit(f"Sample sheet problem:\n{error}")
    cleaned.to_csv(sys.argv[2], index=False)
