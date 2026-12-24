"""Checks on the output of `nextflow run . -profile test,docker`."""

from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"

if not (RESULTS / "counts").exists():
    pytest.skip("run the pipeline with -profile test first", allow_module_level=True)


def read(name):
    return pd.read_csv(RESULTS / "counts" / name, sep="\t", index_col=0)


def test_samples_are_in_sheet_order():
    assert read("gene_counts.tsv").columns.tolist() == ["wt_1", "snf2_1", "simulated"]


def test_lanes_are_combined():
    assert read("sample_qc.tsv")["reads"].to_dict() == {
        "wt_1": 24000,
        "snf2_1": 12000,
        "simulated": 2 * fragments(),
    }


def fragments():
    return truth().sum()


def truth():
    return pd.read_csv(ROOT / "tests" / "data" / "simulated_truth.tsv", sep="\t", index_col=0)["fragments"]


def test_simulated_counts_match_the_truth():
    expected = truth()
    counts = read("gene_counts.tsv")["simulated"].reindex(expected.index)
    assert counts.sum() == pytest.approx(expected.sum(), rel=0.02)
    assert (counts - expected).abs().max() < 2
    assert ((counts - expected).abs() < 0.5).sum() == 83


def test_library_types():
    types = read("sample_qc.tsv")["library_type"]
    assert types["wt_1"] == "U"
    assert types["simulated"] == "ISR"


def test_all_samples_pass():
    assert (read("sample_qc.tsv")["status"] == "ok").all()


def test_report_exists():
    assert (RESULTS / "multiqc" / "multiqc_report.html").stat().st_size > 10000
