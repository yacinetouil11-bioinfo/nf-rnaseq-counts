import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))

from check_samples import check
from merge_counts import flag, gene_table


def sheet(*rows, columns=("sample", "lane", "fastq_1", "fastq_2")):
    return pd.DataFrame(rows, columns=list(columns), dtype=str)


def test_valid_sheet_is_unchanged():
    table = sheet(("a", "1", "a1.fastq.gz", ""), ("a", "2", "a2.fastq.gz", ""))
    pd.testing.assert_frame_equal(check(table), table)


def test_lane_and_second_file_are_optional():
    table = check(sheet(("a", "x.fq.gz"), ("a", "y.fq.gz"), columns=("sample", "fastq_1")))
    assert table["lane"].tolist() == ["1", "2"]
    assert table["fastq_2"].tolist() == ["", ""]


@pytest.mark.parametrize(
    ("rows", "message"),
    [
        ([("a b", "1", "a.fastq.gz", "")], "sample 'a b'"),
        ([("a", "1", "a.fastq", "")], "does not end in"),
        ([("a", "1", "a.fastq.gz", ""), ("a", "1", "b.fastq.gz", "")], "more than once"),
        ([("a", "1", "a.fastq.gz", ""), ("b", "1", "a.fastq.gz", "")], "used more than once"),
        ([("a", "1", "a.fastq.gz", ""), ("a", "2", "b.fastq.gz", "c.fastq.gz")], "mixes single-end"),
        ([], "no samples"),
    ],
)
def test_problems_are_reported(rows, message):
    with pytest.raises(ValueError, match=message):
        check(sheet(*rows))


def test_all_problems_are_reported_together():
    with pytest.raises(ValueError) as error:
        check(sheet(("a b", "1", "a.fastq", "")))
    assert len(str(error.value).splitlines()) == 2


def test_missing_column():
    with pytest.raises(ValueError, match="fastq_1"):
        check(pd.DataFrame({"sample": ["a"]}))


def test_gene_table_fills_missing_genes(tmp_path):
    for sample, genes in {"s1": {"g1": 5, "g2": 1}, "s2": {"g1": 7}}.items():
        folder = tmp_path / sample
        folder.mkdir()
        pd.Series(genes, name="NumReads").rename_axis("Name").to_csv(folder / "quant.genes.sf", sep="\t")
    table = gene_table([tmp_path / "s2", tmp_path / "s1"], "NumReads")
    assert table.columns.tolist() == ["s2", "s1"]
    assert table.loc["g2"].tolist() == [0, 1]


def test_flag():
    assert flag({"reads": 2e6, "mapping_rate": 90}, 60, 1e6) == "ok"
    assert flag({"reads": 10, "mapping_rate": 5}, 60, 1e6) == "few reads, low mapping rate"


def test_readme_quotes_the_validation():
    root = Path(__file__).resolve().parents[1]
    readme = (root / "README.md").read_text(encoding="utf-8")
    value = pd.read_csv(root / "validation" / "summary.tsv", sep="\t", index_col=0)["value"]
    samples = pd.read_csv(root / "validation" / "samples.tsv", sep="\t", index_col=0)
    expected = [
        f"the {value['genes_clear']:,.0f} expressed genes",
        f"{value['genes_twofold_different']:.0f} genes differ",
        f"{value['of_these_sharing_reads']:.0%} of them",
        f"against {value['others_sharing_reads']:.0%}",
        f"correlation of {value['fold_change_correlation_clear']:.2f} for these genes",
        f"and {value['fold_change_correlation_all']:.2f} when all",
    ]
    assert [text for text in expected if text not in readme] == []
    assert (samples["clear_genes"].round(2) == 0.99).all()
    assert value["samples_matching_themselves"] == 8
