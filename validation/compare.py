"""Compare pipeline counts with the published counts of the same yeast samples.

The published counts leave out reads that fit more than one gene, while Salmon shares them
between the genes. Genes that overlap or share many reads are therefore reported separately.
"""

import gzip
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).parent
SNF2 = "YOR290C"
BLUE, ORANGE, GREY, INK = "#257de0", "#f47230", "#c4c4c4", "#191919"


def published(name, prefix):
    table = pd.read_csv(HERE / "published" / name, sep="\t", header=None, index_col=0)
    table.index = table.index.str.upper()
    return table.set_axis([f"{prefix}_{i}" for i in range(1, 49)], axis=1)


def cpm(counts):
    return counts / counts.sum() * 1e6


def fold_change(counts):
    means = cpm(counts).T.groupby(lambda s: s.split("_")[0]).mean().T
    return np.log2(means["snf2"] + 1) - np.log2(means["wt"] + 1)


def overlap(gtf):
    """Share of each gene covered by the neighbour that overlaps it most, on either strand."""
    rows = []
    with gzip.open(gtf, "rt") as handle:
        for line in handle:
            fields = line.split("\t")
            if len(fields) == 9 and fields[2] == "gene":
                gene = re.search(r'gene_id "([^"]+)"', fields[8])[1]
                rows.append((gene, fields[0], int(fields[3]), int(fields[4])))
    genes = pd.DataFrame(rows, columns=["gene", "chromosome", "start", "end"]).set_index("gene")
    share = {}
    for _, group in genes.groupby("chromosome"):
        for gene, start, end in zip(group.index, group["start"], group["end"], strict=True):
            others = group.drop(gene)
            shared = np.minimum(others["end"], end) - np.maximum(others["start"], start) + 1
            share[gene] = max(0, shared.max()) / (end - start + 1) if len(others) else 0
    return pd.Series(share)


def ambiguous(folders):
    """Share of the reads of each gene that also fit another transcript."""
    total = 0
    for folder in folders:
        table = pd.read_csv(folder / "aux_info" / "ambig_info.tsv", sep="\t")
        names = pd.read_csv(folder / "quant.sf", sep="\t")["Name"]
        total = total + table.groupby(names.str.replace(r"_[^_]*RNA$", "", regex=True)).sum()
    return total["AmbigCount"] / total.sum(axis=1)


ours = pd.read_csv(HERE / "results" / "counts" / "gene_counts.tsv", sep="\t", index_col=0)
theirs = published("WT_raw.tsv", "wt").join(published("Snf2_raw.tsv", "snf2"))
genes = ours.index.intersection(theirs.index)
ours, theirs = ours.loc[genes], theirs.loc[genes]
same = theirs[ours.columns]
log_ours, log_theirs = np.log2(cpm(ours) + 1), np.log2(cpm(theirs) + 1)

expressed = (cpm(ours).mean(axis=1) >= 5) | (cpm(same).mean(axis=1) >= 5)
shares_reads = overlap(next((HERE / "reference").glob("*.gtf.gz"))).reindex(genes).fillna(0) > 0.1
shares_reads |= ambiguous((HERE / "results" / "salmon").iterdir()).reindex(genes).fillna(0) > 0.1
clear = expressed & ~shares_reads
differs = (log_ours - log_theirs[ours.columns]).mean(axis=1).abs() > 1

# Each sample against all 96 published samples: the best match should be itself
rows = []
for sample in ours:
    correlation = log_theirs[clear].corrwith(log_ours.loc[clear, sample])
    everything = log_theirs.loc[expressed, sample].corr(log_ours.loc[expressed, sample])
    rows.append((sample, everything, correlation[sample], correlation.idxmax()))
samples = pd.DataFrame(rows, columns=["sample", "all_genes", "clear_genes", "best_match"]).set_index("sample")
samples["snf2_cpm"] = cpm(ours).loc[SNF2]
samples.round(4).to_csv(HERE / "samples.tsv", sep="\t")

changes = pd.DataFrame({"pipeline": fold_change(ours), "published": fold_change(same)})
summary = pd.Series(
    {
        "genes_expressed": expressed.sum(),
        "genes_clear": clear.sum(),
        "genes_twofold_different": (expressed & differs).sum(),
        "of_these_sharing_reads": shares_reads[expressed & differs].mean(),
        "others_sharing_reads": shares_reads[expressed & ~differs].mean(),
        "samples_matching_themselves": (samples["best_match"] == samples.index).sum(),
        "fold_change_correlation_all": changes[expressed].corr().iloc[0, 1],
        "fold_change_correlation_clear": changes[clear].corr().iloc[0, 1],
    }
)
summary.round(4).rename_axis("measure").rename("value").to_csv(HERE / "summary.tsv", sep="\t")
print(samples, summary, sep="\n\n")

plt.rcParams.update(
    {
        "font.family": ["Arial", "DejaVu Sans"],
        "font.size": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": GREY,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "legend.frameon": False,
    }
)
fig, axes = plt.subplots(1, 3, figsize=(11.5, 4), width_ratios=[1, 1, 0.8])
views = [
    (axes[0], log_theirs["wt_1"], log_ours["wt_1"], "Expression in sample wt_1", "log2(CPM + 1)"),
    (axes[1], changes["published"], changes["pipeline"], "Change after SNF2 deletion", "log2 fold change"),
]
for ax, x, y, title, unit in views:
    low, high = min(x[expressed].min(), y[expressed].min()), max(x[expressed].max(), y[expressed].max())
    ax.plot([low, high], [low, high], color=GREY, linewidth=1, zorder=0)
    for group, colour, label in [
        (expressed & shares_reads, ORANGE, "Shares reads with another gene"),
        (clear, BLUE, "Other genes"),
    ]:
        ax.scatter(x[group], y[group], s=7, alpha=0.5, color=colour, linewidth=0, label=label)
    ax.set(title=title, xlabel=f"Published, {unit}", ylabel=f"Pipeline, {unit}")
legend = axes[0].legend(loc="lower right", markerscale=2.5, handletextpad=0.2, fontsize=8.5)
for handle in legend.legend_handles:
    handle.set_alpha(1)
axes[1].annotate(
    "SNF2", changes.loc[SNF2, ["published", "pipeline"]], xytext=(7, -3), textcoords="offset points"
)

for x, group in enumerate(["wt", "snf2"]):
    values = samples.loc[samples.index.str.startswith(f"{group}_"), "snf2_cpm"]
    axes[2].scatter(x + np.linspace(-0.12, 0.12, len(values)), values, s=45, color=BLUE, edgecolor="white")
axes[2].set_xticks([0, 1], ["Wild type", "SNF2 deleted"])
axes[2].set(title="SNF2 gene", ylabel="Counts per million", xlim=(-0.6, 1.6), ylim=(-5, 200))
fig.tight_layout(w_pad=2)
fig.savefig(HERE / "comparison.png", dpi=200)
