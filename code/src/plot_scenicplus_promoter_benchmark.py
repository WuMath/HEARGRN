"""Plot the three promoter ChIP benchmarks with one HEARGRN variant.

Reads the frozen six-cell-line score table. No methods are refit or rescored.
Run from any directory with the repository's plotting Python environment.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd


CODE_ROOT = Path(__file__).resolve().parents[1]
SOURCE = CODE_ROOT / "result/scenicplus_six_cell_lines/all_metrics.csv"
OUT = CODE_ROOT / "result/scenicplus_six_cell_lines/figures"
STEM = "chip_promoter_gm12878_hepg2_k562"
REFERENCE = "chip_promoter_positive"
CELL_LINES = ("GM12878", "HepG2", "K562")
METHODS = (
    "HEARGRN", "GENIE3", "GRNBoost2", "Pando", "FigR", "CellOracle",
)
SOURCE_METHODS = (
    "AbductGRN+MultiomeRescue", "GENIE3", "GRNBoost2", "Pando", "FigR", "CellOracle",
)
METRICS = (
    ("Precision", "precision_at_k", 1.0),
    ("Recall", "recall_at_k", 0.26),
    (r"$F_1$", "f1_at_k", 0.42),
    (r"$F_{0.1}$", "f01_at_k", 1.0),
)
# Match the baseline colors in plot_final_five_benchmarks.py.
COLORS = {
    "HEARGRN": "#bc5c72",
    "GENIE3": "#698eaf",
    "GRNBoost2": "#69a897",
    "Pando": "#dda55e",
    "FigR": "#a589b3",
    "CellOracle": "#8da45f",
}


def load_scores() -> pd.DataFrame:
    scores = pd.read_csv(SOURCE)
    scores = scores.loc[
        scores.reference.eq(REFERENCE) & scores.cell_line.isin(CELL_LINES)
        & scores.method.isin(SOURCE_METHODS)
    ].copy()
    scores.insert(scores.columns.get_loc("method"), "source_method", scores.method)
    scores.loc[scores.method.eq("AbductGRN+MultiomeRescue"), "method"] = "HEARGRN"
    expected = pd.MultiIndex.from_product(
        [CELL_LINES, METHODS], names=["cell_line", "method"]
    )
    actual = pd.MultiIndex.from_frame(scores[["cell_line", "method"]])
    if len(scores) != len(expected) or actual.has_duplicates or set(actual) != set(expected):
        raise ValueError("Expected exactly six methods for each selected cell line")
    if scores[[key for _, key, _ in METRICS]].isna().any().any():
        raise ValueError("A plotted metric is missing")
    for cell in CELL_LINES:
        group = scores.loc[scores.cell_line.eq(cell)]
        if group[["pairs", "top_k"]].nunique().max() != 1:
            raise ValueError(f"Inconsistent evaluation size within {cell}")
    return scores


def main() -> None:
    scores = load_scores()
    OUT.mkdir(parents=True, exist_ok=True)
    scores.to_csv(OUT / f"{STEM}_scores.csv", index=False)

    plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42})
    fig, axes = plt.subplots(3, 4, figsize=(14.1, 8.0))
    xs = np.arange(len(METHODS))
    for row, cell in enumerate(CELL_LINES):
        group = scores.loc[scores.cell_line.eq(cell)].set_index("method").reindex(METHODS)
        for col, (label, metric, ymax) in enumerate(METRICS):
            ax = axes[row, col]
            vals = group[metric].to_numpy(float)
            ax.bar(
                xs, vals, width=0.72,
                color=[COLORS[method] for method in METHODS],
                edgecolor="#59626c", linewidth=0.4,
            )
            ax.set_xlim(-0.55, len(METHODS) - 0.45)
            ax.set_ylim(0, ymax)
            ax.set_xticks([])
            ax.tick_params(axis="y", labelsize=8)
            ax.grid(axis="y", color="#e9edef", linewidth=0.6)
            ax.set_axisbelow(True)
            ax.spines[["top", "right"]].set_visible(False)
            if row == 0:
                ax.set_title(label, fontsize=12, weight="bold", pad=10)
            if col == 0:
                ax.set_ylabel(cell, fontsize=11, weight="bold", labelpad=10)

    fig.suptitle("Promoter ChIP benchmark: top 20% predicted edges",
                 fontsize=15, weight="bold", y=0.99)
    fig.legend(
        handles=[Patch(facecolor=COLORS[m], edgecolor="#59626c", linewidth=0.4,
                       label=m) for m in METHODS],
        loc="lower center", bbox_to_anchor=(0.5, 0.015), ncol=6,
        frameon=False, fontsize=9,
    )
    fig.subplots_adjust(left=0.075, right=0.99, top=0.91, bottom=0.18,
                        wspace=0.27, hspace=0.34)
    fig.savefig(OUT / f"{STEM}.pdf", bbox_inches="tight")
    fig.savefig(OUT / f"{STEM}.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(OUT / f"{STEM}.png")
    print(OUT / f"{STEM}.pdf")


if __name__ == "__main__":
    main()
