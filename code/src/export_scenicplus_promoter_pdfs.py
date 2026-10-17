r"""Export one four-metric promoter ChIP benchmark PDF per cell line.

From the repository root, run:
    .\code\envs\.venv-umap\Scripts\python.exe .\code\src\export_scenicplus_promoter_pdfs.py

Output: code/paper_result/fig_scenicplus_promoter_{cell_line}.pdf
"""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np

from plot_scenicplus_promoter_benchmark import (
    CELL_LINES, CODE_ROOT, COLORS, METHODS, METRICS, load_scores,
)


PAPER_OUT = CODE_ROOT / "paper_result"
EXPORT_METRICS = METRICS


def export_cell_line(cell: str, scores) -> None:
    ordered = scores.loc[scores.cell_line.eq(cell)].set_index("method").reindex(METHODS)
    xs = np.arange(len(METHODS))
    fig, axes = plt.subplots(1, len(EXPORT_METRICS), figsize=(14.1, 3.25))
    for ax, (label, metric, ymax) in zip(axes, EXPORT_METRICS):
        values = ordered[metric].to_numpy(float)
        if not np.isfinite(values).all():
            raise ValueError(f"Missing {metric} for {cell}")
        ax.bar(xs, values, width=0.72,
               color=[COLORS[method] for method in METHODS],
               edgecolor="#59626c", linewidth=0.4)
        ax.set_title(label, fontsize=12, weight="bold", pad=10)
        ax.set_xlim(-0.55, len(METHODS) - 0.45)
        ax.set_ylim(0, ymax)
        ax.set_xticks([])
        ax.tick_params(axis="y", labelsize=8)
        ax.grid(axis="y", color="#e9edef", linewidth=0.6)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)

    fig.legend(
        handles=[Patch(facecolor=COLORS[method], edgecolor="#59626c",
                       linewidth=0.4, label=method) for method in METHODS],
        loc="lower center", bbox_to_anchor=(0.5, 0.045),
        ncol=len(METHODS), frameon=False, fontsize=9,
    )
    fig.subplots_adjust(left=0.055, right=0.99, top=0.89, bottom=0.29,
                        wspace=0.28)
    path = PAPER_OUT / f"fig_scenicplus_promoter_{cell.lower()}.pdf"
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    print(path)


def run() -> None:
    scores = load_scores()
    PAPER_OUT.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42})
    for cell in CELL_LINES:
        export_cell_line(cell, scores)


if __name__ == "__main__":
    run()
