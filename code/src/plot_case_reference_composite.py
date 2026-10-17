"""Plot fixed TF target-set activity and expression profiles from case audits."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT = Path("result/independent_case_full_candidates_2026-10-08/reference_inspired_programs")
ROWS = [
    ("mouse", "NFIA", ["mHSC-E", "mHSC-GM", "mHSC-L"],
     "E representative: 37 candidate targets; no erythroid GO term at FDR<0.05"),
    ("mouse", "IRF8", ["mHSC-E", "mHSC-GM", "mHSC-L"],
     "GM hub: 64 candidate targets; no FDR-significant GO/KEGG"),
    ("mouse", "E2F8", ["mHSC-E", "mHSC-GM", "mHSC-L"],
     "L candidate: 23 targets; cell cycle process, 18/22 mapped, q=1.80e-12"),
    ("human", "EOMES", ["0 h", "12 h", "24 h", "36 h", "72 h", "96 h"],
     "0-24 h hub: 27 targets; no endoderm-related GO term at FDR<0.05"),
]


def render(rows: list[tuple], stem: str) -> None:
    plt.rcParams.update({"font.size": 8, "pdf.fonttype": 42,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(len(rows), 2, figsize=(7.2, 2.8 * len(rows) + .5),
                             squeeze=False, layout="constrained",
                             gridspec_kw={"width_ratios": [1.0, 1.12], "hspace": .18})
    for row_index, (study, tf, order, subtitle) in enumerate(rows):
        cells = pd.read_csv(ROOT / f"{study}_{tf}_heldout_cells.csv")
        profile = pd.read_csv(ROOT / f"{study}_{tf}_gene_profiles.csv")
        ax, bx = axes[row_index]
        values = [cells.loc[cells.group == group, "program_score"].to_numpy()
                  for group in order]
        bp = ax.boxplot(values, tick_labels=order, showfliers=False,
                        patch_artist=True, widths=.65,
                        medianprops={"color": "#253b49", "linewidth": 1.3})
        for patch in bp["boxes"]:
            patch.set(facecolor="#b9d2de", edgecolor="#5a8798", alpha=.9)
        ax.axhline(0, color="#89959a", linestyle="--", linewidth=.7)
        ax.set_ylabel("Mean target z score")
        ax.set_title(f"{chr(97 + row_index*2)}  {tf} target-set score", loc="left", fontweight="bold")
        ax.tick_params(axis="x", rotation=25)
        ax.grid(axis="y", alpha=.2)
        ax.text(.01, -.27, subtitle, transform=ax.transAxes, fontsize=7,
                color="#485c66", va="top")

        examples = profile.gene.drop_duplicates().tolist()
        matrix = profile.pivot(index="gene", columns="group", values="mean_log1p").loc[examples, order]
        shown = matrix.sub(matrix.mean(axis=1), axis=0).div(
            matrix.std(axis=1, ddof=0).replace(0, np.nan), axis=0).fillna(0)
        im = bx.imshow(shown, cmap="RdBu_r", vmin=-1.7, vmax=1.7, aspect="auto")
        bx.set_yticks(range(len(examples)), examples)
        bx.set_xticks(range(len(order)), order, rotation=25, ha="right")
        bx.set_title(f"{chr(98 + row_index*2)}  Mean expression", loc="left", fontweight="bold")
        for i in range(len(examples)):
            for j in range(len(order)):
                bx.text(j, i, f"{matrix.iloc[i,j]:.2f}", ha="center", va="center",
                        color="white" if abs(shown.iloc[i,j]) > 1 else "#243640", fontsize=7.1)
        if not np.isfinite(shown.to_numpy()).all():
            raise ValueError("Non-finite profile")
    colorbar = fig.colorbar(im, ax=axes[:, 1], shrink=.45, pad=.01)
    colorbar.set_label("Gene-wise z of mean log1p expression")
    fig.savefig(ROOT / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(ROOT / f"{stem}.png", dpi=210, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    render(ROWS[:3], "mouse_case_programs")
    render(ROWS[3:], "human_case_programs")


if __name__ == "__main__":
    main()
