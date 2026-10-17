"""Publication-oriented descriptive BMMC context-specific GRN figures."""

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


ROOT = Path("result/bmmc_differential_case")
TYPES = ("CD4+ T activated", "CD4+ T naive", "CD14+ Mono", "Naive CD20+ B")
SHORT = ("Activated CD4 T", "Naive CD4 T", "CD14 monocyte", "Naive B")
TF_ORDER = ("BACH2", "BCL11B", "JUN", "FOS", "IKZF1", "RUNX1", "LEF1", "MEF2C", "EBF1", "PAX5", "SPI1", "CEBPA")


def load():
    with (ROOT / "differential_edges.csv").open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    return rows, {(r["cell_type"], r["regulator"], r["target"]): r for r in rows}


def main():
    rows, by_key = load()
    eligible = [r for r in rows if r["state"] == "Supported" and
                float(r["score"]) >= 0.02 and float(r["specificity_margin"]) >= 0.01 and
                r["heldout_direction_agreement"] == "1" and
                np.isfinite(float(r["heldout_mean_absolute_rho"])) and
                float(r["heldout_mean_absolute_rho"]) >= 0.1]
    eligible.sort(key=lambda r: -float(r["specificity_margin"]))
    with (ROOT / "exploratory_specific_edges.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(eligible)
    print("Exploratory specific edges", len(eligible))
    for row in eligible[:15]:
        print(row["cell_type"], row["regulator"], row["target"], row["score"],
              row["heldout_donor1_rho"], row["heldout_donor2_rho"])

    # A compact display panel uses the highest scoring distinct TF-target rows.
    shown = eligible[:20]
    for row in sorted(rows, key=lambda r:-float(r["specificity_margin"])):
        if len(shown) >= 24:
            break
        if row["state"] == "Supported" and float(row["score"]) >= .02 and \
                (row["regulator"], row["target"]) not in {(r["regulator"], r["target"]) for r in shown}:
            shown.append(row)
    shown.sort(key=lambda r:(TYPES.index(r["cell_type"]), -float(r["specificity_margin"])))

    fig = plt.figure(figsize=(12.7, max(7, 0.34 * len(shown) + 2.7)), constrained_layout=True)
    grid = fig.add_gridspec(1, 2, width_ratios=[0.95, 1.8])
    ax0 = fig.add_subplot(grid[0, 0])
    ax1 = fig.add_subplot(grid[0, 1])
    target_count = np.zeros((len(TF_ORDER), len(TYPES)))
    specificity = np.zeros_like(target_count)
    for i, tf in enumerate(TF_ORDER):
        for j, group in enumerate(TYPES):
            subset = [r for r in rows if r["regulator"] == tf and r["cell_type"] == group]
            target_count[i,j] = sum(r["state"] == "Supported" for r in subset)
            specificity[i,j] = sum(r["state"] == "Supported" and float(r["specificity_margin"]) >= .01 for r in subset)
    ii, jj = np.indices(target_count.shape)
    points = ax0.scatter(jj.ravel(), ii.ravel(), s=20+18*target_count.ravel(),
                         c=specificity.ravel(), cmap="plasma", vmin=0, vmax=max(1, specificity.max()),
                         edgecolors="white", linewidths=.45)
    ax0.set_xticks(range(4), SHORT, rotation=30, ha="right")
    ax0.set_yticks(range(len(TF_ORDER)), TF_ORDER)
    ax0.invert_yaxis()
    ax0.set_xlim(-.6, 3.6)
    ax0.grid(alpha=.15)
    ax0.set_title("a  TF target counts by cell type", loc="left", fontweight="bold")
    ax0.set_xlabel("Point area: supported targets")
    cb0 = fig.colorbar(points, ax=ax0, shrink=.55, pad=.04)
    cb0.set_label("Edges with score margin ≥ 0.01")

    score = np.array([[float(by_key[group, r["regulator"], r["target"]]["score"])
                       for group in TYPES] for r in shown])
    candidate = np.array([[int(by_key[group, r["regulator"], r["target"]]["candidate"])
                           for group in TYPES] for r in shown], dtype=bool)
    masked = np.ma.masked_where(~candidate, score)
    cmap = plt.get_cmap("Reds").copy()
    cmap.set_bad("#d8dce2")
    im = ax1.imshow(masked, aspect="auto", cmap=cmap, vmin=0, vmax=max(.1, score.max()))
    ax1.set_xticks(range(4), SHORT, rotation=30, ha="right")
    ax1.set_yticks(range(len(shown)), [f"{r['regulator']} → {r['target']}" for r in shown])
    ax1.tick_params(axis="y", length=0)
    for i, row in enumerate(shown):
        group_index = TYPES.index(row["cell_type"])
        ax1.text(group_index, i, "●", color="black", ha="center", va="center", fontsize=7)
    ax1.set_title("b  Context-dependent inferred edge scores", loc="left", fontweight="bold")
    ax1.set_xlabel("Black dot: highest-score context; gray: edge not proposed")
    cb1 = fig.colorbar(im, ax=ax1, shrink=.55, pad=.04)
    cb1.set_label("HEARGRN score (predictive gain × stability)")
    fig.suptitle("BMMC RNA-only case analysis · two donors held out for descriptive replication", fontsize=13)
    for extension in ("png", "pdf"):
        fig.savefig(ROOT / f"bmmc_regulatory_change_heatmap.{extension}", dpi=260,
                    bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
