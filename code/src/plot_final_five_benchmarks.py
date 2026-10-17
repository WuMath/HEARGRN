"""Plot the five benchmark datasets retained in the manuscript.

Reads frozen score files; never refits a method or changes baseline scores.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1] / "result"
BMMC = ROOT / "bmmc_full_benchmark/abduct_score_tuning/abductgrn_multiome_rescue_m1_a05_b01/full_method_score_table.csv"
BEELINE = ROOT / "beeline_expanded_truth_2026-10-07/summary.csv"
OUT = ROOT / "final_five_benchmark_figures"
PAPER_OUT = Path(__file__).resolve().parents[1] / "paper_result"
METRICS = [("Precision", "precision"), ("Recall", "recall"),
           (r"$F_1$", "f1"), (r"$F_{0.1}$", "f01")]
DATASETS = [("CD4+ T activated", "cd4_t_activated", "bmmc"),
            ("CD4+ T naive", "cd4_t_naive", "bmmc"),
            ("GSD", "gsd", "beeline"), ("HSC", "hsc", "beeline"),
            ("dyn-CY", "dyn_cy", "beeline")]
METHODS = ["HEARGRN", "GENIE3", "GRNBoost2", "Pando", "FigR", "CellOracle"]
COLORS = {"HEARGRN": "#bc5c72", "GENIE3": "#698eaf",
          "GRNBoost2": "#69a897", "Pando": "#dda55e",
          "FigR": "#a589b3", "CellOracle": "#8da45f"}


def display_method(raw: str) -> str:
    """Map frozen result labels to the current manuscript name."""
    if raw.startswith(("AbductGRN", "HEARGRN")):
        return "HEARGRN"
    return "CellOracle" if raw == "CellOracle-allTF" else raw


def f01(precision: float, recall: float) -> float:
    b2 = .01
    return (1 + b2) * precision * recall / (b2 * precision + recall) if precision + recall else 0.0


def load_scores() -> pd.DataFrame:
    bmmc = pd.read_csv(BMMC)
    beeline = pd.read_csv(BEELINE)
    records = []
    for name, stem, origin in DATASETS:
        if origin == "bmmc":
            subset = bmmc.loc[bmmc.cell_type.eq(name)].copy()
            if len(subset) != 6:
                raise ValueError(f"Expected six BMMC methods for {name}, got {len(subset)}")
            for _, row in subset.iterrows():
                method = display_method(str(row.method))
                p, r = float(row.precision_at_k), float(row.recall_at_k)
                records.append(dict(dataset=name, stem=stem, source=origin, method=method,
                                    precision=p, recall=r, f1=float(row.f1_at_k),
                                    f01=f01(p, r),
                                    precision_sd=0., recall_sd=0., f1_sd=0.,
                                    f01_sd=0.))
        else:
            subset = beeline.loc[beeline.network.eq(name)].copy()
            if name in ("GSD", "HSC") and len(subset) != 4:
                raise ValueError(f"Expected four curated-network methods for {name}")
            if name == "dyn-CY" and len(subset) != 4:
                raise ValueError("Expected four dyn-CY methods")
            for _, row in subset.iterrows():
                method = display_method(str(row.method))
                records.append(dict(dataset=name, stem=stem, source=origin, method=method,
                                    precision=float(row.precision_at_k_mean),
                                    recall=float(row.recall_at_k_mean),
                                    f1=float(row.f1_at_k_mean), f01=float(row.f01_at_k_mean),
                                    precision_sd=float(row.precision_at_k_std),
                                    recall_sd=float(row.recall_at_k_std),
                                    f1_sd=float(row.f1_at_k_std),
                                    f01_sd=float(row.f01_at_k_std)))
    result = pd.DataFrame(records)
    if result.duplicated(["dataset", "method"]).any():
        raise ValueError("Repeated dataset/method row")
    if not np.isfinite(result[[m for _, m in METRICS]].to_numpy()).all():
        raise ValueError("Non-finite metric")
    return result


def plot_dataset(frame: pd.DataFrame, stem: str) -> None:
    # Reindex to the same six positions for every dataset. Missing methods are
    # displayed as NA, never as zero-height bars.
    ordered = frame.set_index("method").reindex(METHODS)
    source = frame.source.iloc[0]
    fig, axes = plt.subplots(1, len(METRICS), figsize=(14.1, 3.35))
    for ax, (label, key) in zip(axes, METRICS):
        vals = ordered[key].to_numpy(float)
        # BEELINE bars show only the ten-repeat mean in the manuscript.
        errs = (np.zeros(len(METHODS)) if source == "beeline"
                else ordered[key + "_sd"].to_numpy(float))
        xs = np.arange(len(METHODS))
        present = np.isfinite(vals)
        ax.bar(xs[present], vals[present],
               color=[COLORS[m] for m, keep in zip(METHODS, present) if keep], width=.72,
               edgecolor="#59626c", linewidth=.4)
        if np.any(errs[present] > 0):
            ax.errorbar(xs[present], vals[present], yerr=errs[present], fmt="none", ecolor="#303840",
                        capsize=2.0, linewidth=.75, zorder=4)
        ax.set_title(label, fontsize=12, weight="bold", pad=10)
        ax.set_xticks([])
        top = min(1.05, max(vals[present] + errs[present]) * 1.16 + .015)
        ax.set_ylim(0, max(.10, top))
        for x in xs[~present]:
            ax.text(x, .025 * ax.get_ylim()[1], "NA", ha="center", va="bottom",
                    fontsize=7, color="#777777")
        ax.set_xlim(-.55, len(METHODS)-.45)
        ax.tick_params(axis="y", labelsize=8)
        ax.grid(axis="y", color="#e9edef", linewidth=.6)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
    OUT.mkdir(parents=True, exist_ok=True)
    fig.tight_layout(rect=(0, .17, 1, 1))
    # Keep a panel-only version and a standalone PDF with a legend below the axes.
    fig.savefig(OUT / f"{stem}_panel.pdf", bbox_inches="tight")
    fig.legend(handles=[Patch(facecolor=COLORS[m], label=m) for m in METHODS],
               loc="lower center", bbox_to_anchor=(.5, .02),
               ncol=len(METHODS), frameon=False,
               fontsize=9)
    fig.savefig(OUT / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(OUT / f"{stem}.png", dpi=190, bbox_inches="tight")
    fig.savefig(PAPER_OUT / f"benchmark_{stem}.pdf", bbox_inches="tight")
    fig.savefig(PAPER_OUT / f"benchmark_{stem}.png", dpi=190, bbox_inches="tight")
    plt.close(fig)


def plot_overview(scores: pd.DataFrame) -> None:
    fig, axes = plt.subplots(len(DATASETS), len(METRICS),
                             figsize=(11.4, 10.7), layout="constrained")
    for ri, (name, _, _) in enumerate(DATASETS):
        frame = scores.loc[scores.dataset.eq(name)]
        ordered = frame.set_index("method").reindex(METHODS)
        source = frame.source.iloc[0]
        for ci, (label, key) in enumerate(METRICS):
            ax = axes[ri, ci]
            vals = ordered[key].to_numpy(float)
            errs = (np.zeros(len(METHODS)) if source == "beeline"
                    else ordered[key + "_sd"].to_numpy(float))
            xs = np.arange(len(METHODS))
            present = np.isfinite(vals)
            ax.bar(xs[present], vals[present],
                   color=[COLORS[m] for m, keep in zip(METHODS, present) if keep], width=.72,
                   edgecolor="#59626c", linewidth=.35)
            if np.any(errs[present] > 0):
                ax.errorbar(xs[present], vals[present], yerr=errs[present], fmt="none", ecolor="#303840",
                            capsize=1.4, linewidth=.65, zorder=4)
            ax.set_ylim(0, max(.1, min(1.05, max(vals[present] + errs[present]) * 1.15 + .015)))
            for x in xs[~present]:
                ax.text(x, .025 * ax.get_ylim()[1], "NA", ha="center", va="bottom",
                        fontsize=6, color="#777777")
            ax.set_xlim(-.55, len(METHODS)-.45)
            ax.set_xticks([])
            ax.tick_params(axis="y", labelsize=7)
            ax.grid(axis="y", color="#e9edef", linewidth=.55)
            ax.set_axisbelow(True)
            ax.spines[["top", "right"]].set_visible(False)
            if ri == 0:
                ax.set_title(label, fontsize=11, weight="bold")
            if ci == 0:
                ax.set_ylabel(name, fontsize=10, weight="bold", labelpad=8)
    fig.legend(handles=[Patch(facecolor=COLORS[m], label=m) for m in METHODS],
               loc="lower center", bbox_to_anchor=(.5, -.035),
               ncol=len(METHODS), frameon=False, fontsize=9)
    fig.savefig(OUT / "five_dataset_overview.pdf", bbox_inches="tight")
    fig.savefig(OUT / "five_dataset_overview.png", dpi=160, bbox_inches="tight")
    fig.savefig(PAPER_OUT / "benchmark_five_dataset_overview.pdf", bbox_inches="tight")
    fig.savefig(PAPER_OUT / "benchmark_five_dataset_overview.png", dpi=160, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42})
    scores = load_scores()
    OUT.mkdir(parents=True, exist_ok=True)
    PAPER_OUT.mkdir(parents=True, exist_ok=True)
    scores.to_csv(OUT / "plotted_scores.csv", index=False)
    for name, stem, _ in DATASETS:
        plot_dataset(scores.loc[scores.dataset.eq(name)], stem)
    plot_overview(scores)


if __name__ == "__main__":
    main()
