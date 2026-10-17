"""Publication-style diagnostic panels from completed follow-up JSON outputs."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


ROOT = Path("result")


def main():
    summary = json.loads((ROOT / "followup_summary.json").read_text())
    families = ("GSD", "HSC")
    methods = (("abductgrn_AP", "HEARGRN"), ("static_AP", "Static all evidence"),
               ("genie3_AP", "GENIE3"), ("grnboost2_AP", "GRNBoost2"))
    colors = ("#246A73", "#55A630", "#D85A28", "#7551A8")
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.1), constrained_layout=True)
    x = np.arange(len(families))
    width = 0.18
    for j, ((key, label), color) in enumerate(zip(methods, colors)):
        means = [summary["simulation"][family][key]["mean"] for family in families]
        sds = [summary["simulation"][family][key]["sd"] for family in families]
        axes[0].bar(x + (j - 1.5) * width, means, width, yerr=sds,
                    label=label, color=color, capsize=2, linewidth=0)
    axes[0].set_xticks(x, families)
    axes[0].set_ylabel("Average precision")
    axes[0].set_ylim(0, 1)
    axes[0].set_title("Complete simulated generating networks")
    axes[0].legend(frameon=False, fontsize=8, loc="upper left")
    ratios = [summary["simulation"][f]["active_to_static_fit_ratio"]["mean"] for f in families]
    ratio_sds = [summary["simulation"][f]["active_to_static_fit_ratio"]["sd"] for f in families]
    axes[1].bar(x, ratios, color="#246A73", width=0.5, yerr=ratio_sds, capsize=3)
    axes[1].axhline(1, color="#444444", linestyle="--", linewidth=1)
    axes[1].set_xticks(x, families)
    axes[1].set_ylabel("Active / static model fits")
    axes[1].set_ylim(0, 1.2)
    axes[1].set_title("Same D-screened hypothesis family")
    fig.suptitle("HEARGRN follow-up, 10 independent simulations per family", fontsize=12)
    target = ROOT / "followup_figures"
    target.mkdir(exist_ok=True)
    fig.savefig(target / "benchmark_and_cost.pdf", dpi=300)
    fig.savefig(target / "benchmark_and_cost.png", dpi=220)
    plt.close(fig)
    print(target / "benchmark_and_cost.pdf")


if __name__ == "__main__":
    main()
