"""Create static diagnostic figures from saved, unmodified experiment summaries."""

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


ROOT = Path("result")
gsd = json.loads((ROOT / "gsd_jaspar_30" / "comparison_summary.json").read_text())
hsc = json.loads((ROOT / "hsc_jaspar_10" / "comparison_summary.json").read_text())
labels = ["GSD 0", "GSD 50", "GSD 70", "HSC 0"]
records = [gsd["0"], gsd["50"], gsd["70"], hsc["0"]]
x = np.arange(len(records))
width = 0.34

fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.8), layout="constrained")
for offset, key, label, color in ((-width / 2, "model_ap", "HEARGRN pilot", "#315b89"),
                                  (width / 2, "spearman_ap", "Absolute Spearman", "#b76136")):
    means = [r[key]["mean"] for r in records]
    stds = [r[key]["sd"] for r in records]
    axes[0].bar(x + offset, means, width, label=label, color=color)
    axes[0].errorbar(x + offset, means, yerr=stds, fmt="none", ecolor="black", capsize=3, lw=0.8)
axes[0].set_xticks(x, labels)
axes[0].set_ylim(0, 0.85)
axes[0].set_ylabel("Average precision (mean ± SD)")
axes[0].legend(frameon=False, fontsize=8)
axes[0].set_title("Directed edge recovery")

means = [r["candidate_recall"]["mean"] for r in records]
stds = [r["candidate_recall"]["sd"] for r in records]
axes[1].bar(x, means, 0.55, color="#397d6a")
axes[1].errorbar(x, means, yerr=stds, fmt="none", ecolor="black", capsize=3, lw=0.8)
axes[1].set_xticks(x, labels)
axes[1].set_ylim(0, 1)
axes[1].set_ylabel("Reference-edge candidate recall (mean ± SD)")
axes[1].set_title("Candidate-stage ceiling")
fig.text(0.5, -0.03, "10 simulation replicates per condition; Spearman uses all 2,000 cells, pilot uses a 60/40 discovery/inference split.",
         ha="center", va="top", fontsize=8)

out = ROOT / "figures"
out.mkdir(parents=True, exist_ok=True)
fig.savefig(out / "pilot_benchmark.png", dpi=240, bbox_inches="tight")
fig.savefig(out / "pilot_benchmark.pdf", bbox_inches="tight")
