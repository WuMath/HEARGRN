"""Publication-style heatmaps of the strict BMMC structural-reference comparison."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path("result/bmmc_differential_case")
CONTEXTS = ("CD4+ T activated", "CD4+ T naive", "CD14+ Mono", "Naive CD20+ B")
LABELS = ("Activated CD4 T", "Naive CD4 T", "CD14 monocyte", "Naive CD20 B")
METHODS = ("HEARGRN", "GENIE3", "GRNBoost2", "Pando", "FigR", "CellOracle")

def main():
    with (ROOT / "motif_hic_expressed_reference_metrics.csv").open(newline="") as stream:
        rows = [x for x in csv.DictReader(stream) if x["reference"] == "contact_ATAC_motif_p1e5"]
    lookup = {(x["method"],x["cell_type"]):x for x in rows}
    fig, axes = plt.subplots(1, 2, figsize=(11.3, 4.5), constrained_layout=True)
    for ax, metric, title, cmap in zip(axes, ("ap","f1_at_k"),
                                       ("Average precision", "F1 at top 20%"),
                                       ("Blues", "YlOrRd")):
        values = np.array([[float(lookup[m,c][metric]) for c in CONTEXTS] for m in METHODS])
        im = ax.imshow(values, cmap=cmap, vmin=0, vmax=.65, aspect="auto")
        ax.set_xticks(range(len(CONTEXTS)), LABELS, rotation=25, ha="right", fontsize=8)
        ax.set_yticks(range(len(METHODS)), METHODS, fontsize=9)
        ax.set_title(title, fontsize=11)
        for i in range(len(METHODS)):
            for j in range(len(CONTEXTS)):
                v = values[i,j]
                ax.text(j,i,f"{v:.2f}",ha="center",va="center",
                        color="white" if v>.42 else "#17212b",fontsize=8)
        fig.colorbar(im, ax=ax, shrink=.74, pad=.02)
    fig.suptitle("BMMC structural-reference agreement (motif p≤10⁻⁵; TF detected in both held-out donors)",
                 fontsize=12)
    for ext in ("png","pdf"):
        fig.savefig(ROOT / f"bmmc_motif_hic_benchmark.{ext}",dpi=300,bbox_inches="tight")
    plt.close(fig)

if __name__ == "__main__":
    main()
