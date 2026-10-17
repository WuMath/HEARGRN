"""Publication-style descriptive plots for the exploratory sensitivity study."""

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main() -> None:
    root = Path("result/paper_style_sensitivity")
    rows = json.loads((root / "summary.json").read_text(encoding="utf-8"))["aggregates"]
    lookup = {(r["family"], r["cells"], r["method"]): r for r in rows}
    fig, axes = plt.subplots(2, 2, figsize=(8.2, 5.8), sharex=True)
    colors = {"default": "#415a77", "expression_cv": "#d08c3f"}
    names = {"default": "Fixed parameters", "expression_cv": "Expression CV"}
    for i, family in enumerate(("GSD", "HSC")):
        for j, (metric, ylabel) in enumerate((("average_precision", "Average precision"),
                                               ("candidate_recall", "Candidate edge recall"))):
            ax = axes[i, j]
            for method in ("default", "expression_cv"):
                data = [lookup[(family, n, method)][metric] for n in (500, 1000, 2000)]
                ax.errorbar((500, 1000, 2000), [d["mean"] for d in data],
                            yerr=[d["sd"] for d in data], marker="o", capsize=3,
                            color=colors[method], label=names[method])
            ax.set_title(f"{family}: {ylabel}")
            ax.set_ylabel(ylabel)
            ax.grid(alpha=0.2)
            if i == 1:
                ax.set_xlabel("Cells per simulated network")
            if i == 0 and j == 0:
                ax.legend(frameon=False, fontsize=8)
    fig.suptitle("BEELINE sensitivity across ten generated repeats (mean ± SD)", fontsize=11)
    fig.tight_layout()
    out = root / "cell_count_parameter_sensitivity.pdf"
    fig.savefig(out, bbox_inches="tight")
    fig.savefig(root / "cell_count_parameter_sensitivity.png", dpi=180, bbox_inches="tight")
    print(out.resolve())


if __name__ == "__main__":
    main()
