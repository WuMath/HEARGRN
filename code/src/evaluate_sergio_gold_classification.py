"""Evaluate completed SERGIO 100G fixed-panel network predictions."""

import csv
import json
from pathlib import Path

import numpy as np

from evaluate_gold_grn_classification import classify


ROOT = Path("result/sergio_100g_truth")
METHODS = ("AbductGRN", "GENIE3", "GRNBoost2")


def load(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def main():
    output = []
    for repeat in range(3):
        folder = ROOT / f"SERGIO-100G-{repeat}" / "model"
        methods = {"AbductGRN": load(folder / "predicted_edges.csv"),
                   "GENIE3": load(folder / "genie3_edges.csv"),
                   "GRNBoost2": load(folder / "grnboost2_edges.csv")}
        common = {(r["regulator"], r["target"]): int(r["reference_edge"])
                  for r in methods["AbductGRN"]}
        for method in METHODS:
            indexed = {(r["regulator"], r["target"]): r for r in methods[method]}
            if set(indexed) != set(common):
                raise ValueError(f"different edge universe: {repeat}, {method}")
            aligned = [indexed[pair] for pair in common]
            if any(int(r["reference_edge"]) != label for r, label in zip(aligned, common.values())):
                raise ValueError(f"different truth labels: {repeat}, {method}")
            metric = classify(aligned, int(np.floor(0.20 * len(common))))
            output.append({"repeat": repeat, "method": method, "pairs": len(common),
                           "positives": sum(common.values()), "edge_budget": int(0.20 * len(common)),
                           **metric})
    with (ROOT / "per_run_metrics.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(output[0]))
        writer.writeheader()
        writer.writerows(output)
    summary = {method: {field: {"mean": float(np.mean(values)),
                               "sd": float(np.std(values, ddof=1))}
                        for field in ("precision", "recall", "f1", "average_precision")
                        for values in [[r[field] for r in output if r["method"] == method]]}
               for method in METHODS}
    (ROOT / "summary_metrics.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
