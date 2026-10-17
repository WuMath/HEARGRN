"""Summarize saved predictions; absolute Spearman is a diagnostic comparator."""

from heargrn.paths import data_path, cellline_path

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import rankdata

from heargrn.pipeline import average_precision, read_beeline_expression


def mean_sd(values):
    return {"mean": float(np.mean(values)),
            "sd": float(np.std(values, ddof=1)) if len(values) > 1 else None}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--data-root", type=Path,
                        default=data_path('BEELINE-data/inputs/Curated/GSD'))
    parser.add_argument("--output-prefix", default="Curated_GSD_",
                        help="Prefix of each saved dataset folder")
    args = parser.parse_args()
    summaries = json.loads((args.results / "summaries.json").read_text(encoding="utf-8"))
    groups = defaultdict(list)
    for item in summaries:
        dataset = item["dataset"]
        folder = args.results / f"{args.output_prefix}{dataset}"
        with (folder / "predicted_edges.csv").open(newline="", encoding="utf-8") as stream:
            predictions = list(csv.DictReader(stream))
        genes, _, x = read_beeline_expression(args.data_root / dataset / "ExpressionData.csv")
        rank = rankdata(x, axis=0)
        rho = np.corrcoef(rank.T)
        index = {gene: j for j, gene in enumerate(genes)}
        labels = np.array([int(row["reference_edge"]) for row in predictions])
        baseline_scores = np.array([abs(rho[index[row["regulator"]], index[row["target"]]])
                                    for row in predictions])
        row = {"dataset": dataset,
               "model_ap": item["average_precision"],
               "spearman_ap": average_precision(labels, baseline_scores),
               "candidate_recall": item["candidate_recall"],
               "supported_precision": item["supported_precision"],
               "supported_recall": item["supported_recall"],
               "supported_edges": item["supported_edges"]}
        group = "70" if dataset.endswith("-70") else "50" if dataset.endswith("-50") else "0"
        groups[group].append(row)
    results = {}
    for group, rows in sorted(groups.items()):
        results[group] = {
            "replicates": len(rows),
            "model_ap": mean_sd([r["model_ap"] for r in rows]),
            "spearman_ap": mean_sd([r["spearman_ap"] for r in rows]),
            "paired_ap_difference": mean_sd([r["model_ap"] - r["spearman_ap"] for r in rows]),
            "candidate_recall": mean_sd([r["candidate_recall"] for r in rows]),
            "supported_precision": mean_sd([r["supported_precision"] for r in rows if r["supported_precision"] is not None]),
            "supported_recall": mean_sd([r["supported_recall"] for r in rows]),
            "per_dataset": rows,
        }
    destination = args.results / "comparison_summary.json"
    destination.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(json.dumps({k: {m: v[m] for m in v if m != "per_dataset"} for k, v in results.items()}, indent=2))


if __name__ == "__main__":
    main()
