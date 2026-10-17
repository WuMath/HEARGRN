"""Summarize paired cell-count and expression-CV sensitivity without test tuning."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from evaluate_external import topk_partial


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path,
                        default=Path("result/paper_style_sensitivity"))
    args = parser.parse_args()
    records = json.loads((args.root / "records.json").read_text(encoding="utf-8"))
    groups = defaultdict(list)
    paired = defaultdict(dict)
    for row in records:
        path = Path(row["prediction_file"])
        with path.open(newline="", encoding="utf-8") as stream:
            edges = list(csv.DictReader(stream))
        labels = np.asarray([int(e["reference_edge"]) for e in edges])
        scores = np.asarray([float(e["score"]) for e in edges])
        k = min(20, len(edges))
        row["precision_at_20_tie_expected"] = topk_partial(labels, scores, k)["known_hits_tie_expected"] / k
        row["recall_at_20_tie_expected"] = topk_partial(labels, scores, k)["known_recall_tie_expected"]
        key = (row["family"], row["cells"], row["method"])
        groups[key].append(row)
        paired[(row["family"], row["cells"], row["repeat"])][row["method"]] = row
    aggregate = []
    for (family, cells, method), rows in sorted(groups.items()):
        out = {"family": family, "cells": cells, "method": method,
               "repeats": len(rows), "basis_dim_choices": dict(Counter(r["basis_dim"] for r in rows)),
               "lambda_ratio_choices": dict(Counter(str(r["lambda_ratio"]) for r in rows))}
        for key in ("average_precision", "ap_over_prevalence", "candidate_recall",
                    "supported_recall", "precision_at_20_tie_expected",
                    "recall_at_20_tie_expected", "active_cpu_seconds"):
            values = np.asarray([r[key] for r in rows], dtype=float)
            out[key] = {"mean": float(values.mean()),
                        "sd": float(values.std(ddof=1)) if len(values) > 1 else None}
        aggregate.append(out)
    differences = []
    for (family, cells, repeat), methods in sorted(paired.items()):
        if set(methods) != {"default", "expression_cv"}:
            raise ValueError("incomplete paired methods")
        a, b = methods["default"], methods["expression_cv"]
        differences.append({"family": family, "cells": cells, "repeat": repeat,
                            "delta_ap_cv_minus_default": b["average_precision"] - a["average_precision"],
                            "delta_candidate_recall": b["candidate_recall"] - a["candidate_recall"]})
    summary = {"design": "exploratory; prior work inspected these BEELINE families",
               "parameter_selection": "two-fold D-only normalized prediction MSE; no reference edges in tuning",
               "aggregates": aggregate, "paired_differences": differences,
               "records": records}
    target = args.root / "summary.json"
    target.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    for item in aggregate:
        print(item["family"], item["cells"], item["method"],
              "AP", round(item["average_precision"]["mean"], 3),
              "R@20", round(item["recall_at_20_tie_expected"]["mean"], 3),
              "candidate", round(item["candidate_recall"]["mean"], 3))


if __name__ == "__main__":
    main()
