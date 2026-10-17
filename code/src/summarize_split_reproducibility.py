"""Tie-aware summary of disjoint-half network reproducibility."""

import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from evaluate_split_reproducibility import read_scores


def main() -> None:
    root = Path("result/paper_style_sensitivity")
    source = json.loads((root / "split_reproducibility.json").read_text(encoding="utf-8"))
    records = source["records"]
    groups = defaultdict(list)
    for row in records:
        name = f"{row['family']}-2000-{row['repeat']}"
        first = read_scores(root / "models" / f"{name}-n1000" / "default" / "predicted_edges.csv")
        second = read_scores(root / "models" / f"{name}-second-n1000" / "default" / "predicted_edges.csv")
        nonzero_a = {p for p, score in first.items() if score > 0}
        nonzero_b = {p for p, score in second.items() if score > 0}
        union = nonzero_a | nonzero_b
        row["nonzero_score_first"] = len(nonzero_a)
        row["nonzero_score_second"] = len(nonzero_b)
        row["nonzero_score_jaccard"] = len(nonzero_a & nonzero_b) / len(union) if union else None
        row["top20_jaccard_no_boundary_tie"] = (
            row["top_k_jaccard"] if row["first_boundary_ties"] == 1
            and row["second_boundary_ties"] == 1 else None)
        groups[row["family"]].append(row)
    aggregate = {}
    for family, rows in groups.items():
        aggregate[family] = {"repeats": len(rows)}
        for metric in ("score_spearman", "nonzero_score_jaccard",
                       "top20_jaccard_no_boundary_tie"):
            values = [r[metric] for r in rows if r[metric] is not None]
            aggregate[family][metric] = {"n_evaluable": len(values),
                                         "mean": float(np.mean(values)) if values else None,
                                         "sd": float(np.std(values, ddof=1)) if len(values) > 1 else None}
    result = {"interpretation": "same simulated instance, disjoint 1000-cell halves; no cell-type specificity test",
              "top20_tie_policy": "omit a repeat if either top-20 boundary has more than one equal-scored edge",
              "aggregate": aggregate, "records": records}
    (root / "split_reproducibility_summary.json").write_text(
        json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(aggregate, indent=2))


if __name__ == "__main__":
    main()
