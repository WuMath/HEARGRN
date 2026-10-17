"""Measure reference coverage before and after fixed feature selection.

This diagnostic reads references after predictions are locked. It never feeds
the counts back into the gene-selection algorithm.
"""

import csv
import json
from pathlib import Path

from run_real_beeline_batch import CASES, DATA, NETWORKS, OUT


def main():
    results = []
    for case, (species, filename) in CASES.items():
        with (DATA / case / "ExpressionData.csv").open(newline="", encoding="utf-8-sig") as stream:
            reader = csv.reader(stream)
            next(reader)
            expressed = {row[0].upper() for row in reader}
        with (NETWORKS / f"{species}-tfs.csv").open(newline="", encoding="utf-8-sig") as stream:
            tfs = {row["TF"].upper() for row in csv.DictReader(stream)}
        with (NETWORKS / "Networks" / species / filename).open(newline="", encoding="utf-8-sig") as stream:
            edges = {(r["Gene1"].upper(), r["Gene2"].upper()) for r in csv.DictReader(stream)}
        possible = {(a, b) for a, b in edges if a in expressed and b in expressed and a in tfs and a != b}
        predictions = OUT / case / "predicted_edges.csv"
        with predictions.open(newline="", encoding="utf-8") as stream:
            selected = {(r["regulator"].upper(), r["target"].upper()) for r in csv.DictReader(stream)}
        result = {"case": case, "reference": filename,
                  "all_expression_overlap": len(possible),
                  "selected_evaluation_overlap": len(possible & selected),
                  "selected_pairs": len(selected)}
        results.append(result)
        print(result, flush=True)
    (OUT / "coverage_audit.json").write_text(json.dumps(results, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
