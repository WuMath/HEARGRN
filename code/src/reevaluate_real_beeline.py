"""Reevaluate locked real-data predictions after gene-symbol case normalization."""

import json

from evaluate_external import evaluate
from run_real_beeline_batch import CASES, DATA, NETWORKS, OUT


def main():
    batch = json.loads((OUT / "batch_summary.json").read_text())
    indexed = {row["case"]: row for row in batch}
    for case, (species, filename) in CASES.items():
        target = OUT / case
        try:
            result = evaluate(target / "predicted_edges.csv",
                              NETWORKS / "Networks" / species / filename,
                              DATA / case / "ExpressionData.csv",
                              target / "chip_evaluation.json")
            print(case, result["known_reference_pairs"], flush=True)
        except ValueError as exc:
            result = {"status": "not_evaluable", "reason": str(exc)}
            (target / "chip_evaluation.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
            print(case, result["reason"], flush=True)
        indexed[case]["chip_evaluation"] = result
    (OUT / "batch_summary.json").write_text(json.dumps(batch, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
