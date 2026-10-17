"""Complete-label BEELINE BoolODE classification benchmark.

Uses the same TF x non-TF edge universe stored in each method's prediction
file. Primary operating point: top 20% positive-score edges (floor), fixed
before examining the labels. Unsupported/absent pairs have score zero.
"""

import csv
import json
from pathlib import Path

import numpy as np
from sklearn.metrics import average_precision_score, f1_score, precision_score, recall_score


ROOT = Path("result")
OUT = ROOT / "gold_grn_classification"
FAMILIES = {
    "GSD": ROOT / "gsd_jaspar_30",
    "HSC": ROOT / "hsc_jaspar_10",
}
TREE = ROOT / "followup_tree_baselines"
METHODS = ("AbductGRN", "GENIE3", "GRNBoost2", "CellOracle-allTF")
TOP_FRACTION = 0.20


def rows(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def classify(records, k):
    scores = np.array([float(r["score"]) for r in records])
    labels = np.array([int(r["reference_edge"]) for r in records])
    eligible = np.flatnonzero(scores > 0)
    ranked = eligible[np.argsort(-scores[eligible], kind="stable")]
    pred = np.zeros(len(records), dtype=int)
    pred[ranked[:k]] = 1
    tp = int(np.sum((pred == 1) & (labels == 1)))
    fp = int(np.sum((pred == 1) & (labels == 0)))
    fn = int(np.sum((pred == 0) & (labels == 1)))
    tn = int(np.sum((pred == 0) & (labels == 0)))
    return {
        "tp": tp, "fp": fp, "fn": fn, "tn": tn,
        "predicted_edges": int(pred.sum()),
        "precision": float(precision_score(labels, pred, zero_division=0)),
        "recall": float(recall_score(labels, pred, zero_division=0)),
        "f1": float(f1_score(labels, pred, zero_division=0)),
        "average_precision": float(average_precision_score(labels, scores)),
    }


def evaluate(family, run):
    key = f"Curated_{family}_{family}-2000-{run}"
    files = {"AbductGRN": FAMILIES[family] / key / "predicted_edges.csv",
             "GENIE3": TREE / key / "genie3_edges.csv",
             "GRNBoost2": TREE / key / "grnboost2_edges.csv"}
    data = {m: rows(path) for m, path in files.items()}
    pair_lists = {m: [(r["regulator"], r["target"]) for r in data[m]] for m in files}
    if not all(pair_lists[m] == pair_lists["AbductGRN"] for m in files):
        raise ValueError(f"inconsistent edge space: {key}")
    label_lists = {m: [int(r["reference_edge"]) for r in data[m]] for m in files}
    if not all(label_lists[m] == label_lists["AbductGRN"] for m in files):
        raise ValueError(f"inconsistent ground truth: {key}")
    oracle_file = OUT / "celloracle_all_tf_prior" / f"{key}_edges.csv"
    oracle_rows = rows(oracle_file)
    oracle_scores = {(r["source"], r["target"]): abs(float(r["coef_mean"]))
                     for r in oracle_rows}
    data["CellOracle-allTF"] = [
        {"regulator": r["regulator"], "target": r["target"],
         "score": oracle_scores.get((r["regulator"], r["target"]), 0.0),
         "reference_edge": r["reference_edge"]}
        for r in data["AbductGRN"]
    ]
    n = len(pair_lists["AbductGRN"])
    positives = sum(label_lists["AbductGRN"])
    if positives == 0 or positives == n:
        raise ValueError(f"degenerate ground truth: {key}")
    k = int(np.floor(TOP_FRACTION * n))
    output = {"dataset": key, "evaluation_pairs": n, "positives": positives,
              "top_fraction": TOP_FRACTION, "edge_budget": k,
              "methods": {m: classify(data[m], k) for m in METHODS}}
    # The model-native Supported state is a distinct, variable-density call.
    native = np.array([int(r["state"] == "Supported") for r in data["AbductGRN"]])
    labels = np.array(label_lists["AbductGRN"])
    output["abductgrn_native_supported"] = {
        "predicted_edges": int(native.sum()),
        "precision": float(precision_score(labels, native, zero_division=0)),
        "recall": float(recall_score(labels, native, zero_division=0)),
        "f1": float(f1_score(labels, native, zero_division=0)),
    }
    return output


def main():
    OUT.mkdir(exist_ok=True)
    all_runs = [evaluate(family, i) for family in FAMILIES for i in range(1, 11)]
    with (OUT / "per_run.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["family", "run", "method", "pairs", "positives",
                                                 "edge_budget", "tp", "fp", "fn", "tn",
                                                 "predicted_edges", "precision", "recall", "f1", "average_precision"])
        writer.writeheader()
        for entry in all_runs:
            parts = entry["dataset"].split("_")[-1].split("-")
            family, run = parts[0], int(parts[-1])
            for method in METHODS:
                writer.writerow({"family": family, "run": run, "method": method,
                                 "pairs": entry["evaluation_pairs"], "positives": entry["positives"],
                                 "edge_budget": entry["edge_budget"], **entry["methods"][method]})
    summary = {"design": "BEELINE BoolODE curated GSD/HSC, 10 simulation replicates each; same TF x non-TF pair universe; fixed top 20% nonzero-score edge budget per method; no truth-based threshold tuning",
               "caveat": "GSD/HSC are simulated expression from literature-curated Boolean models; this is complete truth only within the simulated model and evaluated pair space. Pando/FigR are inapplicable without measured ATAC.",
               "families": {}}
    for family in FAMILIES:
        subset = [entry for entry in all_runs if f"Curated_{family}_" in entry["dataset"]]
        summary["families"][family] = {}
        for method in METHODS:
            metrics = {}
            for field in ("precision", "recall", "f1", "average_precision", "tp", "fp", "fn"):
                values = np.array([entry["methods"][method][field] for entry in subset], dtype=float)
                metrics[field] = {"mean": float(values.mean()), "sd": float(values.std(ddof=1))}
            summary["families"][family][method] = metrics
        summary["families"][family]["AbductGRN_native_supported"] = {
            field: {"mean": float(np.mean([entry["abductgrn_native_supported"][field] for entry in subset])),
                    "sd": float(np.std([entry["abductgrn_native_supported"][field] for entry in subset], ddof=1))}
            for field in ("precision", "recall", "f1", "predicted_edges")}
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary["families"], indent=2))


if __name__ == "__main__":
    main()
