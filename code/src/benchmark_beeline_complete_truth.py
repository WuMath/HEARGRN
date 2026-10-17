"""Re-score frozen BEELINE GSD/HSC predictions against complete simulation truth.

The RNA-only AbductGRN fit and three comparator predictions already exist.
Ground truth is read only here, after all predictions were written. The
top-20% rule always selects K pairs; boundary ties use expected true positives.
"""

from __future__ import annotations

from heargrn.paths import data_path, cellline_path

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

from score_bmmc_data_driven_benchmark import expected_topk


ROOT = Path(__file__).resolve().parents[1]
DATA = data_path('BEELINE-data/inputs/Curated')
AUDIT = ROOT / "result" / "beeline_version_audit.json"
OUT = ROOT / "result" / "beeline_complete_truth_2026-10-07"
METHODS = ("AbductGRN-RNA", "GENIE3", "GRNBoost2", "CellOracle-allTF")
PREDICTIONS = {
    "GSD": ROOT / "result" / "gsd_jaspar_30",
    "HSC": ROOT / "result" / "hsc_jaspar_10",
}
TREES = ROOT / "result" / "followup_tree_baselines"
ORACLE = ROOT / "result" / "gold_grn_classification" / "celloracle_all_tf_prior"


def digest(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            value.update(block)
    return value.hexdigest()


def fbeta(precision: float, recall: float, beta: float) -> float:
    denominator = beta * beta * precision + recall
    return ((1 + beta * beta) * precision * recall / denominator
            if denominator > 0 else 0.0)


def edge_frame(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(path)
    required = {"regulator", "target", "score"}
    if not required.issubset(frame):
        raise ValueError(f"{path}: missing {required - set(frame)}")
    if frame.duplicated(["regulator", "target"]).any():
        raise ValueError(f"{path}: duplicate directed pairs")
    return frame


def one_run(family: str, repeat: int) -> tuple[list[dict], dict]:
    tag = f"{family}-2000-{repeat}"
    key = f"Curated_{family}_{tag}"
    source = DATA / family / tag
    fitted = PREDICTIONS[family] / key / "predicted_edges.csv"
    trees = {
        "GENIE3": TREES / key / "genie3_edges.csv",
        "GRNBoost2": TREES / key / "grnboost2_edges.csv",
    }
    oracle = ORACLE / f"{key}_edges.csv"
    truth_path = source / "refNetwork.csv"
    expression_path = source / "ExpressionData.csv"
    for path in (fitted, oracle, truth_path, expression_path, *trees.values()):
        if not path.exists():
            raise FileNotFoundError(path)

    reference = pd.read_csv(truth_path)
    if not {"Gene1", "Gene2"}.issubset(reference):
        raise ValueError(f"{truth_path}: unexpected reference format")
    truth = set(zip(reference.Gene1.astype(str), reference.Gene2.astype(str)))
    truth = {(tf, gene) for tf, gene in truth if tf != gene}

    abduct = edge_frame(fitted)
    pairs = list(zip(abduct.regulator.astype(str), abduct.target.astype(str)))
    if any(tf == gene for tf, gene in pairs):
        raise ValueError(f"{key}: self-pair in evaluation universe")
    labels = np.asarray([int(pair in truth) for pair in pairs], dtype=int)
    if "reference_edge" in abduct and not np.array_equal(
            labels, abduct.reference_edge.to_numpy(dtype=int)):
        raise ValueError(f"{key}: saved truth labels differ from source network")
    if labels.sum() == 0 or labels.sum() == len(labels):
        raise ValueError(f"{key}: degenerate evaluation universe")
    indexed = pd.MultiIndex.from_tuples(pairs, names=["regulator", "target"])

    scores = {"AbductGRN-RNA": abduct.score.to_numpy(dtype=float)}
    for method, path in trees.items():
        baseline = edge_frame(path)
        other_pairs = list(zip(baseline.regulator.astype(str),
                               baseline.target.astype(str)))
        if set(other_pairs) != set(pairs):
            raise ValueError(f"{key}: {method} uses a different pair universe")
        mapped = baseline.set_index(["regulator", "target"]).score.reindex(indexed)
        scores[method] = mapped.to_numpy(dtype=float)
    oracle_frame = pd.read_csv(oracle)
    if not {"source", "target", "coef_mean"}.issubset(oracle_frame):
        raise ValueError(f"{oracle}: unexpected output format")
    oracle_frame["score"] = oracle_frame.coef_mean.abs()
    oracle_frame = oracle_frame.groupby(["source", "target"], sort=False).score.max()
    scores["CellOracle-allTF"] = oracle_frame.reindex(indexed).fillna(0).to_numpy()

    records = []
    for method in METHODS:
        values = scores[method]
        if not np.isfinite(values).all() or (values < 0).any():
            raise ValueError(f"{key}: invalid {method} scores")
        k, precision, recall, f1 = expected_topk(labels, values, fraction=.2)
        records.append({
            "family": family, "repeat": repeat, "method": method,
            "n_cells": 2000, "n_pairs": len(pairs), "n_positives": int(labels.sum()),
            "top_k": k, "prevalence": float(labels.mean()),
            "candidate_positive_recall": (
                float(abduct.loc[labels.astype(bool), "candidate"].mean())
                if method == "AbductGRN-RNA" else np.nan),
            "precision_at_k": precision, "recall_at_k": recall, "f1_at_k": f1,
            "f01_at_k": fbeta(precision, recall, .1),
            "ap": float(average_precision_score(labels, values)),
            "auroc": float(roc_auc_score(labels, values)),
        })
    provenance = {
        "family": family, "repeat": repeat, "reference_sha256": digest(truth_path),
        "expression_sha256": digest(expression_path),
        "abduct_prediction_sha256": digest(fitted),
        "genie3_prediction_sha256": digest(trees["GENIE3"]),
        "grnboost2_prediction_sha256": digest(trees["GRNBoost2"]),
        "celloracle_prediction_sha256": digest(oracle),
        "reference_labels_checked_against_saved_predictions": True,
    }
    return records, provenance


def main() -> None:
    version = json.loads(AUDIT.read_text(encoding="utf-8"))
    if version["matching_expressions"] != version["compared"] or (
            version["matching_truth"] != version["truth_compared"]):
        raise ValueError("official BEELINE v4 content audit did not pass")
    rows, provenance = [], []
    for family in ("GSD", "HSC"):
        for repeat in range(1, 11):
            batch, sources = one_run(family, repeat)
            rows.extend(batch)
            provenance.append(sources)
    frame = pd.DataFrame(rows)
    metrics = ("candidate_positive_recall", "precision_at_k", "recall_at_k",
               "f1_at_k", "f01_at_k", "ap", "auroc")
    summary = frame.groupby(["family", "method"], sort=False)[list(metrics)].agg(
        ["mean", "std"])
    summary.columns = [f"{metric}_{stat}" for metric, stat in summary.columns]
    summary = summary.reset_index()
    OUT.mkdir(parents=True, exist_ok=True)
    frame.to_csv(OUT / "per_run.csv", index=False)
    summary.to_csv(OUT / "summary.csv", index=False)
    (OUT / "manifest.json").write_text(json.dumps({
        "status": "frozen_predictions_rescored",
        "families": ["GSD", "HSC"], "replicates_per_family": 10,
        "methods": list(METHODS), "official_version_audit_sha256": digest(AUDIT),
        "evaluation_universe": "same external-TF x non-TF directed pairs per replicate",
        "truth": "BEELINE BoolODE generating network restricted to evaluated pairs",
        "operating_point": "ceil(20% * pairs), zero scores included, ties by expected TP",
        "important_limit": ("RNA-only AbductGRN core; BEELINE has no paired ATAC, "
                            "so the BMMC multiome-rescue variant cannot be run. "
                            "CellOracle-allTF uses an unrestricted TF prior, not "
                            "a genome-specific promoter motif prior."),
        "sources": provenance,
    }, indent=2), encoding="utf-8")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
