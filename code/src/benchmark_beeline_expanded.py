"""Score ten BEELINE generating-network families with a fixed top-20% budget.

Keep the previously frozen GSD/HSC predictions and score them with exactly the
same rule as the newly fitted mCAD/VSC and six synthetic dynamical networks.
The latter have synthetic g1,... names and therefore use all genes as possible
regulators, with self-pairs removed. Networks are never pooled for ranking.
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
DATA = next((path for path in (
    data_path('BEELINE-data/inputs'),
    data_path('BEELINE-data/inputs'),
) if path.exists()), data_path('BEELINE-data/inputs'))
OFFICIAL = next((path for path in (
    data_path('official_beeline_v4/extracted/BEELINE-data/inputs'),
    data_path('official_beeline_v4/extracted/BEELINE-data/inputs'),
) if path.exists()), data_path('official_beeline_v4/extracted/BEELINE-data/inputs'))
OUT = ROOT / "result" / "beeline_expanded_truth_2026-10-07"
OLD_TREES = ROOT / "result" / "followup_tree_baselines"
NEW_TREES = ROOT / "result" / "beeline_expanded_trees_2026-10-07"
NEW_FITS = ROOT / "result" / "beeline_expanded_2026-10-07"
ORACLE = ROOT / "result" / "gold_grn_classification" / "celloracle_all_tf_prior"
NETWORKS = (
    ("Curated", "GSD", 2000), ("Curated", "HSC", 2000),
    ("Curated", "mCAD", 2000), ("Curated", "VSC", 2000),
    *(("Synthetic", family, 500) for family in
      ("dyn-BF", "dyn-BFC", "dyn-CY", "dyn-LI", "dyn-LL", "dyn-TF")),
)


def digest(path: Path) -> str:
    sha = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1 << 20), b""):
            sha.update(block)
    return sha.hexdigest()


def fbeta(precision: float, recall: float, beta: float = .1) -> float:
    den = beta * beta * precision + recall
    return (1 + beta * beta) * precision * recall / den if den else 0.0


def read_edges(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(path)
    required = {"regulator", "target", "score"}
    if not required.issubset(frame):
        raise ValueError(f"{path}: missing {required - set(frame)}")
    if frame.duplicated(["regulator", "target"]).any():
        raise ValueError(f"{path}: duplicate directed pairs")
    return frame


def one_run(source: str, family: str, cells: int, repeat: int):
    tag = f"{family}-{cells}-{repeat}"
    key = f"{source}_{family}_{tag}"
    folder = DATA / source / family / tag
    truth_path = folder / "refNetwork.csv"
    expression_path = folder / "ExpressionData.csv"
    official_folder = (OFFICIAL / source / family / tag if source == "Curated"
                       else OFFICIAL / source / family / f"{family}-{cells}" / tag)
    official_expression = official_folder / "ExpressionData.csv"
    if digest(expression_path) != digest(official_expression):
        raise ValueError(f"{key}: local expression differs from official BEELINE v4")
    if family == "GSD":
        fit = ROOT / "result" / "gsd_jaspar_30" / key
    elif family == "HSC":
        fit = ROOT / "result" / "hsc_jaspar_10" / key
    elif family == "dyn-BF":
        fit = ROOT / "result" / "dyn_bf_100_500" / key
    else:
        fit = NEW_FITS / key
    fit_path = fit / "predicted_edges.csv"
    tree_dir = OLD_TREES / key if family in ("GSD", "HSC") else NEW_TREES / key
    paths = {"AbductGRN-RNA": fit_path,
             "GENIE3": tree_dir / "genie3_edges.csv",
             "GRNBoost2": tree_dir / "grnboost2_edges.csv"}
    if (ORACLE / f"{key}_edges.csv").exists():
        paths["CellOracle-allTF"] = ORACLE / f"{key}_edges.csv"
    for path in (*paths.values(), truth_path, expression_path):
        if not path.exists():
            raise FileNotFoundError(path)

    truth_frame = pd.read_csv(truth_path)
    if not {"Gene1", "Gene2"}.issubset(truth_frame):
        raise ValueError(f"{truth_path}: missing truth columns")
    truth = {(a, b) for a, b in zip(truth_frame.Gene1.astype(str),
                                     truth_frame.Gene2.astype(str)) if a != b}
    if source == "Synthetic":
        official_truth = pd.read_csv(official_folder / "GroundTruthNetwork.csv")
        official_pairs = {(a, b) for a, b in zip(
            official_truth.iloc[:, 0].astype(str), official_truth.iloc[:, 1].astype(str))
            if a != b}
        if truth != official_pairs:
            raise ValueError(f"{key}: local truth differs from official BEELINE v4")
    abduct = read_edges(fit_path)
    pairs = list(zip(abduct.regulator.astype(str), abduct.target.astype(str)))
    if any(a == b for a, b in pairs):
        raise ValueError(f"{key}: self-pair")
    labels = np.array([int(pair in truth) for pair in pairs], dtype=int)
    if not 0 < labels.sum() < len(labels):
        raise ValueError(f"{key}: degenerate truth restricted to evaluation pairs")
    if "reference_edge" in abduct and not np.array_equal(
            labels, abduct.reference_edge.to_numpy(dtype=int)):
        raise ValueError(f"{key}: fitted truth labels disagree with source")
    indexed = pd.MultiIndex.from_tuples(pairs, names=["regulator", "target"])
    scores = {"AbductGRN-RNA": abduct.score.to_numpy(dtype=float)}
    for method in ("GENIE3", "GRNBoost2"):
        frame = read_edges(paths[method])
        other_pairs = list(zip(frame.regulator.astype(str), frame.target.astype(str)))
        if set(other_pairs) != set(pairs):
            raise ValueError(f"{key}: {method} pair universe differs")
        scores[method] = frame.set_index(["regulator", "target"]).score.reindex(
            indexed).to_numpy(dtype=float)
    if "CellOracle-allTF" in paths:
        frame = pd.read_csv(paths["CellOracle-allTF"])
        if not {"source", "target", "coef_mean"}.issubset(frame):
            raise ValueError(f"{key}: invalid CellOracle schema")
        oracle = frame.assign(score=frame.coef_mean.abs()).groupby(
            ["source", "target"], sort=False).score.max()
        scores["CellOracle-allTF"] = oracle.reindex(indexed).fillna(0).to_numpy()

    records = []
    for method, values in scores.items():
        if not np.isfinite(values).all() or (values < 0).any():
            raise ValueError(f"{key}: nonfinite or negative {method} score")
        k, precision, recall, f1 = expected_topk(labels, values, fraction=.2)
        records.append({
            "source": source, "network": family, "n_cells": cells,
            "repeat": repeat, "method": method, "n_pairs": len(pairs),
            "n_positives": int(labels.sum()), "prevalence": labels.mean(),
            "top_k": k, "candidate_positive_recall": (
                abduct.loc[labels.astype(bool), "candidate"].mean()
                if method == "AbductGRN-RNA" else np.nan),
            "precision_at_k": precision, "recall_at_k": recall, "f1_at_k": f1,
            "f01_at_k": fbeta(precision, recall),
            "ap": average_precision_score(labels, values),
            "auroc": roc_auc_score(labels, values),
        })
    provenance = {
        "key": key, "truth_sha256": digest(truth_path),
        "expression_sha256": digest(expression_path),
        "official_expression_sha256": digest(official_expression),
        "official_synthetic_truth_checked": source == "Synthetic",
        "prediction_sha256": {method: digest(path) for method, path in paths.items()},
        "pair_policy": ("JASPAR motif TF x non-TF target" if source == "Curated"
                        else "all observed genes as regulators and targets; no self-pairs"),
    }
    return records, provenance


def main() -> None:
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--families', nargs='+', choices=[f for _, f, _ in NETWORKS])
    args = parser.parse_args()
    networks = [entry for entry in NETWORKS if args.families is None or entry[1] in args.families]
    for source, family, cells in networks:
        oracle_paths = [ORACLE / f"{source}_{family}_{family}-{cells}-{repeat}_edges.csv"
                        for repeat in range(1, 11)]
        n_oracle = sum(path.exists() for path in oracle_paths)
        if n_oracle not in (0, 10):
            raise RuntimeError(f"{family} CellOracle has only {n_oracle}/10 repeats; refusing partial benchmark")
    rows, sources = [], []
    for source, family, cells in networks:
        for repeat in range(1, 11):
            records, provenance = one_run(source, family, cells, repeat)
            rows.extend(records)
            sources.append(provenance)
    runs = pd.DataFrame(rows)
    metrics = ["candidate_positive_recall", "precision_at_k", "recall_at_k",
               "f1_at_k", "f01_at_k", "ap", "auroc"]
    summary = runs.groupby(["source", "network", "n_cells", "method"],
                           sort=False)[metrics].agg(["mean", "std"])
    summary.columns = [f"{m}_{stat}" for m, stat in summary.columns]
    summary = summary.reset_index()
    OUT.mkdir(parents=True, exist_ok=True)
    runs.to_csv(OUT / "per_run.csv", index=False)
    summary.to_csv(OUT / "summary.csv", index=False)
    (OUT / "manifest.json").write_text(json.dumps({
        "status": "complete_truth_rescoring_of_frozen_predictions",
        "networks": [f for _, f, _ in networks],
        "replicates_per_network": 10,
        "budget": "ceil(0.2 * evaluated directed pairs); zeros included; boundary ties expected TP",
        "evaluation_note": "Curated and synthetic networks use different independent regulator policies; do not pool networks.",
        "official_data_audit": "All selected expression files match BEELINE v4 byte for byte; synthetic truth edges match v4 GroundTruthNetwork.csv.",
        "sources": sources,
    }, indent=2), encoding="utf-8")
    print(summary[["network", "method", "f1_at_k_mean", "f01_at_k_mean",
                   "ap_mean", "auroc_mean"]].to_string(index=False))


if __name__ == "__main__":
    main()
