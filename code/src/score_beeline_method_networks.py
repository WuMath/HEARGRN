"""Evaluate final BEELINE edge sets with explicit method-specific extraction.

No truth labels enter edge selection. Tree methods have no package-native binary
cutoff; this analysis defines an above-equal-share importance rule per target.
CellOracle follows its documented p<0.001 filter (the top-2000 cap is inactive
for these small networks). AbductGRN uses its own Supported state.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from benchmark_beeline_expanded import (DATA, NETWORKS, NEW_FITS, NEW_TREES,
                                        OLD_TREES, ORACLE, ROOT, read_edges)


OUT = ROOT / "result" / "beeline_method_networks_2026-10-13"
METHODS = ("AbductGRN", "GENIE3", "GRNBoost2", "CellOracle")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def fit_folder(family: str, key: str) -> Path:
    if family == "GSD":
        return ROOT / "result" / "gsd_jaspar_30" / key
    if family == "HSC":
        return ROOT / "result" / "hsc_jaspar_10" / key
    if family == "dyn-BF":
        return ROOT / "result" / "dyn_bf_100_500" / key
    return NEW_FITS / key


def tree_selection(scores: np.ndarray, targets: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Select importance strictly above the equal-share mean for each target."""
    selected = np.zeros(len(scores), dtype=bool)
    thresholds = np.zeros(len(scores), dtype=float)
    for target in np.unique(targets):
        where = np.flatnonzero(targets == target)
        mean = float(np.mean(scores[where]))
        thresholds[where] = mean
        selected[where] = scores[where] > mean + 1e-12
    return selected, thresholds


def classification(labels: np.ndarray, selected: np.ndarray) -> dict:
    if labels.shape != selected.shape or not 0 < labels.sum() < len(labels):
        raise AssertionError("Invalid pair universe or truth labels")
    tp = int(np.sum((labels == 1) & selected))
    fp = int(np.sum((labels == 0) & selected))
    fn = int(np.sum((labels == 1) & ~selected))
    tn = int(np.sum((labels == 0) & ~selected))
    precision = tp / (tp + fp) if tp + fp else 0.0
    recall = tp / (tp + fn)
    f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
    f01 = (1.01 * precision * recall / (.01 * precision + recall)
           if .01 * precision + recall else 0.0)
    return dict(n_pairs=len(labels), n_positives=int(labels.sum()),
                n_selected=int(selected.sum()), tp=tp, fp=fp, fn=fn, tn=tn,
                precision=precision, recall=recall, f1=f1, f01=f01)


def one_run(source: str, family: str, cells: int, repeat: int):
    key = f"{source}_{family}_{family}-{cells}-{repeat}"
    truth_path = DATA / source / family / f"{family}-{cells}-{repeat}" / "refNetwork.csv"
    truth_frame = pd.read_csv(truth_path)
    truth = set(zip(truth_frame.Gene1.astype(str), truth_frame.Gene2.astype(str)))
    fit_path = fit_folder(family, key) / "predicted_edges.csv"
    abduct = read_edges(fit_path)
    if "state" not in abduct or "reference_edge" not in abduct:
        raise AssertionError(f"{fit_path}: missing state or reference label")
    pairs = pd.MultiIndex.from_frame(abduct[["regulator", "target"]])
    regulators = abduct.regulator.to_numpy(str)
    targets = abduct.target.to_numpy(str)
    labels = np.array([int(pair in truth) for pair in pairs], dtype=int)
    if not np.array_equal(labels, abduct.reference_edge.to_numpy(int)):
        raise AssertionError(f"{key}: saved reference labels disagree")
    if np.any(regulators == targets):
        raise AssertionError(f"{key}: self edge in evaluation space")

    selected = {"AbductGRN": abduct.state.eq("Supported").to_numpy(bool)}
    weights = {"AbductGRN": abduct.score.to_numpy(float)}
    thresholds = {"AbductGRN": np.full(len(labels), np.nan)}
    tree_dir = OLD_TREES / key if family in ("GSD", "HSC") else NEW_TREES / key
    sources = {"AbductGRN": sha256(fit_path)}
    for method in ("GENIE3", "GRNBoost2"):
        path = tree_dir / f"{method.lower()}_edges.csv"
        edges = read_edges(path)
        if set(zip(edges.regulator, edges.target)) != set(pairs):
            raise AssertionError(f"{key} {method}: incompatible pair universe")
        scores = edges.set_index(["regulator", "target"]).score.reindex(pairs).to_numpy(float)
        if not np.isfinite(scores).all() or (scores < 0).any():
            raise AssertionError(f"{key} {method}: invalid scores")
        selected[method], thresholds[method] = tree_selection(scores, targets)
        weights[method] = scores
        sources[method] = sha256(path)

    oracle_path = ORACLE / f"{key}_edges.csv"
    oracle = pd.read_csv(oracle_path)
    if not {"source", "target", "coef_mean", "p"}.issubset(oracle):
        raise AssertionError(f"{oracle_path}: missing CellOracle fields")
    if oracle.duplicated(["source", "target"]).any():
        raise AssertionError(f"{oracle_path}: duplicate CellOracle edges")
    lookup = oracle.set_index(["source", "target"])
    pvalues = lookup.p.reindex(pairs).to_numpy(float)
    coefficients = lookup.coef_mean.abs().reindex(pairs).fillna(0).to_numpy(float)
    if np.any((pvalues < 0) | (pvalues > 1)):
        raise AssertionError(f"{oracle_path}: invalid p values")
    if len(oracle) > 2000:
        raise AssertionError(f"{oracle_path}: CellOracle top-2000 cap requires explicit handling")
    selected["CellOracle"] = (pvalues < .001) & (coefficients > 0)
    weights["CellOracle"] = coefficients
    thresholds["CellOracle"] = np.full(len(labels), .001)
    sources["CellOracle"] = sha256(oracle_path)

    scores = []
    edge_records = []
    for method in METHODS:
        scores.append(dict(dataset=family, source=source, repeat=repeat,
                           method=method, **classification(labels, selected[method])))
        for regulator, target, label, weight, threshold, keep in zip(
                regulators, targets, labels, weights[method],
                thresholds[method], selected[method]):
            edge_records.append(dict(dataset=family, repeat=repeat, method=method,
                                     regulator=regulator, target=target,
                                     label=int(label), score=float(weight),
                                     selection_threshold=float(threshold),
                                     selected=int(keep)))
    return scores, edge_records, dict(key=key, truth_sha256=sha256(truth_path),
                                      prediction_sha256=sources)


def main() -> None:
    all_scores, all_edges, provenance = [], [], []
    for source, family, cells in NETWORKS:
        for repeat in range(1, 11):
            scores, edges, source_record = one_run(source, family, cells, repeat)
            all_scores.extend(scores)
            all_edges.extend(edges)
            provenance.append(source_record)
    per_run = pd.DataFrame(all_scores)
    if len(per_run) != 400 or per_run.duplicated(["dataset", "repeat", "method"]).any():
        raise AssertionError("Incomplete ten-network, ten-repeat, four-method inventory")
    metrics = ["n_selected", "tp", "fp", "fn", "tn", "precision", "recall", "f1", "f01"]
    summary = per_run.groupby(["dataset", "method"], sort=False)[metrics].agg(["mean", "std"])
    summary.columns = [f"{metric}_{stat}" for metric, stat in summary.columns]
    summary = summary.reset_index()
    counts = per_run.groupby(["dataset", "method"], sort=False)[["n_pairs", "n_positives"]].first().reset_index()
    summary = counts.merge(summary, on=["dataset", "method"], validate="one_to_one")
    OUT.mkdir(parents=True, exist_ok=True)
    per_run.to_csv(OUT / "per_run.csv", index=False)
    summary.to_csv(OUT / "summary.csv", index=False)
    edge_frame = pd.DataFrame(all_edges)
    edge_frame.to_csv(OUT / "selected_edges.csv", index=False)
    sensitivity = []
    tree_edges = edge_frame.loc[edge_frame.method.isin(("GENIE3", "GRNBoost2"))]
    for (dataset, repeat, method), group in tree_edges.groupby(
            ["dataset", "repeat", "method"], sort=False):
        labels = group.label.to_numpy(int)
        scores = group.score.to_numpy(float)
        means = group.selection_threshold.to_numpy(float)
        for factor in (.75, 1., 1.25):
            selection = scores > factor * means + 1e-12
            sensitivity.append(dict(dataset=dataset, repeat=repeat, method=method,
                                    threshold_factor=factor,
                                    **classification(labels, selection)))
    sensitivity_frame = pd.DataFrame(sensitivity)
    sensitivity_frame.to_csv(OUT / "tree_threshold_sensitivity_per_run.csv", index=False)
    sensitivity_summary = sensitivity_frame.groupby(
        ["dataset", "method", "threshold_factor"], sort=False
    )[["n_selected", "precision", "recall", "f1", "f01"]].agg(["mean", "std"])
    sensitivity_summary.columns = [f"{metric}_{stat}" for metric, stat in sensitivity_summary.columns]
    sensitivity_summary.reset_index().to_csv(
        OUT / "tree_threshold_sensitivity_summary.csv", index=False)
    (OUT / "manifest.json").write_text(json.dumps({
        "status": "method_specific_network_extraction_from_frozen_predictions",
        "selection_uses_truth_labels": False,
        "AbductGRN": "state == Supported",
        "GENIE3_GRNBoost2": "for each target, importance > mean importance among eligible regulators; an analysis-defined equal-share threshold, not a native significance cutoff",
        "CellOracle": "p < 0.001 and abs(coef_mean) > 0; documented top-2000 cap is inactive in these networks",
        "evaluation": "all eligible directed pairs; zeros and unselected edges count as predicted negatives",
        "aggregation": "per-repeat metrics then mean and sample standard deviation over ten repeats",
        "sensitivity": "tree importance thresholds at 0.75, 1.0, and 1.25 times the per-target equal-share mean are saved separately; 1.0 is the prespecified main table rule",
        "provenance": provenance,
    }, indent=2), encoding="utf-8")
    print(summary[["dataset", "method", "n_selected_mean", "precision_mean",
                   "recall_mean", "f1_mean", "f01_mean"]].to_string(index=False))


if __name__ == "__main__":
    main()
