"""Compute within-prefix AUROC for all frozen BMMC and BEELINE benchmarks.

Top 20% is method-specific. This is a conditional ranking diagnostic, not
conventional AUROC over the shared evaluation universe. All frozen full-space
AUROC values are verified before new outputs are written.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import (auc, average_precision_score,
                             precision_recall_curve, roc_auc_score)

from benchmark_beeline_expanded import DATA, NEW_FITS, NEW_TREES, OLD_TREES, ORACLE, ROOT, read_edges


OUT = ROOT / "result" / "top20_auroc_all_2026-10-12"
BMMC = ROOT / "result" / "bmmc_full_benchmark"
BMMC_REF = ROOT / "result" / "bmmc_data_driven_panel" / "structural_reference_pairs.tsv"
BMMC_TUNED = BMMC / "abduct_score_tuning" / "abductgrn_multiome_rescue_m1_a05_b01"
BMMC_FROZEN = pd.read_csv(BMMC_TUNED / "full_method_score_table.csv")
BEELINE_FROZEN = pd.read_csv(ROOT / "result" / "beeline_expanded_truth_2026-10-07" / "per_run.csv")
METHODS = ("AbductGRN", "GENIE3", "GRNBoost2", "Pando", "FigR", "CellOracle")


def prefix_auc(labels: np.ndarray, scores: np.ndarray,
               regulators: np.ndarray, targets: np.ndarray) -> dict:
    k = max(1, int(np.ceil(.2 * len(labels))))
    # Fixed, label-blind tie order makes a strict K-edge prefix reproducible.
    order = np.lexsort((targets, regulators, -scores))
    take = order[:k]
    y = labels[take]
    ap, aupr = (pr_scores(y, scores[take]) if y.sum() > 0
                else (np.nan, np.nan))
    return {"top_k": k, "prefix_positive": int(y.sum()),
            "prefix_negative": int(k - y.sum()),
            "ap_top20": ap,
            "aupr_top20": aupr,
            "auroc_top20": (float(roc_auc_score(y, scores[take]))
                            if np.unique(y).size == 2 else np.nan)}


def check_full(actual: float, expected: float, tag: str) -> None:
    if not np.isclose(actual, expected, rtol=0, atol=1e-10):
        raise AssertionError(f"{tag}: full AUROC {actual} != frozen {expected}")


def pr_scores(labels: np.ndarray, scores: np.ndarray) -> tuple[float, float]:
    precision, recall, _ = precision_recall_curve(labels, scores)
    return (float(average_precision_score(labels, scores)),
            float(auc(recall, precision)))


def full_nonzero_binary(labels: np.ndarray, scores: np.ndarray) -> dict:
    """Full evaluation universe; a positive prediction has score strictly > 0."""
    if not np.isfinite(scores).all() or (scores < 0).any():
        raise AssertionError("Full-space binary scores must be finite and nonnegative")
    predicted = scores > 0
    n_true = int(labels.sum())
    n_pred = int(predicted.sum())
    tp = int(labels[predicted].sum())
    precision = tp / n_pred if n_pred else 0.0
    recall = tp / n_true if n_true else 0.0
    f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
    f01 = (1.01 * precision * recall / (.01 * precision + recall)
           if .01 * precision + recall else 0.0)
    return {"n_true_full": n_true, "n_pred_nonzero": n_pred,
            "tp_nonzero": tp, "precision_nonzero": precision,
            "recall_nonzero": recall, "f1_nonzero": f1,
            "f01_nonzero": f01}


def bmmc_rows() -> list[dict]:
    reference = pd.read_csv(BMMC_REF, sep="\t")
    old_scores = pd.read_csv(BMMC / "full_scored_pairs.csv",
                             usecols=["cell_type", "regulator", "target",
                                      "reference_status", "method", "score"])
    rows = []
    for context in ("CD14+ Mono", "CD4+ T activated", "CD4+ T naive",
                    "Naive CD20+ B"):
        group = reference.loc[reference.cell_type.eq(context)].copy()
        if group.duplicated(["regulator", "target"]).any():
            raise AssertionError(f"{context}: duplicate reference pairs")
        for method in METHODS:
            if method == "AbductGRN":
                folder = context.replace(" ", "_").replace("+", "plus")
                edges = pd.read_csv(BMMC / folder /
                    "abductgrn_multiome_rescue_m1_a05_b01" / "predicted_edges.csv",
                    usecols=["regulator", "target", "score"])
                merged = group.merge(edges, on=["regulator", "target"],
                                     how="left", validate="one_to_one")
                merged["score"] = merged.score.fillna(0)
            else:
                scores = old_scores.loc[
                    old_scores.cell_type.eq(context) & old_scores.method.eq(method)]
                merged = group.merge(scores[["regulator", "target", "score"]],
                                     on=["regulator", "target"], how="left",
                                     validate="one_to_one")
                if merged.score.isna().any():
                    raise AssertionError(f"{context} {method}: missing scored pairs")
            y = merged.reference_status.eq("structural_positive").to_numpy(int)
            s = merged.score.to_numpy(float)
            if not np.isfinite(s).all():
                raise AssertionError(f"{context} {method}: nonfinite scores")
            frozen = BMMC_FROZEN.loc[
                BMMC_FROZEN.cell_type.eq(context) &
                BMMC_FROZEN.method.eq("AbductGRN+MultiomeRescue" if
                                     method == "AbductGRN" else method)]
            if len(frozen) != 1:
                raise AssertionError(f"{context} {method}: frozen row count")
            full = float(roc_auc_score(y, s))
            check_full(full, float(frozen.iloc[0].roc_auc), f"{context} {method}")
            ap, aupr = pr_scores(y, s)
            if not np.isclose(ap, float(frozen.iloc[0].ap), rtol=0, atol=1e-10):
                raise AssertionError(f"{context} {method}: AP differs from frozen score")
            result = prefix_auc(y, s, merged.regulator.to_numpy(str),
                                merged.target.to_numpy(str))
            rows.append({"dataset": context, "method": method, "repeat": 0,
                         "n_pairs": len(y), "full_auroc_audited": full,
                         "ap_full_audited": ap, "aupr_full": aupr,
                         **full_nonzero_binary(y, s), **result})
    return rows


def beeline_rows() -> list[dict]:
    rows = []
    families = (("Curated", "GSD", 2000), ("Curated", "HSC", 2000),
                ("Curated", "mCAD", 2000), ("Curated", "VSC", 2000),
                *(( "Synthetic", family, 500) for family in
                  ("dyn-BF", "dyn-BFC", "dyn-CY", "dyn-LI", "dyn-LL", "dyn-TF")))
    for source, family, cells in families:
        for repeat in range(1, 11):
            tag = f"{family}-{cells}-{repeat}"
            key = f"{source}_{family}_{tag}"
            truth_frame = pd.read_csv(DATA / source / family / tag / "refNetwork.csv")
            truth = set(zip(truth_frame.Gene1.astype(str),
                            truth_frame.Gene2.astype(str)))
            if family == "GSD":
                fit = ROOT / "result" / "gsd_jaspar_30" / key
            elif family == "HSC":
                fit = ROOT / "result" / "hsc_jaspar_10" / key
            elif family == "dyn-BF":
                fit = ROOT / "result" / "dyn_bf_100_500" / key
            else:
                fit = NEW_FITS / key
            abduct = read_edges(fit / "predicted_edges.csv")
            pairs = list(zip(abduct.regulator.astype(str), abduct.target.astype(str)))
            idx = pd.MultiIndex.from_tuples(pairs, names=["regulator", "target"])
            labels = np.fromiter((int(pair in truth) for pair in pairs),
                                 dtype=int, count=len(pairs))
            tree = OLD_TREES / key if family in ("GSD", "HSC") else NEW_TREES / key
            scores = {"AbductGRN": abduct.score.to_numpy(float)}
            for method in ("GENIE3", "GRNBoost2"):
                edges = read_edges(tree / f"{method.lower()}_edges.csv")
                if set(zip(edges.regulator, edges.target)) != set(pairs):
                    raise AssertionError(f"{key} {method}: pair universe differs")
                scores[method] = edges.set_index(["regulator", "target"]).score.reindex(
                    idx).to_numpy(float)
            oracle_path = ORACLE / f"{key}_edges.csv"
            if family in ("GSD", "HSC") or oracle_path.exists():
                oracle = pd.read_csv(oracle_path)
                values = oracle.assign(score=oracle.coef_mean.abs()).groupby(
                    ["source", "target"], sort=False).score.max()
                scores["CellOracle"] = values.reindex(idx).fillna(0).to_numpy(float)
            for method, s in scores.items():
                frozen_name = ("AbductGRN-RNA" if method == "AbductGRN" else
                               "CellOracle-allTF" if method == "CellOracle" else method)
                frozen = BEELINE_FROZEN.loc[
                    BEELINE_FROZEN.network.eq(family) &
                    BEELINE_FROZEN.repeat.eq(repeat) &
                    BEELINE_FROZEN.method.eq(frozen_name)]
                if len(frozen) != 1:
                    raise AssertionError(f"{key} {method}: frozen row count")
                full = float(roc_auc_score(labels, s))
                check_full(full, float(frozen.iloc[0].auroc), f"{key} {method}")
                ap, aupr = pr_scores(labels, s)
                if not np.isclose(ap, float(frozen.iloc[0].ap),
                                  rtol=0, atol=1e-10):
                    raise AssertionError(f"{key} {method}: AP differs from frozen score")
                result = prefix_auc(labels, s, abduct.regulator.to_numpy(str),
                                    abduct.target.to_numpy(str))
                rows.append({"dataset": family, "method": method, "repeat": repeat,
                             "n_pairs": len(labels), "full_auroc_audited": full,
                             "ap_full_audited": ap, "aupr_full": aupr,
                             **full_nonzero_binary(labels, s), **result})
    return rows


def main() -> None:
    rows = bmmc_rows() + beeline_rows()
    per_run = pd.DataFrame(rows)
    undefined = per_run.loc[per_run.auroc_top20.isna(),
                            ["dataset", "method", "repeat", "prefix_positive",
                             "prefix_negative"]]
    summary = per_run.groupby(["dataset", "method"], sort=False).agg(
        auroc_top20_mean=("auroc_top20", "mean"),
        auroc_top20_sd=("auroc_top20", "std"),
        ap_top20_mean=("ap_top20", "mean"),
        ap_top20_sd=("ap_top20", "std"),
        aupr_top20_mean=("aupr_top20", "mean"),
        aupr_top20_sd=("aupr_top20", "std"),
        aupr_full_mean=("aupr_full", "mean"),
        aupr_full_sd=("aupr_full", "std"),
        n_true_full=("n_true_full", "first"),
        n_pred_nonzero_mean=("n_pred_nonzero", "mean"),
        n_pred_nonzero_sd=("n_pred_nonzero", "std"),
        tp_nonzero_mean=("tp_nonzero", "mean"),
        tp_nonzero_sd=("tp_nonzero", "std"),
        precision_nonzero_mean=("precision_nonzero", "mean"),
        precision_nonzero_sd=("precision_nonzero", "std"),
        recall_nonzero_mean=("recall_nonzero", "mean"),
        recall_nonzero_sd=("recall_nonzero", "std"),
        f1_nonzero_mean=("f1_nonzero", "mean"),
        f1_nonzero_sd=("f1_nonzero", "std"),
        f01_nonzero_mean=("f01_nonzero", "mean"),
        f01_nonzero_sd=("f01_nonzero", "std"),
        n_repeats=("repeat", "size"),
        n_pr_defined=("ap_top20", "count"),
        n_defined=("auroc_top20", "count"),
        prefix_positive_mean=("prefix_positive", "mean"),
        prefix_negative_mean=("prefix_negative", "mean")).reset_index()
    summary.auroc_top20_sd = summary.auroc_top20_sd.fillna(0)
    summary.ap_top20_sd = summary.ap_top20_sd.fillna(0)
    summary.aupr_top20_sd = summary.aupr_top20_sd.fillna(0)
    summary.aupr_full_sd = summary.aupr_full_sd.fillna(0)
    for col in summary.columns:
        if col.endswith("_nonzero_sd"):
            summary[col] = summary[col].fillna(0)
    OUT.mkdir(parents=True, exist_ok=True)
    per_run.to_csv(OUT / "per_run.csv", index=False)
    summary.to_csv(OUT / "summary.csv", index=False)
    undefined.to_csv(OUT / "undefined_prefix_auroc.csv", index=False)
    (OUT / "manifest.json").write_text(json.dumps({
        "metric": "within_method_top20_prefix_auroc",
        "selection": "ceil(0.2 * common evaluation pairs) highest scores per method",
        "tie_break": "regulator then target, alphabetical, label-blind",
        "full_auroc_verified_against_frozen_tables": True,
        "full_ap_verified_against_frozen_tables": True,
        "aupr_definition": "trapezoidal area under the precision-recall curve over all common evaluation pairs; distinct from average precision",
        "aupr_top20_definition": "trapezoidal area under the precision-recall curve within the method-specific top ceil(0.2*N) ranked pairs",
        "full_binary_definition": "all common evaluation pairs; predicted positive iff method score > 0; zero score is predicted negative; no top-K cutoff",
        "interpretation": "Conditional ranking within a method-selected subset; "
                          "not conventional full-space AUROC and not directly "
                          "comparable across methods with different selected pairs.",
        "predictions_refitted": False,
        "undefined_prefix_runs": undefined.to_dict("records"),
        "aggregation": "mean and sample SD over defined repeats only; n_defined is recorded"
    }, indent=2), encoding="utf-8")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
