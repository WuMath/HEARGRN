"""Independently verify fixed-budget and AUROC metrics for the displayed BEELINE networks."""

from __future__ import annotations

from math import ceil

import numpy as np
import pandas as pd

from benchmark_beeline_expanded import DATA, NEW_FITS, NEW_TREES, OLD_TREES, ORACLE, OUT, ROOT


def manual_metrics(y: np.ndarray, score: np.ndarray) -> tuple[float, float, float]:
    positives = score[y == 1]
    negatives = score[y == 0]
    auc = ((positives[:, None] > negatives[None, :]).sum()
           + 0.5 * (positives[:, None] == negatives[None, :]).sum())
    auc /= len(positives) * len(negatives)
    top_k = ceil(0.2 * len(y))
    expected_tp = 0.0
    selected = 0
    for value in sorted(set(score), reverse=True):
        block = score == value
        take = min(top_k - selected, int(block.sum()))
        expected_tp += take * y[block].mean()
        selected += take
        if selected == top_k:
            break
    precision = expected_tp / top_k
    recall = expected_tp / int(y.sum())
    f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
    return precision, f1, auc


def audit() -> None:
    stored = pd.read_csv(OUT / "per_run.csv")
    checks = []
    for family, source, cells in (("GSD", "Curated", 2000),
                                  ("HSC", "Curated", 2000),
                                  ("dyn-CY", "Synthetic", 500)):
        for repeat in range(1, 11):
            key = f"{source}_{family}_{family}-{cells}-{repeat}"
            folder = DATA / source / family / f"{family}-{cells}-{repeat}"
            truth_frame = pd.read_csv(folder / "refNetwork.csv")
            truth = set(zip(truth_frame.Gene1.astype(str), truth_frame.Gene2.astype(str)))
            fit_dir = (ROOT / "result" / "gsd_jaspar_30" if family == "GSD" else
                       ROOT / "result" / "hsc_jaspar_10" if family == "HSC" else NEW_FITS)
            abduct = pd.read_csv(fit_dir / key / "predicted_edges.csv")
            pairs = list(zip(abduct.regulator.astype(str), abduct.target.astype(str)))
            y = np.array([int(pair in truth) for pair in pairs])
            tree_dir = OLD_TREES if family in ("GSD", "HSC") else NEW_TREES
            scores = {"AbductGRN-RNA": abduct.score.to_numpy(float)}
            for method, filename in (("GENIE3", "genie3_edges.csv"),
                                     ("GRNBoost2", "grnboost2_edges.csv")):
                frame = pd.read_csv(tree_dir / key / filename)
                lookup = frame.set_index(["regulator", "target"]).score
                scores[method] = lookup.reindex(pairs).to_numpy(float)
            oracle = pd.read_csv(ORACLE / f"{key}_edges.csv")
            lookup = oracle.assign(score=oracle.coef_mean.abs()).groupby(
                ["source", "target"]).score.max()
            scores["CellOracle-allTF"] = lookup.reindex(pairs).fillna(0).to_numpy(float)
            for method, score in scores.items():
                precision, f1, auc = manual_metrics(y, score)
                row = stored[(stored.network == family) & (stored.repeat == repeat)
                             & (stored.method == method)]
                if len(row) != 1:
                    raise AssertionError((family, repeat, method, len(row)))
                row = row.iloc[0]
                for name, actual in (("precision_at_k", precision), ("f1_at_k", f1),
                                     ("auroc", auc)):
                    if not np.isclose(row[name], actual, atol=1e-12):
                        raise AssertionError((family, repeat, method, name, row[name], actual))
                checks.append((family, method, f1, auc, int((score > 0).sum()),
                               int(((score == 0) & (y == 1)).sum()),
                               int(((score == 0) & (y == 0)).sum())))
    audit_frame = pd.DataFrame(checks, columns=["network", "method", "f1", "auroc",
                                                 "nonzero", "zero_positives", "zero_negatives"])
    print(f"Verified {len(audit_frame)} per-repeat method scores against independent formulas")
    print(audit_frame.groupby(["network", "method"], sort=False).mean().round(4).to_string())


if __name__ == "__main__":
    audit()
