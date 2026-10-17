"""D-only multivariable ridge edge scores; exploratory frozen-panel diagnostic."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from heargrn.pipeline import read_beeline_expression, split_indices
from evaluate_abduct_full_variant import REF, ROOT, measure
from report_bmmc_per_cell_fbeta import fbeta


OUT = ROOT / "abduct_score_tuning" / "ridge_prior_diagnostic.csv"


def standardize(data: np.ndarray) -> np.ndarray:
    centered = data - data.mean(axis=0)
    scale = centered.std(axis=0, ddof=1)
    scale[scale < 1e-10] = np.inf
    return centered / scale


def rank_nonzero(values: np.ndarray) -> np.ndarray:
    answer = np.zeros(len(values))
    active = values > 0
    if active.any():
        answer[active] = rankdata(values[active], method="average") / active.sum()
    return answer


def main() -> None:
    reference = pd.read_csv(REF, sep="\t")
    records = []
    for cell_type, group in reference.groupby("cell_type", sort=True):
        folder = ROOT / cell_type.replace(" ", "_").replace("+", "plus")
        genes, _, expression = read_beeline_expression(folder / "input" / "ExpressionData.csv")
        discovery, _ = split_indices(len(expression), .6, 20261006)
        original = pd.read_csv(folder / "abductgrn" / "predicted_edges.csv")
        names = {name: i for i, name in enumerate(genes)}
        tfs = sorted(original.regulator.unique())
        targets = sorted(original.target.unique())
        tf_idx = np.asarray([names[name] for name in tfs])
        target_idx = np.asarray([names[name] for name in targets])
        tf_pos = {name: i for i, name in enumerate(tfs)}
        target_pos = {name: i for i, name in enumerate(targets)}
        edge_tf = original.regulator.map(tf_pos).to_numpy()
        edge_target = original.target.map(target_pos).to_numpy()
        x = standardize(expression[discovery][:, tf_idx])
        y = standardize(expression[discovery][:, target_idx])
        gram = x.T @ x / len(x)
        cross = x.T @ y / len(x)
        candidate = original.candidate.to_numpy(dtype=bool)
        original_rank = rank_nonzero(original.score.to_numpy(dtype=float))
        variants = {}
        for alpha in (.1, 1.0, 10.0):
            beta = np.linalg.solve(gram + alpha * np.eye(len(tfs)), cross)
            edge_beta = beta[edge_tf, edge_target]
            abs_beta = np.abs(edge_beta)
            variants[f"ridge_{alpha:g}_abs_candidate"] = abs_beta * candidate
            variants[f"ridge_{alpha:g}_positive_candidate"] = np.maximum(edge_beta, 0) * candidate
            variants[f"ridge_{alpha:g}_abs_all"] = abs_beta
            variants[f"gain_plus_ridge_{alpha:g}_025"] = (
                original_rank + .25 * rankdata(abs_beta, method="average") / len(abs_beta) * candidate
            )
        for name, values in variants.items():
            scores = original[["regulator", "target", "candidate"]].copy()
            scores["score"] = values
            metrics = measure(group, scores)
            records.append({"cell_type": cell_type, "formula": name,
                            "ap": metrics["ap"], "precision_at_k": metrics["precision_at_k"],
                            "recall_at_k": metrics["recall_at_k"], "f1_at_k": metrics["f1_at_k"],
                            "f01_at_k": fbeta(metrics["precision_at_k"], metrics["recall_at_k"], .1),
                            "nonzero_scores": metrics["nonzero_scores"]})
        print(cell_type, "done", flush=True)
    result = pd.DataFrame(records)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(OUT, index=False)


if __name__ == "__main__":
    main()
