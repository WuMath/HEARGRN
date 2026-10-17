"""Development diagnostic: D-only expression ranks for frozen BMMC candidate sets.

This script never feeds the structural reference to a score calculation.
The reference is used only after all score variants have been constructed.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.utils.extmath import randomized_svd

from heargrn.pipeline import read_beeline_expression, split_indices
from evaluate_abduct_full_variant import REF, ROOT, measure
from report_bmmc_per_cell_fbeta import fbeta


OUT = ROOT / "abduct_score_tuning" / "expression_prior_diagnostic.csv"


def standardized(x: np.ndarray) -> np.ndarray:
    centered = x - x.mean(axis=0)
    norms = np.linalg.norm(centered, axis=0)
    norms[norms < 1e-12] = np.inf
    return centered / norms


def ranks(values: np.ndarray) -> np.ndarray:
    return rankdata(values, method="average") / len(values)


def main() -> None:
    reference = pd.read_csv(REF, sep="\t")
    records = []
    for cell_type, group in reference.groupby("cell_type", sort=True):
        folder = ROOT / cell_type.replace(" ", "_").replace("+", "plus")
        genes, _, expression = read_beeline_expression(folder / "input" / "ExpressionData.csv")
        discovery, _ = split_indices(len(expression), 0.6, 20261006)
        names = {name: i for i, name in enumerate(genes)}
        original = pd.read_csv(folder / "abductgrn" / "predicted_edges.csv")
        regulator = original.regulator.map(names).to_numpy()
        target = original.target.map(names).to_numpy()
        x = standardized(expression[discovery])
        pearson = np.sum(x[:, regulator] * x[:, target], axis=0)
        ranked_x = rankdata(expression[discovery], axis=0)
        ranked_x = standardized(ranked_x)
        spearman = np.sum(ranked_x[:, regulator] * ranked_x[:, target], axis=0)
        # Remove broad within-context expression trends using D only.
        u, _, _ = randomized_svd(x, n_components=10, random_state=20261006)
        residual_correlations = {}
        for n_pcs in (3, 10):
            residual = standardized(x - u[:, :n_pcs] @ (u[:, :n_pcs].T @ x))
            residual_correlations[n_pcs] = np.sum(
                residual[:, regulator] * residual[:, target], axis=0
            )
        candidate = original.candidate.to_numpy(dtype=bool)
        original_score = original.score.to_numpy(dtype=float)
        # The variants are fixed before evaluating any cell type.
        variants = {
            "pearson_abs_all": np.abs(pearson),
            "pearson_abs_candidate": np.abs(pearson) * candidate,
            "pearson_positive_candidate": np.maximum(pearson, 0) * candidate,
            "spearman_abs_candidate": np.abs(spearman) * candidate,
            "spearman_positive_candidate": np.maximum(spearman, 0) * candidate,
        }
        for n_pcs, values in residual_correlations.items():
            variants[f"pc{n_pcs}_residual_abs_candidate"] = np.abs(values) * candidate
            variants[f"pc{n_pcs}_residual_positive_candidate"] = np.maximum(values, 0) * candidate
        nonzero = original_score > 0
        if nonzero.any():
            scored_rank = np.zeros(len(original))
            scored_rank[nonzero] = ranks(original_score[nonzero])
            for weight in (0.25, 0.5, 1.0):
                variants[f"gain_plus_{weight:g}_pearson"] = (
                    scored_rank + weight * ranks(np.abs(pearson)) * candidate
                )
            for n_pcs, values in residual_correlations.items():
                variants[f"gain_plus_0.25_pc{n_pcs}_abs"] = (
                    scored_rank + 0.25 * ranks(np.abs(values)) * candidate
                )
        for name, values in variants.items():
            scores = original[["regulator", "target", "candidate"]].copy()
            scores["score"] = values
            metrics = measure(group, scores)
            records.append({"cell_type": cell_type, "formula": name,
                            "ap": metrics["ap"], "precision_at_k": metrics["precision_at_k"],
                            "recall_at_k": metrics["recall_at_k"], "f1_at_k": metrics["f1_at_k"],
                            "f01_at_k": fbeta(metrics["precision_at_k"], metrics["recall_at_k"], 0.1),
                            "nonzero_scores": metrics["nonzero_scores"]})
        print(cell_type, "done", flush=True)
    result = pd.DataFrame(records)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(OUT, index=False)
    print(result.sort_values(["cell_type", "f1_at_k"], ascending=[True, False]).to_string(index=False))


if __name__ == "__main__":
    main()
