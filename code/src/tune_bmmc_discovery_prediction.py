"""Select spline dimension and group penalty from discovery RNA alone.

The structural reference and inference split are never read. This is a
screening-stage predictive criterion, not a guarantee of GRN edge accuracy.
"""

import argparse
import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

from heargrn.pipeline import Config, fit_additive, read_beeline_expression, split_indices


ROOT = Path("result/bmmc_full_benchmark")
OUT = ROOT / "abduct_score_tuning" / "discovery_prediction_tuning"
GRID = ((4, .05), (4, .1), (4, .25), (4, .5),
        (6, .05), (6, .1), (6, .25), (6, .5))
TARGET_QUANTILES = (0, .05, .1, .2, .3, .4, .5, .6, .7, .8, .9, .98)


def context_folder(context: str) -> Path:
    return ROOT / context.replace(" ", "_").replace("+", "plus")


def tune_context(context: str, manifest: dict) -> list[dict]:
    chosen = manifest["selection"][context]
    genes, _, x = read_beeline_expression(context_folder(context) / "input" / "ExpressionData.csv")
    lookup = {name: i for i, name in enumerate(genes)}
    regulators = [lookup[name] for name in chosen["tfs"] if name in lookup]
    targets = [lookup[name] for name in chosen["targets"] if name in lookup and name not in chosen["tfs"]]
    if len(regulators) != len(chosen["tfs"]) or not targets:
        raise ValueError(f"Input selection mismatch in {context}")
    base = Config(modules=3, lambda_ratio=.1, parent_expansion="screened",
                  edge_score_mode="gain_rank", nested_penalty_policy="shared_full")
    discovery, inference = split_indices(len(x), base.discovery_fraction, base.seed)
    assert not set(discovery) & set(inference)
    variance = x[discovery][:, targets].var(axis=0)
    order = np.argsort(-variance, kind="stable")
    ranks = [min(len(order) - 1, int(q * (len(order) - 1))) for q in TARGET_QUANTILES]
    response_ids = [targets[order[r]] for r in dict.fromkeys(ranks)
                    if variance[order[r]] > 1e-10]
    if len(response_ids) < 8:
        raise ValueError(f"Too few nonconstant response genes in {context}")
    rng = np.random.default_rng(base.seed + 7829)
    folds = np.array_split(rng.permutation(discovery), 2)
    records = []
    for basis_dim, lam in GRID:
        cfg = replace(base, basis_dim=basis_dim, lambda_ratio=lam)
        losses, selected_counts = [], []
        for fold in range(2):
            train, valid = folds[1 - fold], folds[fold]
            tf_variance = x[train][:, regulators].var(axis=0)
            ranked_regulators = sorted(range(len(regulators)),
                                       key=lambda j: (-tf_variance[j], genes[regulators[j]]))
            tf_ids = [regulators[j] for j in ranked_regulators[:20]]
            for target in response_ids:
                fit = fit_additive(x[train], x[train, target], tf_ids, cfg)
                mse = float(np.mean((x[valid, target] - fit.predict(x[valid])) ** 2))
                null = float(np.mean((x[valid, target] - x[train, target].mean()) ** 2))
                losses.append(mse / max(null, 1e-12))
                selected_counts.append(sum(fit.selected().values()))
        records.append({"cell_type": context, "basis_dim": basis_dim,
                        "lambda_ratio": lam, "mean_relative_mse": float(np.mean(losses)),
                        "median_relative_mse": float(np.median(losses)),
                        "mean_selected_tfs": float(np.mean(selected_counts)),
                        "cv_fits": len(losses), "tf_count_per_fit": min(20, len(regulators)),
                        "response_genes": [genes[j] for j in response_ids]})
        print(context, basis_dim, lam, f"relative_MSE={records[-1]['mean_relative_mse']:.6f}",
              flush=True)
    return records


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cell-type", action="append", help="May be repeated; default: all four")
    args = parser.parse_args()
    manifest = json.loads((ROOT / "full_benchmark_manifest.json").read_text())
    contexts = args.cell_type or sorted(manifest["selection"])
    if not set(contexts) <= set(manifest["selection"]):
        parser.error("Unknown cell type")
    OUT.mkdir(parents=True, exist_ok=True)
    for context in contexts:
        records = tune_context(context, manifest)
        group = context.replace(" ", "_").replace("+", "plus")
        pd.DataFrame(records).drop(columns=["response_genes"]).to_csv(
            OUT / f"{group}_grid.csv", index=False)
        best = min(records, key=lambda row: (row["mean_relative_mse"],
                                             row["basis_dim"], -row["lambda_ratio"]))
        details = {"cell_type": context, "objective": "two-fold D-only mean normalized prediction MSE",
                   "selected": {"basis_dim": best["basis_dim"],
                                "lambda_ratio": best["lambda_ratio"]},
                   "baseline": {"basis_dim": 4, "lambda_ratio": .1},
                   "reference_labels_used": False, "inference_cells_used": False,
                   "records": records}
        (OUT / f"{group}_selection.json").write_text(
            json.dumps(details, indent=2), encoding="utf-8")
        print("SELECTED", context, details["selected"], flush=True)


if __name__ == "__main__":
    main()
