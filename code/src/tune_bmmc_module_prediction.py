"""Tune module count and TF penalty using discovery-only module prediction."""

import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

from heargrn.pipeline import (Config, fit_additive, make_modules,
                                read_beeline_expression, split_indices)


ROOT = Path("result/bmmc_full_benchmark")
OUT = ROOT / "abduct_score_tuning" / "module_prediction_tuning.csv"
MODULE_COUNTS = (3, 8, 16, 32)
LAMBDA_RATIOS = (.1, .25, .5)


def main() -> None:
    manifest = json.loads((ROOT / "full_benchmark_manifest.json").read_text())
    rows = []
    for context in sorted(manifest["selection"]):
        folder = ROOT / context.replace(" ", "_").replace("+", "plus") / "input"
        genes, _, x = read_beeline_expression(folder / "ExpressionData.csv")
        lookup = {name: i for i, name in enumerate(genes)}
        chosen = manifest["selection"][context]
        regulators = [lookup[name] for name in chosen["tfs"]]
        targets = [lookup[name] for name in chosen["targets"] if name not in chosen["tfs"]]
        base = Config(basis_dim=4)
        discovery, inference = split_indices(len(x), base.discovery_fraction, base.seed)
        assert not set(discovery) & set(inference)
        rng = np.random.default_rng(base.seed + 9481)
        halves = np.array_split(rng.permutation(discovery), 2)
        for count in MODULE_COUNTS:
            folds = []
            for fold in range(2):
                train, valid = halves[1 - fold], halves[fold]
                modules = make_modules(x[train], targets, count)
                variance = x[train][:, regulators].var(axis=0)
                rank = sorted(range(len(regulators)),
                              key=lambda j: (-variance[j], genes[regulators[j]]))[:20]
                tf_ids = [regulators[j] for j in rank]
                folds.append((train, valid, modules, tf_ids))
            for lam in LAMBDA_RATIOS:
                cfg = replace(base, lambda_ratio=lam)
                losses, selected = [], []
                for train, valid, modules, tf_ids in folds:
                    for module in modules:
                        y_train, y_valid = module.project(x[train]), module.project(x[valid])
                        fit = fit_additive(x[train], y_train, tf_ids, cfg)
                        mse = float(np.mean((y_valid - fit.predict(x[valid])) ** 2))
                        null = float(np.mean((y_valid - y_train.mean()) ** 2))
                        losses.append(mse / max(null, 1e-12))
                        selected.append(sum(fit.selected().values()))
                rows.append({"cell_type": context, "module_count": count,
                             "basis_dim": 4, "lambda_ratio": lam,
                             "mean_relative_mse": float(np.mean(losses)),
                             "median_relative_mse": float(np.median(losses)),
                             "fraction_beating_null": float(np.mean(np.array(losses) < 1)),
                             "mean_selected_tfs": float(np.mean(selected)),
                             "module_fits": len(losses)})
                print(context, count, lam, f"MSE={rows[-1]['mean_relative_mse']:.5f}",
                      flush=True)
            pd.DataFrame(rows).to_csv(OUT, index=False)
    print(OUT)


if __name__ == "__main__":
    main()
