"""D-only split-half stability and reconstruction for module counts.

No structural GRN reference or inference observations enter this diagnostic.
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score

from heargrn.pipeline import Config, make_modules, read_beeline_expression, split_indices


ROOT = Path("result/bmmc_full_benchmark")
OUT = ROOT / "abduct_score_tuning" / "module_count_diagnostic.csv"
COUNTS = (3, 8, 16, 32, 64)


def assignments(modules: list) -> dict[int, int]:
    return {gene: label for label, module in enumerate(modules)
            for gene in module.genes}


def reconstruction_ratio(modules: list, x_valid: np.ndarray) -> float:
    numerator, denominator = 0.0, 0.0
    for module in modules:
        block = (x_valid[:, module.genes] - module.mean) / module.scale
        score = block @ module.loading
        numerator += float(np.sum((block - score[:, None] * module.loading[None, :]) ** 2))
        denominator += float(np.sum(block ** 2))
    return numerator / max(denominator, 1e-12)


def main() -> None:
    manifest = json.loads((ROOT / "full_benchmark_manifest.json").read_text())
    rows = []
    for context in sorted(manifest["selection"]):
        group = context.replace(" ", "_").replace("+", "plus")
        genes, _, x = read_beeline_expression(ROOT / group / "input" / "ExpressionData.csv")
        lookup = {name: i for i, name in enumerate(genes)}
        tf_set = set(manifest["selection"][context]["tfs"])
        targets = [lookup[name] for name in manifest["selection"][context]["targets"]
                   if name in lookup and name not in tf_set]
        cfg = Config()
        discovery, _ = split_indices(len(x), cfg.discovery_fraction, cfg.seed)
        rng = np.random.default_rng(cfg.seed + 9481)
        halves = np.array_split(rng.permutation(discovery), 2)
        for count in COUNTS:
            first = make_modules(x[halves[0]], targets, count)
            second = make_modules(x[halves[1]], targets, count)
            labels1, labels2 = assignments(first), assignments(second)
            common = sorted(set(labels1) & set(labels2))
            ari = float(adjusted_rand_score([labels1[g] for g in common],
                                            [labels2[g] for g in common]))
            recon = float(np.mean((reconstruction_ratio(first, x[halves[1]]),
                                   reconstruction_ratio(second, x[halves[0]]))))
            rows.append({"cell_type": context, "requested_modules": count,
                         "actual_modules_half_1": len(first),
                         "actual_modules_half_2": len(second),
                         "common_target_genes": len(common),
                         "split_half_adjusted_rand": ari,
                         "heldout_reconstruction_ratio": recon})
            print(context, count, f"ARI={ari:.4f}", f"reconstruction={recon:.4f}", flush=True)
        pd.DataFrame(rows).to_csv(OUT, index=False)
    print(OUT)


if __name__ == "__main__":
    main()
