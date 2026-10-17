"""Null simulation for the held-out predictive utility test, with fixed TF family.

This checks the implementation under IID Gaussian observations only. It does
not establish error control for clustered scRNA cells or adaptive test reuse.
"""

import argparse
import json
from pathlib import Path

import numpy as np

from heargrn.pipeline import Config, fit_additive, heldout_loss_test


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--repeats", type=int, default=200)
    parser.add_argument("--seed", type=int, default=83719)
    parser.add_argument("--output", type=Path, default=Path("result/followup/null_audit.json"))
    args = parser.parse_args()
    rng = np.random.default_rng(args.seed)
    cfg = Config(fit_iterations=100)
    pvalues = []
    for _ in range(args.repeats):
        x_train = rng.normal(size=(240, 1))
        y_train = rng.normal(size=240)
        x_test = rng.normal(size=(160, 1))
        y_test = rng.normal(size=160)
        full = fit_additive(x_train, y_train, [0], cfg)
        reduced = fit_additive(x_train, y_train, [], cfg)
        difference = (y_test - reduced.predict(x_test)) ** 2 - (
            y_test - full.predict(x_test)) ** 2
        pvalues.append(heldout_loss_test(difference)[2])
    p = np.asarray(pvalues)
    result = {"scenario": "fixed TF, IID Gaussian X and Y independent; fresh train/test per repeat",
              "repeats": args.repeats, "seed": args.seed,
              "nominal_alpha": 0.05, "empirical_rejection_rate": float(np.mean(p <= 0.05)),
              "p_value_quantiles": np.quantile(p, [0, .05, .25, .5, .75, .95, 1]).tolist(),
              "interpretation": "diagnostic only; does not verify clustered or selected-null control"}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
