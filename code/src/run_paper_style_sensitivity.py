"""Expression-only tuning and BEELINE cell-count sensitivity.

This is an exploratory study. Network truth is accessed only after each fit
has written its predictions, but these BEELINE families were inspected before.
"""

from __future__ import annotations

from heargrn.paths import data_path, cellline_path

import argparse
import csv
import json
from dataclasses import replace
from pathlib import Path

import numpy as np

from heargrn.pipeline import (Config, fit_additive, jaspar_tf_names,
                                read_beeline_expression, run_dataset, split_indices)


DATA = data_path('BEELINE-data/inputs/Curated')
JASPAR = data_path('JASPAR2026_CORE_vertebrates_non-redundant_pfms.meme')
GRID = [(4, 0.10), (4, 0.25), (4, 0.50), (6, 0.10), (6, 0.25), (6, 0.50)]


def tune_on_discovery(x: np.ndarray, genes: list[str], tf_names: set[str],
                      cfg: Config) -> tuple[Config, list[dict]]:
    """Choose spline dimension and penalty by two-fold D-only prediction error."""
    d, _ = split_indices(len(x), cfg.discovery_fraction, cfg.seed)
    regulators = [j for j, name in enumerate(genes) if name.upper() in tf_names]
    targets = [j for j, name in enumerate(genes)
               if name.upper() not in tf_names and not name.upper().startswith("ERCC-")]
    if not regulators or not targets:
        raise ValueError("independent TF annotation yields empty regulator/target set")
    variance = x[d].var(axis=0)
    if len(genes) > 40:
        regulators = sorted(regulators, key=lambda j: (-variance[j], genes[j]))[:cfg.max_real_tfs]
        targets = sorted(targets, key=lambda j: (-variance[j], genes[j]))[:cfg.max_real_targets]
    targets = sorted(targets, key=lambda j: (-variance[j], genes[j]))[:5]
    rng = np.random.default_rng(cfg.seed + 7829)
    folds = np.array_split(rng.permutation(d), 2)
    records = []
    for basis_dim, lam in GRID:
        option = replace(cfg, basis_dim=basis_dim, lambda_ratio=lam)
        losses = []
        for target in targets:
            for f in range(2):
                train, valid = folds[1 - f], folds[f]
                fit = fit_additive(x[train], x[train, target], regulators, option)
                mse = np.mean((x[valid, target] - fit.predict(x[valid])) ** 2)
                null_mse = np.mean((x[valid, target] - x[train, target].mean()) ** 2)
                losses.append(float(mse / max(null_mse, 1e-12)))
        records.append({"basis_dim": basis_dim, "lambda_ratio": lam,
                        "mean_relative_mse": float(np.mean(losses)),
                        "fold_target_losses": losses})
    best = min(records, key=lambda row: (row["mean_relative_mse"],
                                         row["basis_dim"], -row["lambda_ratio"]))
    return replace(cfg, basis_dim=best["basis_dim"],
                   lambda_ratio=best["lambda_ratio"]), records


def write_subset(source: Path, destination: Path, keep: np.ndarray,
                 genes: list[str], cells: list[str], x: np.ndarray) -> None:
    destination.mkdir(parents=True, exist_ok=True)
    with (destination / "ExpressionData.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["Gene", *(cells[i] for i in keep)])
        for j, gene in enumerate(genes):
            writer.writerow([gene, *(format(value, ".17g") for value in x[keep, j])])
    # The evaluation reference is copied verbatim and never passed to the tuner.
    (destination / "refNetwork.csv").write_bytes((source / "refNetwork.csv").read_bytes())


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path,
                        default=Path("result/paper_style_sensitivity"))
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--fractions", type=float, nargs="+", default=[0.25, 0.5, 1.0])
    args = parser.parse_args()
    if args.repeats < 1 or args.repeats > 10 or not all(0 < f <= 1 for f in args.fractions):
        parser.error("repeats must be in 1..10 and fractions in (0,1]")
    tf_names = jaspar_tf_names(JASPAR)
    base = replace(Config(), calibration_fraction=0.25)
    output = args.output
    output.mkdir(parents=True, exist_ok=True)
    rows = []
    for family in ("GSD", "HSC"):
        for repeat in range(1, args.repeats + 1):
            name = f"{family}-2000-{repeat}"
            source = DATA / family / name
            genes, cells, x = read_beeline_expression(source / "ExpressionData.csv")
            order = np.random.default_rng(base.seed + repeat * 101 + (0 if family == "GSD" else 10000)).permutation(len(cells))
            for fraction in args.fractions:
                keep = np.sort(order[:round(len(cells) * fraction)])
                tag = f"{name}-n{len(keep)}"
                staged = output / "input_subsets" / tag
                write_subset(source, staged, keep, genes, cells, x)
                tuned, cv = tune_on_discovery(x[keep], genes, tf_names, base)
                (output / "tuning").mkdir(exist_ok=True)
                (output / "tuning" / f"{tag}.json").write_text(
                    json.dumps({"dataset": tag, "selection_basis": "D-only two-fold normalized prediction MSE",
                                "grid": cv, "selected": {"basis_dim": tuned.basis_dim,
                                                           "lambda_ratio": tuned.lambda_ratio}}, indent=2),
                    encoding="utf-8")
                for method, cfg in (("default", base), ("expression_cv", tuned)):
                    result = run_dataset(staged, output / "models" / tag / method,
                                         cfg, tf_names=tf_names)
                    rows.append({"family": family, "repeat": repeat, "cells": len(keep),
                                 "fraction": fraction, "method": method,
                                 "basis_dim": cfg.basis_dim,
                                 "lambda_ratio": cfg.lambda_ratio,
                                 "average_precision": result["average_precision"],
                                 "prevalence": result["prevalence"],
                                 "ap_over_prevalence": result["average_precision"] / result["prevalence"],
                                 "candidate_recall": result["candidate_recall"],
                                 "supported_recall": result["supported_recall"],
                                 "supported_precision": result["supported_precision"],
                                 "active_cpu_seconds": result["active_screen_plus_evidence_cpu_seconds"],
                                 "known_truth_edges": result["reference_nonself_edges"],
                                 "prediction_file": str((output / "models" / tag / method / "predicted_edges.csv").resolve())})
                    (output / "records.json").write_text(json.dumps(rows, indent=2), encoding="utf-8")
                    print(f"{tag} {method}: AP={result['average_precision']:.3f}, "
                          f"candidate_recall={result['candidate_recall']:.3f}, "
                          f"basis={cfg.basis_dim}, lambda={cfg.lambda_ratio}", flush=True)


if __name__ == "__main__":
    main()
