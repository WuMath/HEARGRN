"""Descriptive GSD case study; does not train or evaluate AbductGRN."""

from heargrn.paths import data_path, cellline_path

import json
from pathlib import Path

import csv

import numpy as np
from scipy.stats import spearmanr


ROOT = data_path('BEELINE-data/inputs/Curated/GSD')
CASES = ("GSD-2000-1", "GSD-2000-1-50", "GSD-2000-1-70")
PAIRS = (("SOX9", "AMH"), ("GATA4", "AMH"), ("NR5A1", "AMH"), ("NR0B1", "AMH"))


def one(case):
    folder = ROOT / case
    with (folder / "ExpressionData.csv").open(newline="") as handle:
        reader = csv.reader(handle)
        next(reader)
        x = {row[0]: np.asarray(row[1:], dtype=float) for row in reader}
    with (folder / "refNetwork.csv").open(newline="") as handle:
        ref = list(csv.DictReader(handle))
    edge_types = {(r["Gene1"], r["Gene2"]): r["Type"] for r in ref}
    pairs = {}
    for regulator, target in PAIRS:
        if regulator in x and target in x:
            rho = spearmanr(x[regulator], x[target]).statistic
            pairs[f"{regulator}->{target}"] = {
                "reference_sign": edge_types.get((regulator, target)),
                "spearman_rho": None if np.isnan(rho) else round(float(rho), 4),
            }
    return {
        "genes": len(x),
        "cells": len(next(iter(x.values()))),
        "zero_fraction": round(float(np.mean([np.mean(row == 0) for row in x.values()])), 4),
        "reference_edges": len(ref),
        "reference_edge_examples": pairs,
        "reference_set": {(r["Gene1"], r["Gene2"]) for r in ref},
    }


def main():
    results = {case: one(case) for case in CASES}
    base = results[CASES[0]]["reference_set"]
    for case, value in results.items():
        value["edges_added_vs_base"] = len(value["reference_set"] - base)
        value["edges_missing_vs_base"] = len(base - value["reference_set"])
        del value["reference_set"]
    print(json.dumps(results, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
