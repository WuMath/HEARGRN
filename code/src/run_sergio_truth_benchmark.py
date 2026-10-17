"""Matched AbductGRN, GENIE3, GRNBoost2 runs on SERGIO 100G RNA.

All methods use the same D-selected 10 regulator / 20 target panel. The
generating GRN is used only for post-fit labels. The dataset's regulator
catalog is supplied as a prior for the common regulator universe.
"""

import csv
import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
from arboreto.algo import RF_KWARGS, SGBM_KWARGS
from arboreto.core import infer_partial_network

from heargrn.pipeline import Config, read_beeline_expression, run_dataset


ROOT = Path("result/sergio_100g_truth")
REPEATS = range(3)


def tree_edges(folder, model_output, method):
    genes, _, x = read_beeline_expression(folder / "ExpressionData.csv")
    reg = json.loads((model_output / "summary.json").read_text(encoding="utf-8"))["gene_selection"]["selected_tfs"]
    targets = json.loads((model_output / "summary.json").read_text(encoding="utf-8"))["gene_selection"]["selected_targets"]
    tf_matrix = x[:, [genes.index(tf) for tf in reg]]
    kind, params = (("RF", RF_KWARGS) if method == "GENIE3" else ("GBM", SGBM_KWARGS))
    chunks = [infer_partial_network(kind, params, tf_matrix, reg, target,
                                    x[:, genes.index(target)], include_meta=False,
                                    seed=20261006)
              for target in targets]
    edges = pd.concat(chunks, ignore_index=True)
    scores = {(row.TF, row.target): float(row.importance) for row in edges.itertuples(index=False)}
    truth = {(r["Gene1"], r["Gene2"]) for r in csv.DictReader((folder / "refNetwork.csv").open(encoding="utf-8"))}
    with (model_output / f"{method.lower()}_edges.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["regulator", "target", "score", "reference_edge"])
        for tf in reg:
            for target in targets:
                writer.writerow([tf, target, scores.get((tf, target), 0.0), int((tf, target) in truth)])


def main():
    tfs = set((ROOT / "regulators.txt").read_text().upper().splitlines())
    cfg = replace(Config(), max_real_tfs=10, max_real_targets=20,
                  compare_static=False, calibration_fraction=0.0)
    for repeat in REPEATS:
        folder = ROOT / f"SERGIO-100G-{repeat}"
        output = folder / "model"
        output.mkdir(exist_ok=True)
        if not (output / "predicted_edges.csv").exists():
            run_dataset(folder, output, cfg, tf_names=tfs)
        print("AbductGRN", repeat, flush=True)
        for method in ("GENIE3", "GRNBoost2"):
            if not (output / f"{method.lower()}_edges.csv").exists():
                tree_edges(folder, output, method)
            print(method, repeat, flush=True)


if __name__ == "__main__":
    main()
