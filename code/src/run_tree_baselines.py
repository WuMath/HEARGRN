"""GENIE3 and GRNBoost2 official Arboreto baselines on matched BEELINE edges.

Run from `code/` with `envs/.venv-baselines/Scripts/python.exe src/run_tree_baselines.py ...` on Windows.
"""

from heargrn.paths import data_path, cellline_path

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from arboreto.algo import RF_KWARGS, SGBM_KWARGS
from arboreto.core import infer_partial_network

from heargrn.pipeline import average_precision, jaspar_tf_names, read_beeline_expression, read_reference


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--data-root", type=Path,
                        default=data_path('BEELINE-data/inputs'))
    parser.add_argument("--jaspar-meme", type=Path,
                        default=data_path('JASPAR2026_CORE_vertebrates_non-redundant_pfms.meme'))
    parser.add_argument("--output", type=Path, default=Path("result/followup_tree_baselines"))
    parser.add_argument("--method", choices=["genie3", "grnboost2", "both"], default="both")
    parser.add_argument("--all-gene-regulators", action="store_true",
                        help="For synthetic g1,... networks without independent TF annotation; exclude self-pairs")
    args = parser.parse_args()
    folder = args.data_root / args.dataset
    genes, _, x = read_beeline_expression(folder / "ExpressionData.csv")
    if args.all_gene_regulators:
        tfs = list(genes)
        targets = list(genes)
    else:
        tf_set = jaspar_tf_names(args.jaspar_meme)
        tfs = [g for g in genes if g.upper() in tf_set]
        targets = [g for g in genes if g.upper() not in tf_set]
    if not tfs or not targets:
        raise ValueError("empty TF or target list")
    space = [(tf, target) for tf in tfs for target in targets if tf != target]
    truth = read_reference(folder / "refNetwork.csv", genes) & set(space)
    labels = np.asarray([pair in truth for pair in space], dtype=int)
    result = {"dataset": args.dataset, "cells": len(x), "tfs": len(tfs),
              "targets": len(targets), "evaluation_pairs": len(space), "positives": int(labels.sum()),
              "software": ("arboreto 0.1.6; all-gene regulator diagnostic; full input cells"
                           if args.all_gene_regulators else
                           "arboreto 0.1.6; same external JASPAR TFs; full input cells")}
    destination = args.output / args.dataset.replace("/", "_").replace("\\", "_")
    destination.mkdir(parents=True, exist_ok=True)
    methods = [args.method] if args.method != "both" else ["genie3", "grnboost2"]
    tf_matrix = x[:, [genes.index(tf) for tf in tfs]]
    for method in methods:
            regressor_type, kwargs = (("RF", RF_KWARGS) if method == "genie3" else
                                      ("GBM", SGBM_KWARGS))
            chunks = [infer_partial_network(regressor_type, kwargs, tf_matrix, tfs,
                                            target, x[:, genes.index(target)],
                                            include_meta=False, seed=20261006)
                      for target in targets]
            import pandas as pd
            edges = pd.concat(chunks, ignore_index=True)
            scores = {(row.TF, row.target): float(row.importance)
                      for row in edges.itertuples(index=False) if row.target in targets}
            all_scores = np.asarray([scores.get(pair, 0.0) for pair in space])
            result[method] = {"average_precision": average_precision(labels, all_scores),
                              "returned_pairs_in_space": len(scores),
                              "missing_pair_score": 0.0}
            with (destination / f"{method}_edges.csv").open("w", newline="", encoding="utf-8") as stream:
                writer = csv.writer(stream)
                writer.writerow(["regulator", "target", "score", "reference_edge"])
                for pair, score, label in zip(space, all_scores, labels):
                    writer.writerow([*pair, float(score), int(label)])
            print(f"{args.dataset} {method} AP={result[method]['average_precision']:.4f}", flush=True)
    (destination / "summary.json").write_text(json.dumps(result, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
