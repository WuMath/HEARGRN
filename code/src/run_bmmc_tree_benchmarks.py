"""Matched RNA-only tree baselines for the four-context BMMC case study.

The endpoint is held-out donor RNA association, not edge truth. This script
therefore reports descriptive concordance, not network recovery AP.
"""

import csv
import json
from pathlib import Path

import numpy as np
import pandas as pd
from arboreto.algo import RF_KWARGS, SGBM_KWARGS
from arboreto.core import infer_partial_network
from scipy.stats import spearmanr

from heargrn.pipeline import read_beeline_expression
OUT = Path("result/bmmc_differential_case")
CELL_TYPES = ("CD4+ T activated", "CD4+ T naive", "CD14+ Mono", "Naive CD20+ B")
TFS = ("BACH2", "BCL11B", "JUN", "FOS", "IKZF1", "RUNX1", "LEF1", "MEF2C", "EBF1", "PAX5", "SPI1", "CEBPA")
TARGETS = ("AFF3", "VCAN", "BANK1", "PLCG2", "SKAP1", "LYN", "CD74", "INPP4B", "BCL2", "PRKCH", "DPYD", "PDE4D", "PLXDC2", "CAMK4", "TNFAIP3", "ANXA1", "AOAH", "FYN", "CD69", "TXNIP", "NKG7", "GZMB", "IL7R", "CCR7")


def main():
    with (OUT / "differential_edges.csv").open(newline="", encoding="utf-8") as stream:
        case = {(r["cell_type"], r["regulator"], r["target"]): r for r in csv.DictReader(stream)}
    summary = {"source": "BMMC fixed 12 TF x 24 target panel", "endpoint":
               "mean absolute TF-target RNA Spearman correlation in the same two donors held out from all model fits",
               "warning": "RNA association is not a direct TF-gene edge truth", "contexts": {}}
    pairs = [(tf, target) for tf in TFS for target in TARGETS]
    for group in CELL_TYPES:
        folder = OUT / group.replace(" ", "_").replace("+", "plus")
        genes, _, x = read_beeline_expression(folder / "input" / "ExpressionData.csv")
        tf_matrix = x[:, [genes.index(tf) for tf in TFS]]
        endpoint = np.array([float(case[group, *pair]["heldout_mean_absolute_rho"]) for pair in pairs])
        valid = np.isfinite(endpoint)
        context = {"fit_cells": len(x), "pairs": len(pairs), "valid_heldout_pairs": int(valid.sum())}
        edge_rows = []
        for method, regressor_type, kwargs in (("GENIE3", "RF", RF_KWARGS),
                                               ("GRNBoost2", "GBM", SGBM_KWARGS)):
            chunks = [infer_partial_network(regressor_type, kwargs, tf_matrix, list(TFS),
                                            target, x[:, genes.index(target)],
                                            include_meta=False, seed=20261006)
                      for target in TARGETS]
            frame = pd.concat(chunks, ignore_index=True)
            lookup = {(row.TF, row.target): float(row.importance)
                      for row in frame.itertuples(index=False)}
            score = np.array([lookup.get(pair, 0.0) for pair in pairs])
            rank = np.argsort(-score[valid], kind="stable")
            reference = endpoint[valid]
            rho = spearmanr(score[valid], reference).statistic
            context[method] = {"rank_correlation_to_heldout_abs_rho": float(rho),
                               "top20_mean_heldout_abs_rho": float(reference[rank[:20]].mean()),
                               "all_pair_mean_heldout_abs_rho": float(reference.mean())}
            for pair, value in zip(pairs, score):
                edge_rows.append({"method": method, "regulator": pair[0], "target": pair[1],
                                  "score": float(value)})
            print(group, method, context[method], flush=True)
        score = np.array([float(case[group, *pair]["score"]) for pair in pairs])
        rank = np.argsort(-score[valid], kind="stable")
        reference = endpoint[valid]
        context["AbductGRN"] = {"rank_correlation_to_heldout_abs_rho": float(spearmanr(score[valid], reference).statistic),
                                 "top20_mean_heldout_abs_rho": float(reference[rank[:20]].mean()),
                                 "all_pair_mean_heldout_abs_rho": float(reference.mean())}
        print(group, "AbductGRN", context["AbductGRN"], flush=True)
        with (folder / "tree_baseline_edges.csv").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(edge_rows[0]))
            writer.writeheader()
            writer.writerows(edge_rows)
        summary["contexts"][group] = context
    (OUT / "rna_baseline_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
