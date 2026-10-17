"""Bounded, label-free motif specificity and ATAC-weight ablation.

Scores are constructed from frozen AbductGRN output, the CellOracle promoter
prior, and training-donor ATAC. Structural labels are loaded afterward.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from heargrn.pipeline import split_indices
from evaluate_abduct_full_variant import REF, ROOT, measure
from evaluate_bmmc_promoter_accessibility import openness
from report_bmmc_per_cell_fbeta import fbeta


OUT = ROOT / "abduct_score_tuning" / "motif_specificity_diagnostic.csv"
CONTEXTS = ("CD14+ Mono", "CD4+ T activated", "CD4+ T naive", "Naive CD20+ B")


def main() -> None:
    prepared = {}
    for cell_type in CONTEXTS:
        folder = ROOT / cell_type.replace(" ", "_").replace("+", "plus")
        edges = pd.read_csv(folder / "abductgrn_promoter_prior_w1" / "predicted_edges.csv")
        n_cells = len((folder / "pando_input" / "cells.txt").read_text().splitlines())
        discovery, _ = split_indices(n_cells, .6, 20261006)
        open_by_gene = openness(folder / "pando_input", sorted(set(edges.target)), discovery)
        open_rank = pd.Series(rankdata(open_by_gene.to_numpy(), method="average") /
                              len(open_by_gene), index=open_by_gene.index)
        accessibility = edges.target.map(open_rank).to_numpy(dtype=float)
        candidate = edges.candidate.to_numpy(dtype=bool)
        motif = edges.promoter_motif.to_numpy(dtype=float)
        rna = edges.score_rna_rank.to_numpy(dtype=float)
        tf_rate = edges.assign(motif=motif).groupby("regulator").motif.mean()
        target_rate = edges.assign(motif=motif).groupby("target").motif.mean()
        tf_specific = 1 / np.sqrt(np.maximum(edges.regulator.map(tf_rate).to_numpy(), .01))
        target_specific = 1 / np.sqrt(np.maximum(edges.target.map(target_rate).to_numpy(), .01))
        tf_specific = np.clip(tf_specific / np.median(tf_specific), .5, 2)
        target_specific = np.clip(target_specific / np.median(target_specific), .5, 2)
        prior_families = {
            "plain": motif,
            "tf_specific": motif * tf_specific,
            "target_specific": motif * target_specific,
            "both_specific": motif * tf_specific * target_specific,
        }
        for prior_name, prior in prior_families.items():
            for rna_weight in (0, .25, .5, 1, 2):
                for atac_weight in (0, .1, .25, 1):
                    name = f"{prior_name}_rna{rna_weight:g}_atac{atac_weight:g}"
                    scores = rna_weight * rna + prior * candidate + atac_weight * accessibility * candidate
                    output = edges[["regulator", "target", "candidate"]].copy()
                    output["score"] = scores
                    prepared[(cell_type, name)] = output
        print(cell_type, "scores prepared", flush=True)
    reference = pd.read_csv(REF, sep="\t")
    records = []
    for (cell_type, name), scores in prepared.items():
        group = reference[reference.cell_type.eq(cell_type)]
        metrics = measure(group, scores)
        records.append({"cell_type": cell_type, "formula": name,
                        "ap": metrics["ap"], "precision_at_k": metrics["precision_at_k"],
                        "recall_at_k": metrics["recall_at_k"], "f1_at_k": metrics["f1_at_k"],
                        "f01_at_k": fbeta(metrics["precision_at_k"], metrics["recall_at_k"], .1)})
    results = pd.DataFrame(records)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    results.to_csv(OUT, index=False)
    print("wrote", OUT, len(results), "rows", flush=True)


if __name__ == "__main__":
    main()
