"""Training-donor ATAC promoter openness as a motif-prior modifier.

All inputs come from existing Pando training multiome files. The BMMC
structural-reference labels are read only after feature scores are formed.
"""

from __future__ import annotations

import gzip
from bisect import bisect_left
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.stats import rankdata

from heargrn.pipeline import split_indices
from evaluate_abduct_full_variant import REF, ROOT, measure
from report_bmmc_per_cell_fbeta import fbeta


OUT = ROOT / "abduct_score_tuning" / "promoter_accessibility_diagnostic.csv"


def openness(pando_dir, targets: list[str], cell_indices: np.ndarray | None = None) -> pd.Series:
    annotation = pd.read_csv(pando_dir / "gene_annotations.tsv", sep="\t")
    annotation = annotation[annotation.gene.isin(targets)].drop_duplicates("gene").set_index("gene")
    peaks = (pando_dir / "peaks.txt").read_text().splitlines()
    by_chrom = defaultdict(list)
    for i, value in enumerate(peaks):
        try:
            chrom, left, right = value.rsplit("-", 2)
            by_chrom[chrom].append((int(left), int(right), i))
        except ValueError:
            continue
    starts = {}
    for chrom in by_chrom:
        by_chrom[chrom].sort()
        starts[chrom] = [row[0] for row in by_chrom[chrom]]
    with gzip.open(pando_dir / "atac.mtx.gz", "rb") as stream:
        atac = mmread(stream).tocsr()
    if atac.shape[0] != len(peaks):
        raise ValueError("ATAC matrix and peak names differ")
    if cell_indices is not None:
        atac = atac[:, cell_indices]
    out = {}
    for target in targets:
        if target not in annotation.index:
            out[target] = 0.0
            continue
        row = annotation.loc[target]
        chrom = row.chrom
        if chrom not in by_chrom:
            out[target] = 0.0
            continue
        tss = int(row.start) if row.strand == "+" else int(row.end)
        lower, upper = tss - 2000, tss + 2000
        j = bisect_left(starts[chrom], lower - 10000)
        idx = []
        for left, right, peak in by_chrom[chrom][j:]:
            if left > upper:
                break
            if right >= lower:
                idx.append(peak)
        if idx:
            out[target] = float((atac[idx].getnnz(axis=0) > 0).mean())
        else:
            out[target] = 0.0
    return pd.Series(out, dtype=float)


def main() -> None:
    records = []
    prepared = {}
    for cell_type in ("CD14+ Mono", "CD4+ T activated", "CD4+ T naive", "Naive CD20+ B"):
        folder = ROOT / cell_type.replace(" ", "_").replace("+", "plus")
        edges = pd.read_csv(folder / "abductgrn_promoter_prior_w1" / "predicted_edges.csv")
        n_cells = len((folder / "pando_input" / "cells.txt").read_text().splitlines())
        discovery, _ = split_indices(n_cells, .6, 20261006)
        open_by_gene = openness(folder / "pando_input", sorted(set(edges.target)), discovery)
        open_values = edges.target.map(open_by_gene).fillna(0).to_numpy(dtype=float)
        unique_values = open_by_gene.to_numpy(dtype=float)
        open_rank_map = dict(zip(open_by_gene.index,
                                 rankdata(unique_values, method="average") / len(unique_values)))
        open_rank = edges.target.map(open_rank_map).to_numpy(dtype=float)
        motif = edges.promoter_motif.to_numpy(dtype=float)
        rna = edges.score_rna_rank.to_numpy(dtype=float)
        candidate = edges.candidate.to_numpy(dtype=bool)
        variants = {
            "motif_only_open": motif * open_rank * candidate,
            "rna_plus_open_motif": rna + motif * open_rank * candidate,
            "rna_plus_half_open_motif": rna + motif * (.5 + .5 * open_rank) * candidate,
            "rna_plus_binary_open_motif": rna + motif * (open_values > 0) * candidate,
        }
        for weight in (.1, .25, .5, 1.0, 2.0, 3.0, 5.0):
            variants[f"rna_plus_motif_plus_open_{weight:g}"] = (
                rna + motif * candidate + weight * open_rank * candidate
            )
        for name, scores in variants.items():
            out = edges[["regulator", "target", "candidate"]].copy()
            out["score"] = scores
            prepared[(cell_type, name)] = out
        print(cell_type, "training ATAC feature prepared", flush=True)
    reference = pd.read_csv(REF, sep="\t")
    for (cell_type, name), scores in prepared.items():
        group = reference[reference.cell_type.eq(cell_type)]
        metrics = measure(group, scores)
        records.append({"cell_type": cell_type, "formula": name,
                        "ap": metrics["ap"], "precision_at_k": metrics["precision_at_k"],
                        "recall_at_k": metrics["recall_at_k"], "f1_at_k": metrics["f1_at_k"],
                        "f01_at_k": fbeta(metrics["precision_at_k"], metrics["recall_at_k"], .1),
                        "nonzero_scores": metrics["nonzero_scores"]})
    result = pd.DataFrame(records)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(OUT, index=False)
    print(result.to_string(index=False))


if __name__ == "__main__":
    main()
