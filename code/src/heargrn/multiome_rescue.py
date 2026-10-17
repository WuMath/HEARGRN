"""Motif-supported candidate rescue with discovery-only promoter ATAC."""

from __future__ import annotations

import gzip
from bisect import bisect_left
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.stats import rankdata

from .promoter_prior import apply_promoter_prior


def promoter_openness(pando_dir: Path, targets: list[str],
                      discovery_indices: np.ndarray,
                      expected_cells: list[str] | None = None) -> pd.Series:
    """Fraction of discovery cells with any ATAC count within 2 kb of TSS."""
    pando_dir = Path(pando_dir)
    cells = (pando_dir / "cells.txt").read_text(encoding="utf-8").splitlines()
    if expected_cells is not None and cells != list(expected_cells):
        raise ValueError("ATAC cells do not match the RNA expression cell order")
    indices = np.asarray(discovery_indices, dtype=int)
    if indices.ndim != 1 or not len(indices) or indices.min() < 0 or indices.max() >= len(cells):
        raise ValueError("invalid discovery cell indices for ATAC")
    annotation = pd.read_csv(pando_dir / "gene_annotations.tsv", sep="\t")
    annotation = annotation[annotation.gene.isin(targets)].drop_duplicates("gene").set_index("gene")
    peaks = (pando_dir / "peaks.txt").read_text(encoding="utf-8").splitlines()
    by_chrom = defaultdict(list)
    for i, name in enumerate(peaks):
        try:
            chrom, left, right = name.rsplit("-", 2)
            by_chrom[chrom].append((int(left), int(right), i))
        except ValueError:
            continue
    starts = {}
    for chrom in by_chrom:
        by_chrom[chrom].sort()
        starts[chrom] = [row[0] for row in by_chrom[chrom]]
    with gzip.open(pando_dir / "atac.mtx.gz", "rb") as stream:
        atac = mmread(stream).tocsr()
    if atac.shape != (len(peaks), len(cells)):
        raise ValueError("ATAC matrix differs from peak or cell names")
    atac = atac[:, indices]
    result = {}
    for target in targets:
        if target not in annotation.index:
            result[target] = 0.0
            continue
        row = annotation.loc[target]
        chrom = row.chrom
        if chrom not in by_chrom:
            result[target] = 0.0
            continue
        tss = int(row.start) if row.strand == "+" else int(row.end)
        lower, upper = tss - 2000, tss + 2000
        j = bisect_left(starts[chrom], lower - 10000)
        peak_indices = []
        for left, right, peak in by_chrom[chrom][j:]:
            if left > upper:
                break
            if right >= lower:
                peak_indices.append(peak)
        result[target] = (float((atac[peak_indices].getnnz(axis=0) > 0).mean())
                          if peak_indices else 0.0)
    return pd.Series(result, dtype=float)


def apply_multiome_rescue(predictions: pd.DataFrame, prior_path: Path,
                          pando_dir: Path, discovery_indices: np.ndarray,
                          expected_cells: list[str] | None = None,
                          motif_weight: float = 1.0,
                          open_weight: float = 0.5,
                          rna_screen_bonus: float = 0.1) -> pd.DataFrame:
    """Score RNA, motif, and promoter ATAC; rescue motif-supported candidates.

    The motif prior is external. ATAC accessibility is fitted on discovery cells
    only. Neither the structural reference nor inference-fold RNA responses are
    read by this stage.
    """
    if any(not np.isfinite(value) or value < 0 for value in
           (motif_weight, open_weight, rna_screen_bonus)):
        raise ValueError("prior and bonus weights must be finite and nonnegative")
    result = apply_promoter_prior(predictions, prior_path, motif_weight)
    targets = sorted(set(result.target))
    by_gene = promoter_openness(pando_dir, targets, discovery_indices, expected_cells)
    values = by_gene.to_numpy(dtype=float)
    ranks = rankdata(values, method="average") / len(values)
    ranks[values <= 0] = 0.0
    open_rank = result.target.map(pd.Series(ranks, index=by_gene.index)).to_numpy(dtype=float)
    original_candidate = predictions.candidate.to_numpy(dtype=bool)
    motif = result.promoter_motif.to_numpy(dtype=float)
    rescued = original_candidate | (motif > 0)
    result["candidate_rna"] = original_candidate.astype(int)
    result["prior_rescued"] = ((~original_candidate) & (motif > 0)).astype(int)
    result["promoter_open_rank"] = open_rank
    result["candidate"] = rescued.astype(int)
    result["score"] = (result.score_rna_rank.to_numpy(dtype=float) +
                       motif_weight * motif + open_weight * open_rank * rescued +
                       rna_screen_bonus * motif * original_candidate)
    if "state" in result:
        result.loc[result.prior_rescued.eq(1), "state"] = "PriorProposed"
    return result
