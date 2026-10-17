"""Optional promoter motif prior for ranking an already inferred GRN.

This stage does not read evaluation labels. It creates a separate multimodal
variant; the RNA-only score remains available as ``score_rna``.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.stats import rankdata


def apply_promoter_prior(predictions: pd.DataFrame, prior_path: Path,
                         weight: float = 1.0) -> pd.DataFrame:
    """Rank candidates by RNA gain percentile plus a binary promoter motif.

    The prior is a TF by target gene promoter motif matrix stored in CellOracle
    format. The motif contribution applies only to HEARGRN candidates.
    ``weight=1`` gives the motif and RNA percentile equal maximum contribution.
    """
    if not np.isfinite(weight) or weight < 0:
        raise ValueError("prior weight must be finite and nonnegative")
    required = {"regulator", "target", "candidate", "score"}
    if not required.issubset(predictions.columns):
        raise ValueError(f"predictions missing columns: {sorted(required - set(predictions.columns))}")
    if predictions.duplicated(["regulator", "target"]).any():
        raise ValueError("duplicate regulator-target predictions")
    scores = predictions.score.to_numpy(dtype=float)
    if not np.isfinite(scores).all() or (scores < 0).any():
        raise ValueError("RNA scores must be finite and nonnegative")
    available = set(pq.ParquetFile(prior_path).schema.names)
    tfs = sorted(set(predictions.regulator) & available)
    targets = sorted(set(predictions.target))
    prior = pd.read_parquet(prior_path, columns=["gene_short_name", *tfs])
    if "gene_short_name" not in prior:
        raise ValueError("prior missing gene_short_name")
    matrix = prior.groupby("gene_short_name", sort=False)[tfs].max().reindex(targets).fillna(0)
    tf_idx = predictions.regulator.map({name: i for i, name in enumerate(tfs)})
    target_idx = predictions.target.map({name: i for i, name in enumerate(targets)}).to_numpy()
    motif = np.zeros(len(predictions), dtype=float)
    valid = tf_idx.notna().to_numpy()
    motif[valid] = matrix.to_numpy()[target_idx[valid], tf_idx[valid].to_numpy(dtype=int)]
    motif = (motif > 0).astype(float)
    gain_percentile = np.zeros(len(predictions), dtype=float)
    nonzero = scores > 0
    if nonzero.any():
        gain_percentile[nonzero] = rankdata(scores[nonzero], method="average") / nonzero.sum()
    candidate = predictions.candidate.to_numpy(dtype=bool)
    result = predictions.copy()
    result["score_rna"] = scores
    result["score_rna_rank"] = gain_percentile
    result["promoter_motif"] = motif
    result["score"] = gain_percentile + weight * motif * candidate
    return result
