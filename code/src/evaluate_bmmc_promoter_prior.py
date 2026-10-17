"""Exploratory promoter-motif prior ranking on frozen BMMC GRN predictions.

The promoter prior is an existing CellOracle hg38 base-network input. It is not
the BMMC structural-reference table, but motif overlap makes this evaluation
non-independent of the reference evidence type.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from evaluate_abduct_full_variant import REF, ROOT, measure
from report_bmmc_per_cell_fbeta import fbeta


PRIOR = ROOT.parent / "bmmc_differential_case" / "celloracle_hg38_promoter_prior.parquet"
OUT = ROOT / "abduct_score_tuning" / "promoter_prior_diagnostic.csv"


def main() -> None:
    reference = pd.read_csv(REF, sep="\t")
    records = []
    for cell_type, group in reference.groupby("cell_type", sort=True):
        folder = ROOT / cell_type.replace(" ", "_").replace("+", "plus")
        original = pd.read_csv(folder / "abductgrn" / "predicted_edges.csv")
        tfs = sorted(set(original.regulator))
        targets = sorted(set(original.target))
        # Missing TF columns receive a zero prior, as in CellOracle's own runner.
        import pyarrow.parquet as pq
        available = set(pq.ParquetFile(PRIOR).schema.names)
        retained = sorted(set(tfs) & available)
        matrix = pd.read_parquet(PRIOR, columns=["gene_short_name", *retained])
        matrix = matrix.groupby("gene_short_name", sort=False)[retained].max()
        matrix = matrix.reindex(targets).fillna(0)
        tf_positions = {name: i for i, name in enumerate(retained)}
        target_positions = {name: i for i, name in enumerate(targets)}
        target_idx = original.target.map(target_positions).to_numpy()
        tf_idx = original.regulator.map(tf_positions)
        prior = np.zeros(len(original), dtype=float)
        valid = tf_idx.notna().to_numpy()
        prior[valid] = matrix.to_numpy()[target_idx[valid], tf_idx[valid].to_numpy(dtype=int)]
        prior = (prior > 0).astype(float)
        candidate = original.candidate.to_numpy(dtype=bool)
        original_score = original.score.to_numpy(dtype=float)
        old_rank = np.zeros(len(original))
        nonzero = original_score > 0
        old_rank[nonzero] = rankdata(original_score[nonzero], method="average") / nonzero.sum()
        variants = {"promoter_prior_all": prior,
                    "promoter_prior_candidate": prior * candidate}
        for weight in (.1, .25, .5, 1.0, 2.0):
            variants[f"gain_plus_{weight:g}_promoter"] = (
                old_rank + weight * prior * candidate
            )
        for name, values in variants.items():
            scores = original[["regulator", "target", "candidate"]].copy()
            scores["score"] = values
            metrics = measure(group, scores)
            records.append({"cell_type": cell_type, "formula": name,
                            "ap": metrics["ap"], "precision_at_k": metrics["precision_at_k"],
                            "recall_at_k": metrics["recall_at_k"], "f1_at_k": metrics["f1_at_k"],
                            "f01_at_k": fbeta(metrics["precision_at_k"], metrics["recall_at_k"], .1),
                            "nonzero_scores": metrics["nonzero_scores"],
                            "prior_tf_columns": len(retained), "all_tfs": len(tfs)})
        print(cell_type, "done", flush=True)
    result = pd.DataFrame(records)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(OUT, index=False)


if __name__ == "__main__":
    main()
