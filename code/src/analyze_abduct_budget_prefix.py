"""Retrospective diagnostic of AbductGRN ranking at spent evidence budgets.

Uses the frozen query order and stored edge values. No new fits or comparator
changes. These are development diagnostics, not independent validation.
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.metrics import average_precision_score

from score_bmmc_data_driven_benchmark import expected_topk

ROOT = Path("result/bmmc_full_benchmark")
REF = Path("result/bmmc_data_driven_panel/structural_reference_pairs.tsv")
BUDGETS = (1000, 2500, 5000, 10000, 15000, 20000)


def main() -> None:
    reference = pd.read_csv(REF, sep="\t")
    rows = []
    for context, group in reference.groupby("cell_type", sort=True):
        folder = ROOT / context.replace(" ", "_").replace("+", "plus") / "abductgrn"
        edges = pd.read_csv(folder / "predicted_edges.csv")
        events = json.loads((folder / "state_events.json").read_text(encoding="utf-8"))
        pred_cost = {event["hypothesis"]: event["cost_total"] for event in events
                     if event["event"] == "evidence" and event["kind"] == "pred"
                     and event["hypothesis"].startswith("gene:")}
        costs = np.fromiter((pred_cost.get(f"gene:{row.regulator}:{row.target}", np.inf)
                             for row in edges.itertuples(index=False)),
                            dtype=float, count=len(edges))
        y = group.reference_status.eq("structural_positive").to_numpy(dtype=int)
        lookup = group[["regulator", "target"]].merge(
            edges[["regulator", "target"]].assign(row_index=np.arange(len(edges))),
            on=["regulator", "target"], how="left", validate="one_to_one")
        ids = lookup.row_index.to_numpy()
        for budget in BUDGETS:
            measured = (costs <= budget) & edges.candidate.to_numpy(dtype=bool)
            score = np.zeros(len(edges), dtype=float)
            if measured.any():
                score[measured] = rankdata(edges.loc[measured, "pred_gain"].to_numpy(),
                                           method="average") / measured.sum()
            visible = np.zeros(len(ids), dtype=float)
            valid = np.isfinite(ids)
            visible[valid] = score[ids[valid].astype(int)]
            k, precision, recall, f1 = expected_topk(y, visible)
            rows.append({"cell_type": context, "budget": budget,
                         "measured_gene_edges": int(measured.sum()),
                         "reference_nonzero_scores": int((visible > 0).sum()),
                         "ap": float(average_precision_score(y, visible)),
                         "precision_at_k": precision, "recall_at_k": recall,
                         "f1_at_k": f1})
    out = pd.DataFrame(rows)
    dest = ROOT / "abduct_score_tuning" / "budget_prefix_diagnostic.csv"
    dest.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(dest, index=False)
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
