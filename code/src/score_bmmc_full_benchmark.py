"""Score six completed full-scope BMMC reruns on covered structural pairs.

Refuses to publish a table until every method/context output exists. A missing
edge within a completed method output receives zero; an absent method run does
not. Unlabelled pairs are not verified negatives.
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

from score_bmmc_data_driven_benchmark import METHODS, expected_topk, load_scores

ROOT = Path("result/bmmc_full_benchmark")
REFERENCE = Path("result/bmmc_data_driven_panel/structural_reference_pairs.tsv")


def main():
    manifest = json.loads((ROOT / "full_benchmark_manifest.json").read_text())
    reference = pd.read_csv(REFERENCE, sep="\t")
    all_rows = []
    edge_tables = []
    for context, group in reference.groupby("cell_type", sort=True):
        expected_tfs = set(manifest["selection"][context]["tfs"])
        assert set(group.regulator) == expected_tfs
        folder = ROOT / context.replace(" ", "_").replace("+", "plus")
        y = group.reference_status.eq("structural_positive").to_numpy(dtype=int)
        for method in METHODS:
            scores = load_scores(folder, method)
            if scores is None:
                raise FileNotFoundError(f"Full {method} output is missing for {context}")
            if scores.duplicated(["regulator", "target"]).any():
                raise ValueError(f"Duplicate {method} scores in {context}")
            scored = group.merge(scores, on=["regulator", "target"], how="left", validate="one_to_one")
            available = int(scored.score.notna().sum())
            s = scored.score.fillna(0).to_numpy(dtype=float)
            if not np.isfinite(s).all() or (s < 0).any():
                raise ValueError(f"Invalid scores for {method} in {context}")
            k, precision, recall, f1 = expected_topk(y, s)
            all_rows.append({"cell_type": context, "method": method,
                             "all_candidate_pairs": manifest["selection"][context]["nonself_candidate_pairs"],
                             "n_covered_pairs": len(y), "structural_positives": int(y.sum()),
                             "prevalence": float(y.mean()), "method_scored_pairs": available,
                             "nonzero_scores": int((s > 0).sum()),
                             "candidate_positive_recall": (
                                 float(scored.loc[y.astype(bool), "candidate"].fillna(0).sum() / y.sum())
                                 if method == "AbductGRN" else np.nan),
                             "ap": float(average_precision_score(y, s)),
                             "roc_auc": float(roc_auc_score(y, s)), "top_k": k,
                             "precision_at_k": precision, "recall_at_k": recall, "f1_at_k": f1})
            edge_tables.append(scored[["cell_type", "regulator", "target", "reference_status"]]
                               .assign(method=method, score=s))
    table = pd.DataFrame(all_rows)
    if len(table) != 4 * len(METHODS):
        raise AssertionError("Incomplete full method table")
    table.to_csv(ROOT / "full_method_score_table.csv", index=False)
    pd.concat(edge_tables, ignore_index=True).to_csv(ROOT / "full_scored_pairs.csv", index=False)
    meta = {"status": "complete_reference_covered_full_candidate_scope",
            "all_candidate_pairs": manifest["total_nonself_candidate_pairs"],
            "reference_covered_pairs": len(reference), "methods": METHODS,
            "scoring_policy": "All eligible TF × 1606 DE-target pairs define the candidate space; metrics use only structurally covered pairs. Missing predictions score zero. GENIE3, GRNBoost2, and Pando independently fit only structurally covered target genes because unlabelled targets cannot enter these metrics.",
            "method_limits": [
                "AbductGRN's current implementation excludes TF genes as response targets; their non-self incoming edges are zero-scored.",
                "Some selected genes lack usable GENCODE/FigR annotation, and some TFs lack CellOracle promoter-motif prior entries; absent method predictions are zero-scored.",
                "All four BMMC contexts were used during method development; this is a development benchmark, not an untouched external test."],
            "warning": "Operational agreement with positive-unlabelled motif+pCHi-C+held-out ATAC reference, not causal GRN accuracy. These four cell types contributed to earlier method development."}
    (ROOT / "full_method_score_manifest.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
