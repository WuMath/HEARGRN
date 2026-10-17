"""Compare a separately fitted AbductGRN variant with frozen full benchmarks.

The original six-method table is read only. A leave-one-cell-type-out choice
between original and variant is provided as a development diagnostic.
"""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

from score_bmmc_data_driven_benchmark import expected_topk

ROOT = Path("result/bmmc_full_benchmark")
REF = Path("result/bmmc_data_driven_panel/structural_reference_pairs.tsv")


def measure(group: pd.DataFrame, scores: pd.DataFrame) -> dict:
    scored = group.merge(scores[["regulator", "target", "score", "candidate"]],
                         on=["regulator", "target"], how="left", validate="one_to_one")
    y = scored.reference_status.eq("structural_positive").to_numpy(dtype=int)
    s = scored.score.fillna(0).to_numpy(dtype=float)
    if not np.isfinite(s).all() or (s < 0).any():
        raise ValueError("Invalid score")
    k, precision, recall, f1 = expected_topk(y, s)
    return {"method_scored_pairs": int(scored.score.notna().sum()),
            "nonzero_scores": int((s > 0).sum()),
            "candidate_positive_recall": float(scored.loc[y.astype(bool), "candidate"].fillna(0).mean()),
            "ap": float(average_precision_score(y, s)),
            "roc_auc": float(roc_auc_score(y, s)), "top_k": k,
            "precision_at_k": precision, "recall_at_k": recall, "f1_at_k": f1,
            "prevalence": float(y.mean())}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--variant", required=True)
    args = parser.parse_args()
    if not args.variant.replace("_", "").replace("-", "").isalnum():
        raise ValueError("Variant must be a single directory name")
    reference = pd.read_csv(REF, sep="\t")
    original_table = pd.read_csv(ROOT / "full_method_score_table.csv")
    evaluations = []
    for context, group in reference.groupby("cell_type", sort=True):
        folder = ROOT / context.replace(" ", "_").replace("+", "plus")
        for label, path in (("original", folder / "abductgrn" / "predicted_edges.csv"),
                            (args.variant, folder / args.variant / "predicted_edges.csv")):
            if not path.exists():
                raise FileNotFoundError(path)
            metrics = measure(group, pd.read_csv(path))
            evaluations.append({"cell_type": context, "configuration": label,
                                "ap_lift": metrics["ap"] - metrics["prevalence"], **metrics})
    result = pd.DataFrame(evaluations)
    out = ROOT / "abduct_score_tuning" / args.variant
    out.mkdir(parents=True, exist_ok=True)
    result.to_csv(out / "variant_development_metrics.csv", index=False)

    selected = []
    crossfit_table = original_table.copy()
    for heldout in sorted(reference.cell_type.unique()):
        training = result.loc[result.cell_type.ne(heldout)]
        ranking = training.groupby("configuration").agg(
            macro_ap_lift=("ap_lift", "mean"), macro_f1=("f1_at_k", "mean"))
        ranking = ranking.sort_values(["macro_ap_lift", "macro_f1"],
                                      ascending=False, kind="stable")
        choice = ranking.index[0]
        measured = result.loc[result.cell_type.eq(heldout) &
                              result.configuration.eq(choice)].iloc[0]
        mask = crossfit_table.cell_type.eq(heldout) & crossfit_table.method.eq("AbductGRN")
        for col in ("method_scored_pairs", "nonzero_scores", "candidate_positive_recall",
                    "ap", "roc_auc", "top_k", "precision_at_k", "recall_at_k", "f1_at_k"):
            crossfit_table.loc[mask, col] = measured[col]
        selected.append({"heldout_cell_type": heldout, "chosen_configuration": choice,
                         "training_macro_ap_lift": float(ranking.iloc[0].macro_ap_lift),
                         "heldout_ap": float(measured.ap), "heldout_f1": float(measured.f1_at_k)})
    comparator = original_table.method.ne("AbductGRN")
    pd.testing.assert_frame_equal(crossfit_table.loc[comparator], original_table.loc[comparator])
    crossfit_table.to_csv(out / "full_method_score_table_variant_oof.csv", index=False)
    pd.DataFrame(selected).to_csv(out / "leave_context_out_selection.csv", index=False)
    info = {"variant": args.variant, "other_five_methods_unchanged": True,
            "selection": "leave one cell type out; maximize training macro AP lift, F1 tie-break",
            "interpretation": "development comparison on previously inspected BMMC structural labels, not independent validation"}
    (out / "comparison_manifest.json").write_text(json.dumps(info, indent=2), encoding="utf-8")
    print(result[["cell_type", "configuration", "candidate_positive_recall",
                  "ap", "f1_at_k"]].to_string(index=False))
    print("LOO selection")
    print(pd.DataFrame(selected).to_string(index=False))


if __name__ == "__main__":
    main()
