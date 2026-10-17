"""Finite development search for parent expansion; never reads transitional B labels."""
import json
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

from heargrn.pipeline import Config, run_dataset
from evaluate_bmmc_motif_hic_reference import expected_topk

OLD = Path("result/bmmc_differential_case")
CD8 = Path("result/bmmc_cd8_holdout")
OUT = Path("result/parent_expansion_search")
TFS = {"BACH2", "BCL11B", "JUN", "FOS", "IKZF1", "RUNX1", "LEF1", "MEF2C", "EBF1", "PAX5", "SPI1", "CEBPA"}
CONTEXTS = ("CD4+ T activated", "CD4+ T naive", "CD14+ Mono", "Naive CD20+ B", "CD8+ T")
GRID = (
    ("old_default", {}),
    ("old_lambda010", {"lambda_ratio": .10}),
    ("screened_lambda025", {"parent_expansion": "screened"}),
    ("screened_lambda010", {"parent_expansion": "screened", "lambda_ratio": .10}),
    ("screened_lambda050", {"parent_expansion": "screened", "lambda_ratio": .50}),
    ("screened_tau067", {"parent_expansion": "screened", "tau_module": 2/3, "tau_gene": 2/3}),
    ("screened_modules2", {"parent_expansion": "screened", "modules": 2}),
    ("screened_tau000", {"parent_expansion": "screened", "tau_module": 0, "tau_gene": 0}),
)

def reference_for(context):
    if context == "CD8+ T":
        pairs = pd.read_csv(CD8 / "locked_holdout_pairs.csv")
        return pairs.loc[pairs.method.eq("AbductGRN-tuned"), ["regulator", "target", "reference_positive"]]
    pairs = pd.read_csv(OLD / "motif_hic_expressed_reference_pairs.csv")
    return pairs.loc[pairs.cell_type.eq(context) & pairs.reference.eq("contact_ATAC_motif_p1e5"),
                     ["regulator", "target", "reference_positive"]]

def input_for(context):
    if context == "CD8+ T":
        return CD8 / "input"
    group = context.replace(" ", "_").replace("+", "plus")
    return OLD / group / "input"

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    base = Config(modules=3, compare_static=False)
    results = []
    for name, changes in GRID:
        cfg = replace(base, **changes)
        contexts = []
        for context in CONTEXTS:
            group = context.replace(" ", "_").replace("+", "plus")
            dest = OUT / name / group
            if not (dest / "predicted_edges.csv").exists():
                run_dataset(input_for(context), dest, cfg, tf_names=TFS)
            edges = pd.read_csv(dest / "predicted_edges.csv")
            reference = reference_for(context)
            merged = reference.merge(edges[["regulator", "target", "score", "candidate", "state"]],
                                     on=["regulator", "target"], how="left", validate="one_to_one")
            if merged[["score", "candidate"]].isna().any().any():
                raise AssertionError(f"missing predictions in {context}")
            y = merged.reference_positive.to_numpy(dtype=int)
            score = merged.score.to_numpy(dtype=float)
            k, precision, recall, f1 = expected_topk(y, score)
            contexts.append({"cell_type": context, "pairs": len(y), "positives": int(y.sum()),
                             "candidate_positive": int((y * merged.candidate.to_numpy()).sum()),
                             "candidate_recall": float((y * merged.candidate.to_numpy()).sum() / y.sum()),
                             "scored_positive": int((y * (score > 0)).sum()),
                             "ap": float(average_precision_score(y, score)),
                             "ap_lift": float(average_precision_score(y, score) - y.mean()),
                             "precision_at_k": precision, "recall_at_k": recall, "f1_at_k": f1,
                             "candidate_total": int(edges.candidate.sum()),
                             "nonzero_total": int((edges.score > 0).sum())})
        result = {"config": name, "changes": changes,
                  "macro_candidate_recall": float(np.mean([x["candidate_recall"] for x in contexts])),
                  "macro_ap_lift": float(np.mean([x["ap_lift"] for x in contexts])),
                  "macro_f1_at_k": float(np.mean([x["f1_at_k"] for x in contexts])),
                  "contexts": contexts}
        results.append(result)
        (OUT / "development_results.json").write_text(json.dumps(results, indent=2), encoding="utf-8")
        print(name, "recall", round(result["macro_candidate_recall"], 3),
              "AP lift", round(result["macro_ap_lift"], 3),
              "F1", round(result["macro_f1_at_k"], 3), flush=True)
    eligible = [r for r in results if r["macro_candidate_recall"] >= .75]
    ranking = eligible if eligible else results
    if eligible:
        selected = max(ranking, key=lambda r: (r["macro_ap_lift"], r["macro_f1_at_k"], r["macro_candidate_recall"]))
    else:
        selected = max(ranking, key=lambda r: (r["macro_candidate_recall"], r["macro_ap_lift"], r["macro_f1_at_k"]))
    locked = {"selected": selected["config"], "parameters": asdict(replace(base, **selected["changes"])),
              "criterion": "macro AP lift maximized subject to macro structural-positive candidate recall >=0.75; fallback to recall if none eligible",
              "development_contexts": CONTEXTS,
              "reserved_context": "Transitional B with external tB pCHi-C; labels not read in selection",
              "results": "development_results.json"}
    (OUT / "locked_config.json").write_text(json.dumps(locked, indent=2), encoding="utf-8")
    print("LOCKED", selected["config"], flush=True)

if __name__ == "__main__":
    main()
