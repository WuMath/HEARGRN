"""Tune candidate ranking on six already inspected BMMC contexts only."""
import json
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

from heargrn.pipeline import Config, rank_candidate_prediction_gains
from evaluate_bmmc_motif_hic_reference import expected_topk
from tune_parent_expansion_bmmc import CONTEXTS, OUT as PARENT_OUT, reference_for

OUT = Path("result/edge_score_search")
ERY = Path("result/bmmc_ery_holdout")
TRANS = Path("result/bmmc_transitional_b_holdout")
DEVELOPMENT = (*CONTEXTS, "Transitional B")
GRID = (("old_score", None),
        ("rank_gain100", 0.0), ("rank_gain75_cond25", .25),
        ("rank_gain50_cond50", .50), ("rank_gain25_cond75", .75),
        ("rank_cond100", 1.0))

def files(context):
    if context == "Transitional B":
        root = TRANS / "locked_tuned"
        reference = pd.read_csv(TRANS / "locked_holdout_pairs.csv")
        reference = reference.loc[reference.method.eq("AbductGRN-tuned"),
                                  ["regulator", "target", "reference_positive"]]
    else:
        group = context.replace(" ", "_").replace("+", "plus")
        root = PARENT_OUT / "screened_lambda010" / group
        reference = reference_for(context)
    return root / "predicted_edges.csv", reference

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    contexts = []
    for context in DEVELOPMENT:
        path, ref = files(context)
        edges = pd.read_csv(path)
        merged = ref.merge(edges[["regulator", "target", "candidate"]],
                           on=["regulator", "target"], validate="one_to_one")
        y = merged.reference_positive.to_numpy(dtype=int)
        contexts.append((context, edges, ref, float((y * merged.candidate.to_numpy()).sum() / y.sum())))
    results=[]
    for name, cond_weight in GRID:
        rows=[]
        for context, edges, ref, candidate_recall in contexts:
            scored=edges.copy()
            if cond_weight is not None:
                records=scored.to_dict("records")
                rank_candidate_prediction_gains(records, cond_weight)
                scored["score"]=[r["score"] for r in records]
            merged=ref.merge(scored[["regulator", "target", "score"]],
                             on=["regulator", "target"],validate="one_to_one")
            y=merged.reference_positive.to_numpy(dtype=int)
            score=merged.score.to_numpy(dtype=float)
            k,p,r,f=expected_topk(y,score)
            ap=float(average_precision_score(y,score))
            rows.append({"context":context,"n_pairs":len(y),"positives":int(y.sum()),
                         "candidate_recall":candidate_recall,
                         "ap":ap,"ap_lift":ap-float(y.mean()),
                         "top_k":k,"precision_at_k":p,"recall_at_k":r,"f1_at_k":f})
        result={"config":name,"cond_weight":cond_weight,
                "macro_ap_lift":float(np.mean([r["ap_lift"] for r in rows])),
                "macro_f1_at_k":float(np.mean([r["f1_at_k"] for r in rows])),
                "contexts":rows}
        results.append(result)
        (OUT/"development_results.json").write_text(json.dumps(results,indent=2),encoding="utf-8")
        print(name,"AP lift",round(result["macro_ap_lift"],4),
              "F1",round(result["macro_f1_at_k"],4),flush=True)
    selected=max(results,key=lambda r:(r["macro_ap_lift"],r["macro_f1_at_k"]))
    base=Config(modules=3,compare_static=False,parent_expansion="screened",lambda_ratio=.1)
    if selected["cond_weight"] is None:
        locked_cfg=base
    else:
        locked_cfg=replace(base,edge_score_mode="gain_rank",
                           edge_score_cond_weight=selected["cond_weight"])
    lock={"selected":selected["config"],"parameters":asdict(locked_cfg),
          "criterion":"maximum macro AP minus structural-reference prevalence over six development contexts; macro F1 tie-break",
          "development_contexts":DEVELOPMENT,
          "reserved_context":"Erythroblast with external Ery pCHi-C",
          "fallback_if_uninformative":"Proerythroblast with EP pCHi-C only if Erythroblast has <5 positives or <30 eligible pairs; report both",
          "results":"development_results.json"}
    (OUT/"locked_config.json").write_text(json.dumps(lock,indent=2),encoding="utf-8")
    print("LOCKED",selected["config"],flush=True)

if __name__ == "__main__":
    main()
