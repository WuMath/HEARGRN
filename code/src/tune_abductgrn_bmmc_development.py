"""Small, fixed parameter search on four previously examined BMMC contexts.

The CD8 holdout is deliberately absent from this script. This is development
selection against a partial structural reference, not confirmatory evidence.
"""
import csv
import json
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

from heargrn.pipeline import Config, run_dataset
from evaluate_bmmc_motif_hic_reference import expected_topk

ROOT = Path("result/bmmc_differential_case")
OUT = Path("result/parameter_search_bmmc")
CONTEXTS = ("CD4+ T activated", "CD4+ T naive", "CD14+ Mono", "Naive CD20+ B")
TFS = ("BACH2", "BCL11B", "JUN", "FOS", "IKZF1", "RUNX1", "LEF1", "MEF2C", "EBF1", "PAX5", "SPI1", "CEBPA")
GRID = (
    ("baseline", {}),
    ("lambda_010", {"lambda_ratio":.10}),
    ("lambda_050", {"lambda_ratio":.50}),
    ("tau_000", {"tau_module":0.0,"tau_gene":0.0}),
    ("tau_067", {"tau_module":2/3,"tau_gene":2/3}),
    ("modules_2", {"modules":2}),
)

def main():
    reference = pd.read_csv(ROOT / "motif_hic_expressed_reference_pairs.csv")
    reference = reference[reference.reference.eq("contact_ATAC_motif_p1e5")]
    assert set(reference.cell_type)==set(CONTEXTS)
    OUT.mkdir(parents=True,exist_ok=True)
    results=[]
    base=Config(modules=3,compare_static=False)
    for name,changes in GRID:
        cfg=replace(base,**changes)
        rows=[]
        for context in CONTEXTS:
            group=context.replace(" ","_").replace("+","plus")
            input_folder=ROOT/group/"input"
            fit_folder=OUT/name/group
            if not (fit_folder/"predicted_edges.csv").exists():
                run_dataset(input_folder,fit_folder,cfg,tf_names=set(TFS))
            edges=pd.read_csv(fit_folder/"predicted_edges.csv")
            subset=reference[reference.cell_type.eq(context)].merge(
                edges[["regulator","target","score"]],on=["regulator","target"],how="left",validate="one_to_one")
            assert subset.score.notna().all()
            y=subset.reference_positive.to_numpy(dtype=int)
            scores=subset.score.to_numpy(dtype=float)
            k,p,r,f=expected_topk(y,scores)
            rows.append({"config":name,"cell_type":context,"n_pairs":len(y),"positives":int(y.sum()),
                         "ap":float(average_precision_score(y,scores)),"precision_at_k":p,
                         "recall_at_k":r,"f1_at_k":f,"top_k":k,
                         "candidate_edges":int(edges.candidate.sum()),
                         "nonzero_scores":int((edges.score>0).sum())})
        mean_ap_lift=float(np.mean([x["ap"]-x["positives"]/x["n_pairs"] for x in rows]))
        mean_f1=float(np.mean([x["f1_at_k"] for x in rows]))
        results.append({"config":name,"params":changes,"macro_ap_lift":mean_ap_lift,
                        "macro_f1":mean_f1,"contexts":rows})
        print(name,"AP lift",round(mean_ap_lift,4),"F1",round(mean_f1,4),flush=True)
        (OUT/"development_results.json").write_text(json.dumps(results,indent=2),encoding="utf-8")
    selected=max(results,key=lambda x:(x["macro_ap_lift"],x["macro_f1"]))
    locked={"selected":selected["config"],"parameters":asdict(replace(base,**selected["params"])),
            "criterion":"maximum macro mean AP minus reference prevalence over four development contexts; F1 tie-break",
            "holdout":"CD8+ T with external tCD8 pCHi-C; not accessed during selection",
            "all_results":"development_results.json"}
    (OUT/"locked_config.json").write_text(json.dumps(locked,indent=2),encoding="utf-8")
    print("LOCKED",selected["config"],flush=True)

if __name__=="__main__":
    main()
