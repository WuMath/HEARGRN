"""Collect comparable structural-reference scores with explicit run variants."""
import json
from pathlib import Path

import pandas as pd

OUT=Path("result/current_method_score_table.csv")
FOUR=Path("result/bmmc_differential_case/motif_hic_expressed_reference_metrics.csv")
DEV=Path("result/edge_score_search/development_results.json")
FOLDERS={
    "CD8+ T": "bmmc_cd8_holdout",
    "Transitional B": "bmmc_transitional_b_holdout",
    "Erythroblast": "bmmc_ery_holdout",
    "Proerythroblast": "bmmc_proery_holdout",
    "CD16+ Mono": "bmmc_cd16_exploratory",
}
STATUS={
    "CD8+ T":"development_viewed",
    "Transitional B":"development_viewed",
    "Erythroblast":"reference_sparse_1_positive",
    "Proerythroblast":"reference_sparse_2_positives",
    "CD16+ Mono":"exploratory_Mon_subtype_mismatch",
}

def row(context,method,n,p,k,ap,precision,recall,f1,source,status,candidate_recall=None):
    return {"cell_type":context,"status":status,"method":method,
            "n_pairs":int(n),"reference_positives":int(p),"prevalence":float(p/n),
            "top_k":int(k),"ap":float(ap),"precision_at_k":float(precision),
            "recall_at_k":float(recall),"f1_at_k":float(f1),
            "candidate_positive_recall":candidate_recall,"source":source}

def main():
    rows=[]
    four=pd.read_csv(FOUR)
    four=four[four.reference.eq("contact_ATAC_motif_p1e5")]
    for x in four.itertuples():
        method="AbductGRN-original-gate" if x.method=="AbductGRN" else x.method
        rows.append(row(x.cell_type,method,x.n_pairs,x.positives,x.top_k,x.ap,
                        x.precision_at_k,x.recall_at_k,x.f1_at_k,str(FOUR),"development_viewed"))
    development=json.loads(DEV.read_text(encoding="utf-8"))
    for config,method in (("old_score","AbductGRN-screened-old-score"),
                          ("rank_gain100","AbductGRN-screened-rank")):
        selected=next(r for r in development if r["config"]==config)
        for x in selected["contexts"]:
            rows.append(row(x["context"],method,x["n_pairs"],x["positives"],x["top_k"],
                            x["ap"],x["precision_at_k"],x["recall_at_k"],x["f1_at_k"],
                            str(DEV),"development_viewed",candidate_recall=1.0))
    for context,folder in FOLDERS.items():
        root=Path("result")/folder
        metrics=pd.read_csv(root/"locked_holdout_metrics.csv")
        audit=pd.read_csv(root/"locked_holdout_candidate_audit.csv")
        for x in metrics.itertuples():
            if x.method=="AbductGRN-original":
                if context in ("CD8+ T","Transitional B"):
                    method="AbductGRN-original-gate"
                else:
                    method="AbductGRN-screened-old-score"
            elif x.method=="AbductGRN-tuned":
                if context in ("CD8+ T","Transitional B"):
                    continue  # Earlier penalty-only run; retained in its original file.
                method="AbductGRN-screened-rank"
            else:
                method=x.method
            candidate=None
            match=audit.loc[audit.method.eq(x.method)]
            if len(match):
                candidate=float(match.iloc[0].positive_candidate_recall)
            rows.append(row(context,method,x.n_pairs,x.positives,x.top_k,x.ap,
                            x.precision_at_k,x.recall_at_k,x.f1_at_k,
                            str(root/"locked_holdout_metrics.csv"),STATUS[context],candidate))
    frame=pd.DataFrame(rows)
    frame=frame.drop_duplicates(["cell_type","method"],keep="last")
    expected={"AbductGRN-original-gate","AbductGRN-screened-old-score",
              "AbductGRN-screened-rank","GENIE3","GRNBoost2","Pando","FigR","CellOracle"}
    assert set(frame.method)==expected
    assert not frame.duplicated(["cell_type","method"]).any()
    frame.to_csv(OUT,index=False)
    print("rows",len(frame),"contexts",frame.cell_type.nunique(),"output",OUT)

if __name__=="__main__":
    main()
