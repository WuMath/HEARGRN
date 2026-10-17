"""One-time CD8 holdout check of the locked AbductGRN parameter choice."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

from evaluate_bmmc_motif_hic_reference import expected_topk

ROOT=Path("result/bmmc_cd8_holdout")
LOCK=Path("result/parameter_search_bmmc/locked_config.json")
MOTIFS=Path("result/bmmc_differential_case/hocomoco12_panel_motifs.tsv")

def main(expected_selected="lambda_010"):
    lock=json.loads(LOCK.read_text(encoding="utf-8"))
    if expected_selected is not None and lock["selected"]!=expected_selected:
        raise AssertionError("unexpected changed parameter lock")
    peaks=pd.read_csv(ROOT/"hic_heldout_peak_contacts.tsv",sep="\t")
    hits=pd.read_csv(ROOT/"hic_heldout_peak_motif_hits_p1e5.tsv",sep="\t")
    detection=pd.read_csv(ROOT/"heldout_tf_detection.tsv",sep="\t")
    eligible_tfs=set(detection.groupby("tf").detection_fraction.min().loc[lambda x:x>=.10].index)
    motif_tfs=set(pd.read_csv(MOTIFS,sep="\t").tf)
    tfs=sorted(eligible_tfs&motif_tfs)
    targets=sorted(set(peaks.target))
    reference=peaks.merge(hits,on="peak_id",how="inner")
    supported=set(zip(reference.tf,reference.target))
    original=pd.read_csv(ROOT/"original"/"predicted_edges.csv")
    tuned=pd.read_csv(ROOT/"locked_tuned"/"predicted_edges.csv")
    lookup={
        "AbductGRN-original":dict(zip(zip(original.regulator,original.target),original.score)),
        "AbductGRN-tuned":dict(zip(zip(tuned.regulator,tuned.target),tuned.score)),
    }
    tree=pd.read_csv(ROOT/"tree_baseline_edges.csv")
    for method,table in tree.groupby("method"):
        lookup[method]=dict(zip(zip(table.regulator,table.target),table.score))
    pando=pd.read_csv(ROOT/"pando_input"/"pando_coefficients.csv")
    pando=pando[pando.tf.isin(tfs)&pando.target.isin(targets)].copy()
    pando["value"]=pando.estimate.abs()
    lookup["Pando"]=pando.groupby(["tf","target"]).value.max().to_dict()
    figr=pd.read_csv(ROOT/"figr_input"/"figr_grn.csv")
    lookup["FigR"]={(r.Motif,r.DORC):abs(float(r.Score)) for r in figr.itertuples(index=False)}
    oracle=pd.read_csv(ROOT/"celloracle_grn.csv")
    lookup["CellOracle"]={(r.source,r.target):abs(float(r.coef_mean)) for r in oracle.itertuples(index=False)}
    pairs=[(tf,target) for tf in tfs for target in targets]
    y=np.array([int(pair in supported) for pair in pairs],dtype=int)
    if y.min()==y.max():
        raise ValueError("CD8 reference has only one label class")
    result=[]
    pair_rows=[]
    for method,scores_by_pair in lookup.items():
        score=np.array([float(scores_by_pair.get(pair,0.0)) for pair in pairs])
        k,p,r,f=expected_topk(y,score)
        result.append({"method":method,"n_pairs":len(y),"positives":int(y.sum()),
                       "prevalence":float(y.mean()),"top_k":k,
                       "ap":float(average_precision_score(y,score)),
                       "auroc":float(roc_auc_score(y,score)),
                       "precision_at_k":p,"recall_at_k":r,"f1_at_k":f,
                       "nonzero_predictions":int((score>0).sum())})
        for pair,label,value in zip(pairs,y,score):
            pair_rows.append({"method":method,"regulator":pair[0],"target":pair[1],
                              "reference_positive":label,"score":value})
    pd.DataFrame(result).to_csv(ROOT/"locked_holdout_metrics.csv",index=False)
    pd.DataFrame(pair_rows).to_csv(ROOT/"locked_holdout_pairs.csv",index=False)
    reference.to_csv(ROOT/"locked_holdout_supporting_intervals.csv",index=False)
    candidate_rows=[]
    for method,edges in (("AbductGRN-original",original),("AbductGRN-tuned",tuned)):
        eligible=pd.DataFrame(pairs,columns=["regulator","target"])
        eligible["reference_positive"]=y
        eligible=eligible.merge(edges[["regulator","target","candidate","state","score"]],
                                on=["regulator","target"],how="left",validate="one_to_one")
        if eligible.candidate.isna().any():
            raise AssertionError("candidate audit lacks eligible edges")
        positives=eligible.reference_positive.eq(1)
        candidate_rows.append({"method":method,"eligible_pairs":len(eligible),
                               "reference_positives":int(positives.sum()),
                               "candidate_edges_all":int(edges.candidate.sum()),
                               "candidate_edges_eligible":int(eligible.candidate.sum()),
                               "positive_candidates":int(eligible.loc[positives,"candidate"].sum()),
                               "positive_candidate_recall":float(eligible.loc[positives,"candidate"].mean()),
                               "positive_nonzero_scores":int((eligible.loc[positives,"score"]>0).sum()),
                               "positive_supported_states":int(eligible.loc[positives,"state"].eq("Supported").sum())})
    pd.DataFrame(candidate_rows).to_csv(ROOT/"locked_holdout_candidate_audit.csv",index=False)
    print("TFs",tfs,"targets",len(targets),"reference positives",int(y.sum()))
    print(pd.DataFrame(result)[["method","ap","precision_at_k","recall_at_k","f1_at_k"]].to_string(index=False))

if __name__=="__main__":
    main()
