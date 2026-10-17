"""Sensitivity analysis excluding TFs with <10% RNA detection in either held-out donor."""
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

from evaluate_bmmc_motif_hic_reference import METHODS, ROOT, expected_topk

def main():
    data = pd.read_csv(ROOT / "motif_hic_reference_pairs.csv")
    detection = pd.read_csv(ROOT / "heldout_tf_detection.csv")
    eligible = detection.groupby(["cell_type","tf"]).detection_fraction.min().reset_index()
    eligible = eligible[eligible.detection_fraction >= .10]
    data = data.merge(eligible, left_on=["cell_type","regulator"],
                      right_on=["cell_type","tf"], how="inner").drop(columns=["tf"])
    data.to_csv(ROOT / "motif_hic_expressed_reference_pairs.csv",index=False)
    rows = []
    for (reference, context), subset in data.groupby(["reference","cell_type"]):
        y = subset.reference_positive.to_numpy(dtype=int)
        if y.min()==y.max():
            continue
        for method,column in METHODS.items():
            scores = subset[column].to_numpy(dtype=float)
            k,p,r,f = expected_topk(y,scores)
            rows.append({"reference":reference,"cell_type":context,"method":method,
                         "n_pairs":len(y),"positives":int(y.sum()),"prevalence":float(y.mean()),
                         "top_k":k,"precision_at_k":p,"recall_at_k":r,"f1_at_k":f,
                         "ap":float(average_precision_score(y,scores)),
                         "auroc":float(roc_auc_score(y,scores))})
    metrics = pd.DataFrame(rows)
    metrics.to_csv(ROOT / "motif_hic_expressed_reference_metrics.csv",index=False)
    print(metrics[metrics.reference.eq("contact_ATAC_motif_p1e5")][
        ["cell_type","method","n_pairs","positives","ap","precision_at_k","recall_at_k","f1_at_k"]].to_string(index=False))

if __name__ == "__main__":
    main()
