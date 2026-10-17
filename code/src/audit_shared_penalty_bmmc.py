"""Development-only audit of common penalty in nested predictive gain fits."""
from pathlib import Path
from dataclasses import replace

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

from heargrn.pipeline import Config, run_dataset
from run_bmmc_differential_case import TFS
from tune_edge_score_bmmc import DEVELOPMENT, files
from tune_parent_expansion_bmmc import input_for

OUT=Path("result/edge_score_search/shared_penalty_audit")

def main():
    rows=[]
    cfg=Config(modules=3,compare_static=False,parent_expansion="screened",
               lambda_ratio=.1,edge_score_mode="gain_rank",
               nested_penalty_policy="shared_full")
    for context in DEVELOPMENT:
        group=context.replace(" ","_").replace("+","plus")
        dest=OUT/group
        folder=(Path("result/bmmc_transitional_b_holdout/input")
                if context=="Transitional B" else input_for(context))
        if not (dest/"predicted_edges.csv").exists():
            run_dataset(folder,dest,cfg,tf_names=set(TFS))
        _,ref=files(context)
        edges=pd.read_csv(dest/"predicted_edges.csv")
        merged=ref.merge(edges,on=["regulator","target"],validate="one_to_one")
        y=merged.reference_positive.to_numpy(int)
        old_score=(merged.pred_gain.fillna(0).clip(lower=0)*merged.stability.fillna(0)).to_numpy(float)
        rows.append({"context":context,"pairs":len(y),"positives":int(y.sum()),
                     "candidate_recall":float(merged.loc[y.astype(bool),"candidate"].mean()),
                     "shared_oldscore_ap":float(average_precision_score(y,old_score)),
                     "shared_rank_ap":float(average_precision_score(y,merged.score))})
        print(context,round(rows[-1]["shared_oldscore_ap"],3),
              round(rows[-1]["shared_rank_ap"],3),flush=True)
    OUT.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(rows).to_csv(OUT/"development_metrics.csv",index=False)

if __name__=="__main__":
    main()
