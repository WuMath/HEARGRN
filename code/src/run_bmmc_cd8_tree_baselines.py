"""Run GENIE3 and GRNBoost2 on the reserved CD8 training cells only."""
import csv
from pathlib import Path

import numpy as np
import pandas as pd
from arboreto.algo import RF_KWARGS, SGBM_KWARGS
from arboreto.core import infer_partial_network

from heargrn.pipeline import read_beeline_expression

ROOT=Path("result/bmmc_cd8_holdout")
TFS=("BACH2","BCL11B","JUN","FOS","IKZF1","RUNX1","LEF1","MEF2C","EBF1","PAX5","SPI1","CEBPA")
TARGETS=("AFF3","VCAN","BANK1","PLCG2","SKAP1","LYN","CD74","INPP4B","BCL2","PRKCH","DPYD","PDE4D","PLXDC2","CAMK4","TNFAIP3","ANXA1","AOAH","FYN","CD69","TXNIP","NKG7","GZMB","IL7R","CCR7")

def main():
    genes,_,x=read_beeline_expression(ROOT/"input"/"ExpressionData.csv")
    tf_matrix=x[:,[genes.index(g) for g in TFS]]
    pairs=[(tf,g) for tf in TFS for g in TARGETS]
    rows=[]
    for method,kind,kwargs in (("GENIE3","RF",RF_KWARGS),("GRNBoost2","GBM",SGBM_KWARGS)):
        chunks=[infer_partial_network(kind,kwargs,tf_matrix,list(TFS),g,x[:,genes.index(g)],
                                      include_meta=False,seed=20261006) for g in TARGETS]
        frame=pd.concat(chunks,ignore_index=True)
        lookup={(r.TF,r.target):float(r.importance) for r in frame.itertuples(index=False)}
        rows.extend({"method":method,"regulator":tf,"target":g,"score":lookup.get((tf,g),0.0)}
                    for tf,g in pairs)
        print(method,"edges",len(lookup),flush=True)
    with (ROOT/"tree_baseline_edges.csv").open("w",newline="",encoding="utf-8") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader();writer.writerows(rows)

if __name__=="__main__":
    main()
