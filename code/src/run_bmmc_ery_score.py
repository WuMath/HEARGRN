"""Fit pre-score and locked score models on Erythroblast training RNA."""
import json
from pathlib import Path

from heargrn.pipeline import Config, run_dataset
from run_bmmc_differential_case import TFS

ROOT=Path("result/bmmc_ery_holdout")
LOCK=Path("result/edge_score_search/locked_config.json")

def main():
    lock=json.loads(LOCK.read_text(encoding="utf-8"))
    if lock["selected"]!="rank_gain100":
        raise AssertionError("unexpected changed ranking lock")
    prior=Config(modules=3,compare_static=False,parent_expansion="screened",lambda_ratio=.1)
    for name,cfg in (("original",prior),("locked_tuned",Config(**lock["parameters"]))):
        result=run_dataset(ROOT/"input",ROOT/name,cfg,tf_names=set(TFS))
        print(name,"candidate",result["candidate_edges"],
              "supported",result["supported_edges"],flush=True)

if __name__=="__main__":
    main()
