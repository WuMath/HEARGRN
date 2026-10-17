"""Fit locked tuned and original AbductGRN models on reserved CD8 training RNA."""
import json
from pathlib import Path

from heargrn.pipeline import Config, run_dataset

ROOT=Path("result/bmmc_cd8_holdout")
LOCK=Path("result/parameter_search_bmmc/locked_config.json")
TFS=("BACH2","BCL11B","JUN","FOS","IKZF1","RUNX1","LEF1","MEF2C","EBF1","PAX5","SPI1","CEBPA")

def main():
    lock=json.loads(LOCK.read_text(encoding="utf-8"))
    configs=(("original",Config(modules=3,compare_static=False)),
             ("locked_tuned",Config(**lock["parameters"])))
    for name,cfg in configs:
        dest=ROOT/name
        summary=run_dataset(ROOT/"input",dest,cfg,tf_names=set(TFS))
        print(name,"candidate",summary["candidate_edges"],
              "supported",summary["supported_edges"],flush=True)

if __name__=="__main__":
    main()
