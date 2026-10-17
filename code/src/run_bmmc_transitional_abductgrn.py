"""Fit original and development-locked rules on reserved transitional B RNA."""
import json
from pathlib import Path

from heargrn.pipeline import Config, run_dataset
from run_bmmc_differential_case import TFS

ROOT = Path("result/bmmc_transitional_b_holdout")
LOCK = Path("result/parent_expansion_search/locked_config.json")

def main():
    lock = json.loads(LOCK.read_text(encoding="utf-8"))
    if lock["selected"] != "screened_lambda010":
        raise AssertionError("unexpected changed parameter lock")
    for name, cfg in (("original", Config(modules=3, compare_static=False)),
                      ("locked_tuned", Config(**lock["parameters"]))):
        result = run_dataset(ROOT / "input", ROOT / name, cfg, tf_names=set(TFS))
        print(name, "candidate", result["candidate_edges"],
              "supported", result["supported_edges"], flush=True)

if __name__ == "__main__":
    main()
