"""Two synthetic BEELINE topologies with an all-gene regulator diagnostic policy."""

from heargrn.paths import data_path, cellline_path

import json
from dataclasses import replace
from pathlib import Path

from heargrn.pipeline import Config, run_dataset


DATA = data_path('BEELINE-data/inputs/Synthetic')
OUT = Path("result/followup_synthetic")
CFG = replace(Config(), compare_static=True, calibration_fraction=0.25)


def main():
    summaries = []
    for family in ("dyn-BF", "dyn-TF"):
        for repeat in range(1, 11):
            name = f"{family}-500-{repeat}"
            result = run_dataset(DATA / family / name,
                                 OUT / name, CFG, tf_names=None)
            summaries.append(result)
            print(f"{name} AP={result['average_precision']:.3f} "
                  f"static_AP={result['static_all_screened_evidence']['average_precision']:.3f}",
                  flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "summaries.json").write_text(json.dumps(summaries, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
