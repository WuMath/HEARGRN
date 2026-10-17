"""Additional curated simulation families with independent JASPAR TF annotation."""

from heargrn.paths import data_path, cellline_path

import json
from dataclasses import replace
from pathlib import Path

from heargrn.pipeline import Config, jaspar_tf_names, run_dataset


DATA = data_path('BEELINE-data/inputs/Curated')
OUT = Path("result/followup_mcad_vsc")
TF = jaspar_tf_names(data_path('JASPAR2026_CORE_vertebrates_non-redundant_pfms.meme'))
CFG = replace(Config(), compare_static=True, calibration_fraction=0.25)


def main():
    summaries = []
    for family in ("mCAD", "VSC"):
        for repeat in range(1, 11):
            name = f"{family}-2000-{repeat}"
            result = run_dataset(DATA / family / name, OUT / name, CFG, tf_names=TF)
            summaries.append(result)
            print(f"{name} AP={result['average_precision']:.3f} "
                  f"static_AP={result['static_all_screened_evidence']['average_precision']:.3f}",
                  flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "summaries.json").write_text(json.dumps(summaries, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
