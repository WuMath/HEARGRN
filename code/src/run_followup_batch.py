"""Run prespecified GSD and HSC repeats with measured cost and calibration."""

from heargrn.paths import data_path, cellline_path

import json
from dataclasses import replace
from pathlib import Path

from heargrn.pipeline import Config, jaspar_tf_names, run_dataset


DATA = data_path('BEELINE-data/inputs/Curated')
OUT = Path("result/followup_gsd_hsc")
TF = jaspar_tf_names(data_path('JASPAR2026_CORE_vertebrates_non-redundant_pfms.meme'))
CFG = replace(Config(), compare_static=True, calibration_fraction=0.25)


def main() -> None:
    summaries = []
    for family in ("GSD", "HSC"):
        for repeat in range(1, 11):
            name = f"{family}-2000-{repeat}"
            source = DATA / family / name
            if not source.is_dir():
                raise FileNotFoundError(source)
            summary = run_dataset(source, OUT / name, CFG, tf_names=TF)
            summaries.append(summary)
            static = summary["static_all_screened_evidence"]
            print(f"{name} AP={summary['average_precision']:.3f} "
                  f"static_AP={static['average_precision']:.3f} "
                  f"CPU_ratio={static['active_cpu_ratio']:.3f} "
                  f"BY={summary['predictive_calibration']['by_discoveries']}", flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "summaries.json").write_text(json.dumps(summaries, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
