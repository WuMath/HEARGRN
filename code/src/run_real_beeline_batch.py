"""RNA-only runs on seven BEELINE real datasets, then separate partial ChIP evaluation."""

from heargrn.paths import data_path, cellline_path

import csv
import json
from dataclasses import replace
from pathlib import Path

from heargrn.pipeline import Config, run_dataset
from evaluate_external import evaluate


DATA = data_path('BEELINE-data/inputs/scRNA-Seq')
NETWORKS = data_path('official_beeline_v4/extracted')
OUT = Path("result/followup_real_beeline")
CASES = {
    "hESC": ("human", "hESC-ChIP-seq-network.csv"),
    "hHep": ("human", "HepG2-ChIP-seq-network.csv"),
    "mDC": ("mouse", "mDC-ChIP-seq-network.csv"),
    "mESC": ("mouse", "mESC-ChIP-seq-network.csv"),
    "mHSC-E": ("mouse", "mHSC-ChIP-seq-network.csv"),
    "mHSC-GM": ("mouse", "mHSC-ChIP-seq-network.csv"),
    "mHSC-L": ("mouse", "mHSC-ChIP-seq-network.csv"),
}


def names(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return {row["TF"].upper() for row in csv.DictReader(stream)}


def main():
    cfg = replace(Config(), compare_static=True, calibration_fraction=0.25)
    all_results = []
    for case, (species, reference_file) in CASES.items():
        folder = DATA / case
        external_tfs = names(NETWORKS / f"{species}-tfs.csv")
        target = OUT / case
        summary = run_dataset(folder, target, cfg, tf_names=external_tfs)
        reference = NETWORKS / "Networks" / species / reference_file
        try:
            result = evaluate(target / "predicted_edges.csv", reference,
                              folder / "ExpressionData.csv", target / "chip_evaluation.json")
            coverage = result["known_reference_pairs"]
        except ValueError as exc:
            coverage = 0
            result = {"status": "not_evaluable", "reason": str(exc)}
            (target / "chip_evaluation.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
        all_results.append({"case": case, "species": species, "reference": reference_file,
                            "reference_mismatch_note": "HepG2 proxy for hHep" if case == "hHep" else None,
                            "summary": summary, "chip_evaluation": result})
        print(f"{case}: pairs={summary['evaluation_pairs']}, known={coverage}, "
              f"candidate={summary['candidate_edges']}, "
              f"active_cpu_ratio={summary['static_all_screened_evidence']['active_cpu_ratio']:.3f}",
              flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "batch_summary.json").write_text(json.dumps(all_results, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
