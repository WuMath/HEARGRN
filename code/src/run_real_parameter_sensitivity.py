"""Expression-CV parameter sensitivity on real BEELINE RNA with partial ChIP checks."""

import json
from dataclasses import replace
from pathlib import Path

from heargrn.pipeline import Config, read_beeline_expression, run_dataset
from evaluate_external import evaluate
from run_paper_style_sensitivity import tune_on_discovery
from run_real_beeline_batch import CASES, DATA, NETWORKS, names


OUT = Path("result/paper_style_real_parameter_sensitivity")


def main() -> None:
    base = replace(Config(), calibration_fraction=0.25)
    OUT.mkdir(parents=True, exist_ok=True)
    records = []
    for case, (species, reference_file) in CASES.items():
        folder = DATA / case
        tf_names = names(NETWORKS / f"{species}-tfs.csv")
        genes, _, x = read_beeline_expression(folder / "ExpressionData.csv")
        tuned, cv = tune_on_discovery(x, genes, tf_names, base)
        (OUT / f"{case}_tuning.json").write_text(json.dumps(
            {"selected": {"basis_dim": tuned.basis_dim,
                          "lambda_ratio": tuned.lambda_ratio},
             "grid": cv, "criterion": "D-only two-fold normalized prediction MSE"}, indent=2),
            encoding="utf-8")
        destination = OUT / case
        summary = run_dataset(folder, destination, tuned, tf_names=tf_names)
        reference = NETWORKS / "Networks" / species / reference_file
        try:
            chip = evaluate(destination / "predicted_edges.csv", reference,
                            None, destination / "chip_evaluation.json")
            top20 = chip["methods"]["abductgrn"]["topk"][1]
            known = chip["known_reference_pairs"]
            hits = top20["known_hits_tie_expected"]
        except ValueError as exc:
            chip = {"status": "not_evaluable", "reason": str(exc)}
            (destination / "chip_evaluation.json").write_text(
                json.dumps(chip, indent=2), encoding="utf-8")
            known, hits = 0, None
        records.append({"case": case, "species": species,
                        "reference": reference_file,
                        "reference_mismatch_note": "HepG2 proxy for hHep" if case == "hHep" else None,
                        "basis_dim": tuned.basis_dim,
                        "lambda_ratio": tuned.lambda_ratio,
                        "evaluation_pairs": summary["evaluation_pairs"],
                        "candidate_edges": summary["candidate_edges"],
                        "known_reference_pairs": known,
                        "known_top20_hits_tie_expected": hits,
                        "prediction_file": str((destination / "predicted_edges.csv").resolve()),
                        "chip": chip})
        (OUT / "summary.json").write_text(json.dumps(records, indent=2), encoding="utf-8")
        print(case, "lambda", tuned.lambda_ratio, "basis", tuned.basis_dim,
              "known", known, "top20", hits, flush=True)


if __name__ == "__main__":
    main()
