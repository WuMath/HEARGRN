"""Apply expression-only tuning to locked K562 and BMMC validation designs."""

import csv
import json
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

from heargrn.pipeline import Config, read_beeline_expression, run_dataset
from run_paper_style_sensitivity import tune_on_discovery


OUT = Path("result/paper_style_functional_sensitivity")
CASES = {
    "K562": (Path("result/followup_dixit/K562_control_input"),
             Path("result/followup_dixit/selected_tfs.csv"),
             Path("result/followup_dixit/perturb_response_reference.csv"),
             "absolute_delta"),
    "BMMC": (Path("result/followup_bmmc/CD4_T_activated_RNA_input"),
             Path("result/followup_bmmc/selected_tfs.csv"),
             Path("result/followup_bmmc/heldout_promoter_association.csv"),
             "mean_absolute_rho"),
}


def csv_rows(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    base = replace(Config(), calibration_fraction=0.25)
    results = []
    for case, (folder, tf_file, reference_file, effect_key) in CASES.items():
        tf_names = {row["TF"].upper() for row in csv_rows(tf_file)}
        genes, _, x = read_beeline_expression(folder / "ExpressionData.csv")
        tuned, cv = tune_on_discovery(x, genes, tf_names, base)
        destination = OUT / case
        summary = run_dataset(folder, destination, tuned, tf_names=tf_names)
        reference = {(row["regulator"], row["target"]): row
                     for row in csv_rows(reference_file) if row[effect_key] not in ("", "None")}
        predictions = csv_rows(destination / "predicted_edges.csv")
        included = [row for row in predictions
                    if (row["regulator"], row["target"]) in reference]
        scores = np.asarray([float(row["score"]) for row in included])
        effects = np.asarray([float(reference[(row["regulator"], row["target"])][effect_key])
                              for row in included])
        rho = spearmanr(scores, effects).statistic
        order = np.argsort(-scores, kind="stable")
        row = {"case": case, "basis_dim": tuned.basis_dim,
               "lambda_ratio": tuned.lambda_ratio,
               "cv_grid": cv, "evaluable_pairs": len(included),
               "score_vs_absolute_effect_spearman": None if np.isnan(rho) else float(rho),
               "top10_mean_absolute_effect": float(effects[order[:10]].mean()),
               "overall_mean_absolute_effect": float(effects.mean()),
               "candidate_edges": summary["candidate_edges"],
               "effect_interpretation": ("perturbation response, including indirect effects" if case == "K562"
                                         else "held-out-donor promoter accessibility association; not direct TF binding")}
        results.append(row)
        (OUT / "summary.json").write_text(json.dumps(results, indent=2), encoding="utf-8")
        print(case, "lambda", tuned.lambda_ratio, "basis", tuned.basis_dim,
              "rho", row["score_vs_absolute_effect_spearman"], flush=True)


if __name__ == "__main__":
    main()
