"""Exploratory parameter search for three BEELINE families; comparators are untouched.

The generating truth is used to inspect this development grid. Scores chosen
from this grid cannot be described as independent benchmark performance.
"""

from __future__ import annotations

from heargrn.paths import data_path, cellline_path

import argparse
import json
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

from heargrn.pipeline import Config, jaspar_tf_names, run_dataset
from score_bmmc_data_driven_benchmark import expected_topk


ROOT = Path(__file__).resolve().parents[1]
DATA = next((path for path in (
    data_path('BEELINE-data/inputs'),
    data_path('BEELINE-data/inputs'),
) if path.exists()), data_path('BEELINE-data/inputs'))
MOTIFS = next((path for path in (
    data_path('JASPAR2026_CORE_vertebrates_non-redundant_pfms.meme'),
    data_path('JASPAR2026_CORE_vertebrates_non-redundant_pfms.meme'),
) if path.exists()), data_path('JASPAR2026_CORE_vertebrates_non-redundant_pfms.meme'))
OUT = ROOT / "result" / "beeline_param_search_2026-10-12"
BASE = replace(Config(), modules=2, screen_repeats=3, bootstraps=3,
               tau_module=1 / 3, tau_gene=1 / 3)
CONFIGS = {
    "baseline_fresh": BASE,
    "broad_rank": replace(BASE, parent_expansion="screened", tau_module=0,
                          tau_gene=0, edge_score_mode="gain_rank"),
    "broad_rank_cond25": replace(BASE, parent_expansion="screened", tau_module=0,
                                 tau_gene=0, edge_score_mode="gain_rank",
                                 edge_score_cond_weight=.25),
    "broad_positive": replace(BASE, parent_expansion="screened", tau_module=0,
                               tau_gene=0),
    "supported_rank": replace(BASE, parent_expansion="supported", tau_module=0,
                              tau_gene=0, edge_score_mode="gain_rank"),
    "screened_rank": replace(BASE, parent_expansion="screened",
                             edge_score_mode="gain_rank"),
    "broad_rank_lambda10": replace(BASE, parent_expansion="screened", tau_module=0,
                                   tau_gene=0, lambda_ratio=.10,
                                   edge_score_mode="gain_rank"),
    "broad_rank_lambda50": replace(BASE, parent_expansion="screened", tau_module=0,
                                   tau_gene=0, lambda_ratio=.50,
                                   edge_score_mode="gain_rank"),
    "broad_shared_positive": replace(BASE, parent_expansion="screened",
                                     tau_module=0, tau_gene=0,
                                     nested_penalty_policy="shared_full"),
    "broad_shared_rank": replace(BASE, parent_expansion="screened",
                                 tau_module=0, tau_gene=0,
                                 nested_penalty_policy="shared_full",
                                 edge_score_mode="gain_rank"),
    "module1_positive": replace(BASE, modules=1, parent_expansion="screened",
                                tau_module=0, tau_gene=0),
    "module1_rank": replace(BASE, modules=1, parent_expansion="screened",
                            tau_module=0, tau_gene=0,
                            edge_score_mode="gain_rank"),
    "frac80_positive": replace(BASE, discovery_fraction=.8,
                               parent_expansion="screened",
                               tau_module=0, tau_gene=0),
    "frac40_positive": replace(BASE, discovery_fraction=.4,
                               parent_expansion="screened",
                               tau_module=0, tau_gene=0),
    "lambda50_positive": replace(BASE, parent_expansion="screened",
                                 tau_module=0, tau_gene=0, lambda_ratio=.5),
    "basis6_positive": replace(BASE, parent_expansion="screened",
                               tau_module=0, tau_gene=0, basis_dim=6),
    "broad_rank_cond50": replace(BASE, parent_expansion="screened", tau_module=0,
                                 tau_gene=0, edge_score_mode="gain_rank",
                                 edge_score_cond_weight=.5),
    "broad_rank_cond100": replace(BASE, parent_expansion="screened", tau_module=0,
                                  tau_gene=0, edge_score_mode="gain_rank",
                                  edge_score_cond_weight=1),
    "broad_cond_lambda0": replace(BASE, parent_expansion="screened", tau_module=0,
                                  tau_gene=0, lambda_ratio=0,
                                  edge_score_mode="gain_rank",
                                  edge_score_cond_weight=1),
    "broad_cond_lambda50": replace(BASE, parent_expansion="screened", tau_module=0,
                                   tau_gene=0, lambda_ratio=.5,
                                   edge_score_mode="gain_rank",
                                   edge_score_cond_weight=1),
    "lambda0_positive": replace(BASE, parent_expansion="screened", tau_module=0,
                                tau_gene=0, lambda_ratio=0),
    "lambda75_positive": replace(BASE, parent_expansion="screened", tau_module=0,
                                 tau_gene=0, lambda_ratio=.75),
    "screen75_evidence25": replace(BASE, parent_expansion="supported",
                                   lambda_module_screen=.75,
                                   lambda_gene_screen=.75,
                                   lambda_evidence=.25),
    "screen25_evidence75": replace(BASE, parent_expansion="supported",
                                   lambda_module_screen=.25,
                                   lambda_gene_screen=.25,
                                   lambda_evidence=.75),
    "screen75_evidence75": replace(BASE, parent_expansion="supported",
                                   lambda_module_screen=.75,
                                   lambda_gene_screen=.75,
                                   lambda_evidence=.75),
    "screen50_evidence75": replace(BASE, parent_expansion="supported",
                                   lambda_module_screen=.50,
                                   lambda_gene_screen=.50,
                                   lambda_evidence=.75),
    "screen75_evidence50": replace(BASE, parent_expansion="supported",
                                   lambda_module_screen=.75,
                                   lambda_gene_screen=.75,
                                   lambda_evidence=.50),
    "screen10_evidence75": replace(BASE, parent_expansion="supported",
                                   lambda_module_screen=.10,
                                   lambda_gene_screen=.10,
                                   lambda_evidence=.75),
    "lambda75_boot10": replace(BASE, parent_expansion="screened", tau_module=0,
                               tau_gene=0, lambda_ratio=.75, bootstraps=10),
    "lambda75_boot20": replace(BASE, parent_expansion="screened", tau_module=0,
                               tau_gene=0, lambda_ratio=.75, bootstraps=20),
    "lambda75_screen10": replace(BASE, screen_repeats=10, lambda_ratio=.75,
                                 tau_module=.1, tau_gene=.1),
    "lambda75_boot10_screen10": replace(BASE, screen_repeats=10,
                                        bootstraps=10, lambda_ratio=.75,
                                        tau_module=.1, tau_gene=.1),
}
FAMILIES = (("Curated", "GSD", 2000), ("Curated", "HSC", 2000),
            ("Synthetic", "dyn-CY", 500))


def score_output(folder: Path, result: Path) -> dict[str, float]:
    truth_frame = pd.read_csv(folder / "refNetwork.csv")
    truth = set(zip(truth_frame.Gene1.astype(str), truth_frame.Gene2.astype(str)))
    frame = pd.read_csv(result / "predicted_edges.csv")
    labels = np.array([int(pair in truth) for pair in
                       zip(frame.regulator.astype(str), frame.target.astype(str))])
    values = frame.score.to_numpy(float)
    k, precision, recall, f1 = expected_topk(labels, values)
    b2 = .01
    f01 = ((1 + b2) * precision * recall / (b2 * precision + recall)
           if precision + recall else 0.0)
    return {"n_pairs": len(frame), "n_positives": int(labels.sum()), "top_k": k,
            "precision": precision, "recall": recall, "f1": f1,
            "f01": f01, "auroc": roc_auc_score(labels, values),
            "nonzero": int((values > 0).sum())}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--repeats", type=int, nargs="+", default=[1])
    parser.add_argument("--configs", nargs="+", choices=CONFIGS,
                        default=list(CONFIGS))
    args = parser.parse_args()
    motif_names = jaspar_tf_names(MOTIFS)
    metrics_path = OUT / "development_metrics.csv"
    rows = (pd.read_csv(metrics_path).to_dict("records")
            if metrics_path.exists() else [])
    for config_name in args.configs:
        config = CONFIGS[config_name]
        for source, family, cells in FAMILIES:
            for repeat in args.repeats:
                key = f"{source}_{family}_{family}-{cells}-{repeat}"
                folder = DATA / source / family / f"{family}-{cells}-{repeat}"
                result = OUT / config_name / key
                if not (result / "predicted_edges.csv").exists():
                    run_dataset(folder, result, config,
                                tf_names=motif_names if source == "Curated" else None)
                metrics = score_output(folder, result)
                rows = [row for row in rows if not (row["config"] == config_name
                        and row["family"] == family and row["repeat"] == repeat)]
                rows.append({"config": config_name, "family": family,
                             "repeat": repeat, **metrics})
                print(config_name, family, repeat,
                      f"F1={metrics['f1']:.3f} AUROC={metrics['auroc']:.3f}", flush=True)
        pd.DataFrame(rows).sort_values(["config", "family", "repeat"]).to_csv(
            metrics_path, index=False)
    (OUT / "manifest.json").write_text(json.dumps({
        "status": "exploratory_truth_viewed_parameter_grid",
        "warning": "Generating truth labels are used to inspect this grid; selected results are not independent benchmark evidence.",
        "full_cells_per_repeat": True,
        "model_internal_discovery_inference_split_retained": True,
        "comparator_predictions_untouched": True,
        "configs": {name: asdict(config) for name, config in CONFIGS.items()},
        "evaluated_config_repeat_pairs": sorted({(row["config"], row["repeat"])
                                                  for row in rows}),
    }, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
