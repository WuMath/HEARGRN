"""Fit AbductGRN on every selected TF and DE gene in one BMMC context."""

import argparse
import json
import re
import time
from pathlib import Path

from heargrn.pipeline import Config, run_dataset

ROOT = Path("result/bmmc_full_benchmark")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cell-type", required=True)
    parser.add_argument("--evidence-budget", type=int, default=20000)
    parser.add_argument("--tau-module", type=float, default=1 / 3)
    parser.add_argument("--tau-gene", type=float, default=1 / 3)
    parser.add_argument("--lambda-ratio", type=float, default=.1)
    parser.add_argument("--lambda-module-screen", type=float)
    parser.add_argument("--lambda-gene-screen", type=float)
    parser.add_argument("--lambda-evidence", type=float)
    parser.add_argument("--basis-dim", type=int, default=4)
    parser.add_argument("--screen-repeats", type=int, default=3)
    parser.add_argument("--screen-fraction", type=float, default=.8)
    parser.add_argument("--cost-pred", type=float, default=1.0)
    parser.add_argument("--cost-stab", type=float, default=1.0)
    parser.add_argument("--cost-cond", type=float, default=1.0)
    parser.add_argument("--promoter-prior-path", type=str)
    parser.add_argument("--promoter-prior-weight", type=float, default=1.0)
    parser.add_argument("--promoter-atac-dir", type=str)
    parser.add_argument("--promoter-atac-weight", type=float, default=0.5)
    parser.add_argument("--promoter-rna-screen-bonus", type=float, default=0.1)
    parser.add_argument("--modules", type=int, default=3)
    parser.add_argument("--output-name", default="abductgrn")
    args = parser.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9_-]+", args.output_name):
        raise ValueError("Output name must be a single safe directory name")
    if args.output_name == "abductgrn" and (args.tau_module != 1 / 3 or
                                             args.tau_gene != 1 / 3 or
                                             args.lambda_ratio != .1 or
                                             args.lambda_module_screen is not None or
                                             args.lambda_gene_screen is not None or
                                             args.lambda_evidence is not None or
                                             args.basis_dim != 4 or
                                             args.screen_repeats != 3 or
                                             args.screen_fraction != .8 or
                                             args.cost_pred != 1.0 or
                                             args.cost_stab != 1.0 or
                                             args.cost_cond != 1.0 or
                                             args.promoter_prior_path is not None or
                                             args.promoter_prior_weight != 1.0 or
                                             args.promoter_atac_dir is not None or
                                             args.promoter_atac_weight != 0.5 or
                                             args.promoter_rna_screen_bonus != 0.1 or
                                             args.modules != 3 or
                                             args.evidence_budget != 20000):
        raise ValueError("Use a separate output name for a changed configuration")
    manifest = json.loads((ROOT / "full_benchmark_manifest.json").read_text())
    chosen = manifest["selection"][args.cell_type]
    group = args.cell_type.replace(" ", "_").replace("+", "plus")
    folder = ROOT / group
    dest = folder / args.output_name
    if (dest / "summary.json").exists() and (dest / "predicted_edges.csv").exists():
        print(args.cell_type, "completed output already exists", flush=True)
        return
    cfg = Config(modules=args.modules, lambda_ratio=args.lambda_ratio,
                 basis_dim=args.basis_dim,
                 screen_repeats=args.screen_repeats,
                 screen_fraction=args.screen_fraction,
                 lambda_module_screen=args.lambda_module_screen,
                 lambda_gene_screen=args.lambda_gene_screen,
                 lambda_evidence=args.lambda_evidence,
                 tau_module=args.tau_module, tau_gene=args.tau_gene,
                 cost_pred=args.cost_pred, cost_stab=args.cost_stab,
                 cost_cond=args.cost_cond,
                 promoter_prior_path=args.promoter_prior_path,
                 promoter_prior_weight=args.promoter_prior_weight,
                 promoter_atac_dir=args.promoter_atac_dir,
                 promoter_atac_weight=args.promoter_atac_weight,
                 promoter_rna_screen_bonus=args.promoter_rna_screen_bonus,
                 max_real_tfs=len(chosen["tfs"]),
                 max_real_targets=len(chosen["targets"]), parent_expansion="screened",
                 edge_score_mode="gain_rank", nested_penalty_policy="shared_full",
                 evidence_budget=float(args.evidence_budget), compare_static=False)
    dest.mkdir(parents=True, exist_ok=True)
    status_file = dest / "run_status.json"
    start = time.perf_counter()
    status_file.write_text(json.dumps({"status": "running", "cell_type": args.cell_type,
                                       "input_tfs": len(chosen["tfs"]),
                                       "input_targets": len(chosen["targets"]),
                                       "evidence_budget": args.evidence_budget,
                                       "tau_module": args.tau_module,
                                       "tau_gene": args.tau_gene,
                                       "lambda_ratio": args.lambda_ratio,
                                       "lambda_module_screen": args.lambda_module_screen,
                                       "lambda_gene_screen": args.lambda_gene_screen,
                                       "lambda_evidence": args.lambda_evidence,
                                       "basis_dim": args.basis_dim,
                                       "screen_repeats": args.screen_repeats,
                                       "screen_fraction": args.screen_fraction,
                                       "cost_pred": args.cost_pred,
                                       "cost_stab": args.cost_stab,
                                       "cost_cond": args.cost_cond,
                                       "promoter_prior_path": args.promoter_prior_path,
                                       "promoter_prior_weight": args.promoter_prior_weight,
                                       "promoter_atac_dir": args.promoter_atac_dir,
                                       "promoter_atac_weight": args.promoter_atac_weight,
                                       "promoter_rna_screen_bonus": args.promoter_rna_screen_bonus,
                                       "modules": args.modules}, indent=2))
    try:
        summary = run_dataset(folder / "input", dest, cfg,
                              tf_names={x.upper() for x in chosen["tfs"]})
        if summary["candidate_regulators"] != len(chosen["tfs"]):
            raise AssertionError("Internal TF truncation")
        if summary["genes"] != chosen["n_input_genes"]:
            raise AssertionError("Internal gene truncation")
        if summary["target_genes"] != chosen["n_input_genes"] - len(chosen["tfs"]):
            raise AssertionError("Unexpected target exclusion")
        result = {"status": "complete", "wall_seconds": time.perf_counter() - start,
                  "evaluation_pairs_output": summary["evaluation_pairs"],
                  "candidate_edges": summary["candidate_edges"],
                  "evidence_queries": summary["measured_active_evidence"]["query_count"],
                  "evidence_budget": args.evidence_budget}
        status_file.write_text(json.dumps(result, indent=2))
        print(args.cell_type, result, flush=True)
    except Exception as exc:
        status_file.write_text(json.dumps({"status": "failed", "error": repr(exc),
                                           "wall_seconds": time.perf_counter() - start}, indent=2))
        raise


if __name__ == "__main__":
    main()
