"""Run AbductGRN on every audited expressed TF and DE target in one context.

Output is isolated from the previously published 9/10 x 150 case panels.
The default configuration preserves the existing RNA-only model settings;
overrides are explicit and recorded in run_status.json.
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import pandas as pd

from heargrn.pipeline import Config, run_dataset
from audit_case_candidate_scope import OUT as AUDIT_ROOT, groups_for


ROOT = Path("result/independent_case_full_candidates_2026-10-08")


def run(study: str, context: str, evidence_budget: float,
        screen_repeats: int, fit_iterations: int, output_tag: str,
        pair_mandatory: bool, gene_priority_bonus: float,
        screen_marginal_weight: float,
        max_gene_competitors: int | None) -> dict:
    groups = groups_for(study)
    if context not in groups:
        raise ValueError(f"Unknown context {context!r}; choose from {list(groups)}")
    audit = pd.read_csv(AUDIT_ROOT / f"{study}_candidate_genes.csv")
    subset = audit.loc[audit.context.eq(context)]
    tfs = subset.loc[subset.role.eq("expressed_TF"), "gene"].tolist()
    targets = subset.loc[subset.role.eq("differential_non_TF_target"), "gene"].tolist()
    if not tfs or not targets or set(tfs) & set(targets):
        raise ValueError("Missing or overlapping TF/target candidates")
    frame = groups[context]
    genes = tfs + targets
    if len(genes) != len(set(genes)) or any(g not in frame.index for g in genes):
        raise ValueError("Audit genes do not match source matrix")
    slug = context.replace(" ", "_").replace("-", "_")
    folder = ROOT / study / slug / output_tag
    folder.mkdir(parents=True, exist_ok=True)
    input_dir = folder / "input"
    input_dir.mkdir(exist_ok=True)
    frame.loc[genes].to_csv(input_dir / "ExpressionData.csv")
    cfg = Config(max_real_tfs=len(tfs), max_real_targets=len(targets),
                 parent_expansion="screened", compare_static=False,
                 calibration_fraction=0, evidence_budget=evidence_budget,
                 screen_repeats=screen_repeats, fit_iterations=fit_iterations,
                 complete_mandatory_evidence=pair_mandatory,
                 gene_priority_bonus=gene_priority_bonus,
                 screen_marginal_weight=screen_marginal_weight,
                 max_gene_competitors=max_gene_competitors)
    status = {"status": "running", "study": study, "context": context,
              "tfs": len(tfs), "targets": len(targets), "candidate_pairs": len(tfs)*len(targets),
              "config": {"evidence_budget": evidence_budget,
                         "screen_repeats": screen_repeats,
                         "fit_iterations": fit_iterations,
                         "complete_mandatory_evidence": pair_mandatory,
                         "gene_priority_bonus": gene_priority_bonus,
                         "screen_marginal_weight": screen_marginal_weight,
                         "max_gene_competitors": max_gene_competitors,
                         "parent_expansion": cfg.parent_expansion,
                         "lambda_ratio": cfg.lambda_ratio,
                         "basis_dim": cfg.basis_dim,
                         "screen_fraction": cfg.screen_fraction,
                         "inference_folds": cfg.inference_folds,
                         "bootstraps": cfg.bootstraps}}
    status_path = folder / "run_status.json"
    status_path.write_text(json.dumps(status, indent=2), encoding="utf-8")
    start = time.perf_counter()
    try:
        summary = run_dataset(input_dir, folder, cfg, tf_names=set(tfs))
        if summary["candidate_regulators"] != len(tfs) or summary["target_genes"] != len(targets):
            raise AssertionError("Internal TF or target truncation")
        if summary["evaluation_pairs"] != len(tfs)*len(targets):
            raise AssertionError("Incomplete output pair universe")
        status.update(status="complete", wall_seconds=time.perf_counter()-start,
                      candidate_edges=summary["candidate_edges"],
                      supported_edges=summary["supported_edges"],
                      evidence_queries=summary["measured_active_evidence"]["query_count"])
        status_path.write_text(json.dumps(status, indent=2), encoding="utf-8")
        return status
    except Exception as exc:
        status.update(status="failed", wall_seconds=time.perf_counter()-start,
                      error=repr(exc))
        status_path.write_text(json.dumps(status, indent=2), encoding="utf-8")
        raise


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("study", choices=["mouse", "human"])
    parser.add_argument("context")
    parser.add_argument("--evidence-budget", type=float, default=1e6)
    parser.add_argument("--screen-repeats", type=int, default=3)
    parser.add_argument("--fit-iterations", type=int, default=100)
    parser.add_argument("--output-tag", default="full_native")
    parser.add_argument("--pair-mandatory", action="store_true")
    parser.add_argument("--gene-priority-bonus", type=float, default=0.0)
    parser.add_argument("--screen-marginal-weight", type=float, default=0.0)
    parser.add_argument("--max-gene-competitors", type=int)
    args = parser.parse_args()
    print(json.dumps(run(args.study, args.context, args.evidence_budget,
                         args.screen_repeats, args.fit_iterations, args.output_tag,
                         args.pair_mandatory, args.gene_priority_bonus,
                         args.screen_marginal_weight,
                         args.max_gene_competitors), indent=2),
          flush=True)


if __name__ == "__main__":
    main()
