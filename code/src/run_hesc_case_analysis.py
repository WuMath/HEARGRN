r"""Reproduce the hESC case panels using the same pipeline as the mouse case.

Existing fitted networks and cached enrichment (default):
    .\code\envs\.venv-umap\Scripts\python.exe .\code\src\run_hesc_case_analysis.py

Fit missing hESC networks and query fresh enrichment:
    .\code\envs\.venv-umap\Scripts\python.exe .\code\src\run_hesc_case_analysis.py --fit --refresh-enrichment

The second command can take a long time and fresh enrichment needs internet.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path


CODE = Path(__file__).resolve().parents[1]
SRC = CODE / "src"
ROOT = CODE / "result" / "independent_case_full_candidates_2026-10-08"
AUDIT = CODE / "result" / "independent_case_scope_audit_2026-10-08"
TAG = "full_input_screen64_budget1000"
CONTEXTS = ("0-24 h", "36 h", "72-96 h")


def slug(context: str) -> str:
    return context.replace(" ", "_").replace("-", "_")


def run_script(name: str, *arguments: str, dry_run: bool = False) -> None:
    command = [sys.executable, str(SRC / name), *arguments]
    print("RUN", subprocess.list2cmdline(command), flush=True)
    if not dry_run:
        subprocess.run(command, cwd=CODE, check=True)


def fit_status(context: str) -> Path:
    return ROOT / "human" / slug(context) / TAG / "run_status.json"


def is_complete(context: str) -> bool:
    status_path = fit_status(context)
    if not status_path.is_file():
        return False
    status = json.loads(status_path.read_text(encoding="utf-8"))
    return (status.get("status") == "complete"
            and (status_path.parent / "predicted_edges.csv").is_file())


def fit_missing(dry_run: bool) -> None:
    run_script("audit_case_candidate_scope.py", "--study", "human",
               dry_run=dry_run)
    if not dry_run:
        summary = json.loads((AUDIT / "human_summary.json").read_text(encoding="utf-8"))
        if tuple(summary["source_contexts"]) != CONTEXTS:
            raise ValueError("Unexpected hESC time windows in candidate audit")
    for context in CONTEXTS:
        if is_complete(context) and not dry_run:
            print(f"SKIP fit {context}: complete", flush=True)
            continue
        run_script(
            "run_case_full_candidates.py", "human", context,
            "--evidence-budget", "1000", "--screen-repeats", "3",
            "--fit-iterations", "50", "--output-tag", TAG,
            "--pair-mandatory", "--gene-priority-bonus", "1.0",
            "--screen-marginal-weight", "0.1",
            "--max-gene-competitors", "64", dry_run=dry_run,
        )


def require_fits() -> None:
    missing = [context for context in CONTEXTS if not is_complete(context)]
    if missing:
        raise FileNotFoundError(
            f"hESC fits are incomplete for {missing}; rerun with --fit"
        )


def output_files() -> list[Path]:
    enrichment = ROOT / TAG / "enrichment"
    return [
        ROOT / "composite_panels" / "human_umap.pdf",
        ROOT / "expression_specificity" / "human_aligned_tf_bubbles.pdf",
        ROOT / "expression_specificity" / "human_specific_tf_target_strength.pdf",
        ROOT / "expression_specificity" / "human_all_specific_expression.pdf",
        enrichment / "human_go_bp.pdf",
        enrichment / "human_kegg.pdf",
        ROOT / "human" / TAG / "summary.json",
    ]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fit", action="store_true",
                        help="Run the hESC candidate audit and fit missing time windows")
    enrichment = parser.add_mutually_exclusive_group()
    enrichment.add_argument("--refresh-enrichment", action="store_true",
                            help="Query g:Profiler again; requires internet")
    enrichment.add_argument("--skip-enrichment", action="store_true",
                            help="Skip GO/KEGG analysis and its saved plots")
    parser.add_argument("--dry-run", action="store_true",
                        help="Print the commands without running them")
    args = parser.parse_args()

    if args.fit:
        fit_missing(args.dry_run)
    if not args.dry_run:
        require_fits()
    run_script("summarize_full_case_grn.py", "--study", "human",
               dry_run=args.dry_run)
    run_script("render_full_case_umaps.py", "--study", "human",
               dry_run=args.dry_run)
    run_script("plot_hesc_specificity_matrices.py", dry_run=args.dry_run)
    if not args.skip_enrichment:
        if args.refresh_enrichment:
            run_script("analyze_full_case_enrichment.py", "--study", "human",
                       dry_run=args.dry_run)
        else:
            cached = ROOT / TAG / "enrichment" / "human_all_terms.csv"
            if not cached.is_file() and not args.dry_run:
                raise FileNotFoundError(
                    f"Missing cached enrichment: {cached}; use --refresh-enrichment"
                )
            run_script("analyze_full_case_enrichment.py", "--plot-existing",
                       "human", dry_run=args.dry_run)

    if not args.dry_run:
        expected = output_files()[:4]
        if not args.skip_enrichment:
            expected.extend(output_files()[4:6])
        expected.append(output_files()[6])
        missing = [str(path) for path in expected if not path.is_file()]
        if missing:
            raise FileNotFoundError("Expected outputs were not created: " + ", ".join(missing))
    print("hESC outputs:", flush=True)
    for path in output_files():
        if not args.skip_enrichment or "enrichment" not in str(path):
            print(path, flush=True)


if __name__ == "__main__":
    main()
