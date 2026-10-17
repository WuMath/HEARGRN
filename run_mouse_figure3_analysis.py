"""Run the mouse HSPC analysis and render Figure 3 panels as separate PDFs.

From the project root::

    python run_mouse_figure3_analysis.py

Completed GRN fits with the recorded settings are reused. Pass
``--force-network`` to refit all three mouse trajectories. The script never
copies files into paper/figures and never compiles LaTeX.
"""

from __future__ import annotations

from heargrn.paths import data_path, cellline_path

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path


WORKSPACE = Path(__file__).resolve().parent
CODE = WORKSPACE / "code"
DATA = data_path('')
AUDIT = CODE / "result" / "independent_case_scope_audit_2026-10-08"
RESULT = CODE / "result" / "independent_case_full_candidates_2026-10-08"
OUTPUT = CODE / "paper_result"
TAG = "full_input_screen64_budget1000"
CONTEXTS = (("mHSC-E", "mHSC_E"),
            ("mHSC-GM", "mHSC_GM"),
            ("mHSC-L", "mHSC_L"))
EXPECTED_CONFIG = {
    "evidence_budget": 1000,
    "screen_repeats": 3,
    "fit_iterations": 50,
    "complete_mandatory_evidence": True,
    "gene_priority_bonus": 1.0,
    "screen_marginal_weight": 0.1,
    "max_gene_competitors": 64,
}
PANELS = {
    "fig3a_umap.pdf": RESULT / "composite_panels" / "mouse_umap.pdf",
    "fig3b_tf_targets.pdf": RESULT / "expression_specificity" / "mouse_aligned_tf_bubbles.pdf",
    "fig3c_tf_target_scores.pdf": RESULT / "expression_specificity" / "mouse_specific_tf_target_strength.pdf",
    "fig3d_gene_expression.pdf": RESULT / "expression_specificity" / "mouse_all_specific_expression.pdf",
    "fig3e_go_bp.pdf": RESULT / TAG / "enrichment" / "mouse_go_bp.pdf",
    "fig3f_kegg.pdf": RESULT / TAG / "enrichment" / "mouse_kegg.pdf",
}


def run(*args: str) -> None:
    print("+", " ".join(args), flush=True)
    subprocess.run(args, cwd=CODE, check=True)


def check_inputs() -> None:
    required = [
        *(DATA / "BEELINE-data" / "inputs" / "scRNA-Seq" / context /
          "ExpressionData.csv" for context, _ in CONTEXTS),
        DATA / "official_beeline_v4" / "extracted" / "mouse-tfs.csv",
        DATA / "JASPAR2026_CORE_vertebrates_non-redundant_pfms.meme",
    ]
    missing = [path for path in required if not path.is_file()]
    if missing:
        raise FileNotFoundError("Missing required input(s):\n" +
                                "\n".join(str(path) for path in missing))


def reusable_run(context: str, slug: str, scope: dict) -> bool:
    folder = RESULT / "mouse" / slug / TAG
    status_file = folder / "run_status.json"
    if not status_file.is_file() or not (folder / "predicted_edges.csv").is_file():
        return False
    status = json.loads(status_file.read_text(encoding="utf-8"))
    config = status.get("config", {})
    return (status.get("status") == "complete"
            and status.get("context") == context
            and status.get("tfs") == scope["expressed_annotated_tf"]
            and status.get("targets") == scope["differential_non_tf_targets"]
            and all(config.get(key) == value
                    for key, value in EXPECTED_CONFIG.items()))


def main(force_network: bool, check_only: bool) -> None:
    check_inputs()
    if check_only:
        summary_file = AUDIT / "mouse_summary.json"
        if summary_file.is_file():
            scope = json.loads(summary_file.read_text(encoding="utf-8"))["contexts"]
            for context, slug in CONTEXTS:
                print(f"{context}: {'reusable' if reusable_run(context, slug, scope[context]) else 'needs fit'}")
        print("Inputs found; no analysis or plots were run.")
        return

    # Discovery-only TF and differential target panels.
    run(sys.executable, "src/audit_case_candidate_scope.py", "--study", "mouse")
    scope = json.loads((AUDIT / "mouse_summary.json").read_text(
        encoding="utf-8"))["contexts"]

    # One RNA-only GRN per trajectory, with the parameters used by Figure 3.
    for context, slug in CONTEXTS:
        if not force_network and reusable_run(context, slug, scope[context]):
            print(f"SKIP {context}: matching complete GRN fit exists", flush=True)
            continue
        run(sys.executable, "src/run_case_full_candidates.py", "mouse", context,
            "--evidence-budget", "1000", "--screen-repeats", "3",
            "--fit-iterations", "50", "--output-tag", TAG,
            "--pair-mandatory", "--gene-priority-bonus", "1.0",
            "--screen-marginal-weight", "0.1",
            "--max-gene-competitors", "64")

    # Full-network counts, GO/KEGG queries, and the six separate figure panels.
    run(sys.executable, "src/summarize_full_case_grn.py", "--study", "mouse")
    run(sys.executable, "src/analyze_full_case_enrichment.py", "--study", "mouse")
    run(sys.executable, "src/render_full_case_umaps.py", "--study", "mouse")
    run(sys.executable, "src/plot_mouse_specificity_matrices.py")

    OUTPUT.mkdir(parents=True, exist_ok=True)
    for filename, source in PANELS.items():
        if not source.is_file():
            raise FileNotFoundError(f"Panel missing after analysis: {source}")
        destination = OUTPUT / filename
        shutil.copy2(source, destination)
        print(destination, flush=True)
    print("Copy the six PDFs into paper/figures before compiling LaTeX.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--force-network", action="store_true",
                        help="Refit all mouse GRNs even if matching runs exist")
    parser.add_argument("--check", action="store_true",
                        help="Check inputs and cached GRN status without running analysis")
    arguments = parser.parse_args()
    main(arguments.force_network, arguments.check)
