"""Render the six hESC case panels and save PDFs in code/paper_result.

Example (run from any directory)::

    python render_hesc_figure4.py

This redraws figures from saved network and enrichment results. It does not
rerun GRN inference or compile the LaTeX manuscript.
"""

from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path


WORKSPACE = Path(__file__).resolve().parent
CODE = WORKSPACE / "code"
RESULT = CODE / "result" / "independent_case_full_candidates_2026-10-08"
PAPER_RESULT = CODE / "paper_result"
PANELS = {
    "fig4a_umap.pdf": RESULT / "composite_panels" / "human_umap.pdf",
    "fig4b_tf_targets.pdf": RESULT / "expression_specificity" / "human_aligned_tf_bubbles.pdf",
    "fig4c_tf_target_scores.pdf": RESULT / "expression_specificity" / "human_specific_tf_target_strength.pdf",
    "fig4d_gene_expression.pdf": RESULT / "expression_specificity" / "human_all_specific_expression.pdf",
    "fig4e_go_bp.pdf": RESULT / "full_input_screen64_budget1000" / "enrichment" / "human_go_bp.pdf",
    "fig4f_kegg.pdf": RESULT / "full_input_screen64_budget1000" / "enrichment" / "human_kegg.pdf",
}


def run(*args: str) -> None:
    print("+", " ".join(args), flush=True)
    subprocess.run(args, cwd=CODE, check=True)


def main() -> None:
    python = sys.executable
    run(python, "src/render_full_case_umaps.py", "--study", "human")
    run(python, "src/plot_hesc_specificity_matrices.py")
    run(python, "src/analyze_full_case_enrichment.py", "--plot-existing", "human")

    PAPER_RESULT.mkdir(parents=True, exist_ok=True)
    for name, source in PANELS.items():
        if not source.is_file():
            raise FileNotFoundError(f"hESC panel was not generated: {source}")
        shutil.copy2(source, PAPER_RESULT / name)
    print(f"\nSaved {len(PANELS)} hESC panel PDFs in: {PAPER_RESULT}")


if __name__ == "__main__":
    main()
