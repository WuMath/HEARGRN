"""Redraw manuscript Figure 3 and collect six panel PDFs in code/paper_result.

Run with the Python environment containing pandas, NumPy, Matplotlib,
scikit-learn, and umap-learn, for example::

    python render_mouse_figure3.py

The enrichment plots use saved CSV results. This does not rerun GRN inference or compile LaTeX.
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from pathlib import Path


WORKSPACE = Path(__file__).resolve().parent
CODE = WORKSPACE / "code"
PAPER = WORKSPACE / "paper"
TEX = "HEARGRN_Complete_Chinese_LaTeX_V9.tex"
PDF = "HEARGRN_Complete_Chinese_LaTeX_V9.pdf"
RESULT = CODE / "result" / "independent_case_full_candidates_2026-10-08"
PAPER_RESULT = CODE / "paper_result"
PANELS = {
    "fig3a_umap.pdf": RESULT / "composite_panels" / "mouse_umap.pdf",
    "fig3b_tf_targets.pdf": RESULT / "expression_specificity" / "mouse_aligned_tf_bubbles.pdf",
    "fig3c_tf_target_scores.pdf": RESULT / "expression_specificity" / "mouse_specific_tf_target_strength.pdf",
    "fig3d_gene_expression.pdf": RESULT / "expression_specificity" / "mouse_all_specific_expression.pdf",
    "fig3e_go_bp.pdf": RESULT / "full_input_screen64_budget1000" / "enrichment" / "mouse_go_bp.pdf",
    "fig3f_kegg.pdf": RESULT / "full_input_screen64_budget1000" / "enrichment" / "mouse_kegg.pdf",
}


def run(*args: str, cwd: Path) -> None:
    print("+", " ".join(map(str, args)), flush=True)
    subprocess.run(args, cwd=cwd, check=True)


def main() -> None:
    python = sys.executable
    run(python, "src/render_full_case_umaps.py", "--study", "mouse", cwd=CODE)
    run(python, "src/plot_mouse_specificity_matrices.py", cwd=CODE)
    run(python, "src/analyze_full_case_enrichment.py", "--plot-existing", "mouse", cwd=CODE)

    PAPER_RESULT.mkdir(parents=True, exist_ok=True)
    for name, source in PANELS.items():
        if not source.is_file():
            raise FileNotFoundError(f"Figure 3 panel was not generated: {source}")
        shutil.copy2(source, PAPER_RESULT / name)
    print(f"\nSaved {len(PANELS)} panel PDFs in: {PAPER_RESULT}")



if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Redraw six mouse panels from saved results")
    parser.parse_args()
    main()
