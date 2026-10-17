"""Redraw mouse and hESC GO/KEGG panels from saved enrichment results.

Run from the project root with::

    python render_case_enrichment_panels.py

The four PDFs are saved to code/paper_result for manual copying into
paper/figures. This does not rerun GRN inference or query g:Profiler.
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parent
CODE = ROOT / "code"
ENRICHMENT = (CODE / "result" / "independent_case_full_candidates_2026-10-08"
              / "full_input_screen64_budget1000" / "enrichment")
OUTPUT = CODE / "paper_result"
PANELS = {
    "mouse": {"mouse_go_bp.pdf": "fig3e_go_bp.pdf",
              "mouse_kegg.pdf": "fig3f_kegg.pdf"},
    "human": {"human_go_bp.pdf": "fig4e_go_bp.pdf",
              "human_kegg.pdf": "fig4f_kegg.pdf"},
}


def main(studies: tuple[str, ...]) -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    for study in studies:
        subprocess.run(
            [sys.executable, "src/analyze_full_case_enrichment.py",
             "--plot-existing", study],
            cwd=CODE, check=True,
        )
        for source_name, output_name in PANELS[study].items():
            source = ENRICHMENT / source_name
            if not source.is_file():
                raise FileNotFoundError(source)
            destination = OUTPUT / output_name
            shutil.copy2(source, destination)
            print(destination, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", choices=("mouse", "human", "both"),
                        default="both")
    choice = parser.parse_args().study
    main(("mouse", "human") if choice == "both" else (choice,))
