r"""Generate and export the six hESC manuscript subfigures as separate PDFs.

Run from the repository root:
    .\code\envs\.venv-umap\Scripts\python.exe .\code\src\export_hesc_paper_panels.py

This reuses completed hESC network fits and cached enrichment by default.
Use --fit to fit missing time windows, or --refresh-enrichment to query new
GO/KEGG results. Use --copy-existing to collect previously generated PDFs.
"""
from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from pathlib import Path


CODE = Path(__file__).resolve().parents[1]
RESULT = CODE / "result" / "independent_case_full_candidates_2026-10-08"
PAPER_RESULT = CODE / "paper_result"
ENRICHMENT = RESULT / "full_input_screen64_budget1000" / "enrichment"
PANELS = {
    "fig4a_umap.pdf": RESULT / "composite_panels" / "human_umap.pdf",
    "fig4b_tf_targets.pdf": RESULT / "expression_specificity" / "human_aligned_tf_bubbles.pdf",
    "fig4c_tf_target_scores.pdf": RESULT / "expression_specificity" / "human_specific_tf_target_strength.pdf",
    "fig4d_gene_expression.pdf": RESULT / "expression_specificity" / "human_all_specific_expression.pdf",
    "fig4e_go_bp.pdf": ENRICHMENT / "human_go_bp.pdf",
    "fig4f_kegg.pdf": ENRICHMENT / "human_kegg.pdf",
}


def check_pdf(path: Path) -> None:
    if not path.is_file() or path.stat().st_size < 1000:
        raise FileNotFoundError(f"Missing or empty PDF: {path}")
    with path.open("rb") as stream:
        if stream.read(5) != b"%PDF-":
            raise ValueError(f"Invalid PDF header: {path}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--copy-existing", action="store_true",
                        help="Copy saved panels without rerunning the hESC analyses")
    parser.add_argument("--fit", action="store_true",
                        help="Fit missing hESC time windows before generating figures")
    parser.add_argument("--refresh-enrichment", action="store_true",
                        help="Query fresh GO/KEGG results; requires internet")
    parser.add_argument("--dry-run", action="store_true",
                        help="Print actions without running or copying")
    args = parser.parse_args()
    if args.copy_existing and (args.fit or args.refresh_enrichment):
        parser.error("--copy-existing cannot be combined with --fit or --refresh-enrichment")

    if not args.copy_existing:
        command = [sys.executable, str(CODE / "src" / "run_hesc_case_analysis.py")]
        if args.fit:
            command.append("--fit")
        if args.refresh_enrichment:
            command.append("--refresh-enrichment")
        print("RUN", subprocess.list2cmdline(command), flush=True)
        if not args.dry_run:
            subprocess.run(command, cwd=CODE, check=True)

    if not args.dry_run:
        PAPER_RESULT.mkdir(parents=True, exist_ok=True)
    for name, source in PANELS.items():
        destination = PAPER_RESULT / name
        if args.dry_run:
            print(f"COPY {source} -> {destination}", flush=True)
            continue
        check_pdf(source)
        shutil.copy2(source, destination)
        check_pdf(destination)
        print(destination, flush=True)


if __name__ == "__main__":
    main()
