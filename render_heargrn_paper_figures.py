"""Redraw and collect every manuscript panel in code/paper_result.

Uses frozen benchmark and case-study outputs. It does not fit networks or
recalculate any benchmark metrics. Run from any directory with the plotting
environment, for example:

    python render_heargrn_paper_figures.py
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parent
CODE = ROOT / "code"
PAPER_RESULT = CODE / "paper_result"
FINAL_BMC_FIGURES = ()
DESTINATIONS = ()
BENCHMARK = CODE / "result" / "final_five_benchmark_figures"


def run(script: Path) -> None:
    subprocess.run([sys.executable, str(script)], cwd=ROOT, check=True)


def copy_pdf(source: Path, relative_destination: Path) -> None:
    if not source.is_file() or source.read_bytes()[:5] != b"%PDF-":
        raise FileNotFoundError(f"Missing or invalid figure: {source}")
    # Flat, publication-ready exports under the user-requested directory.
    export_name = ("benchmark_" + relative_destination.name
                   if relative_destination.parts[0] == "benchmark"
                   and not relative_destination.name.startswith("fig_")
                   else relative_destination.name)
    export = PAPER_RESULT / export_name
    PAPER_RESULT.mkdir(parents=True, exist_ok=True)
    if source.resolve() != export.resolve():
        shutil.copy2(source, export)
    # Keep pre-existing legacy export aliases in sync with the current PDF.
    if relative_destination.parts[0] == "benchmark":
        legacy = PAPER_RESULT / ("benchmark_" + relative_destination.name)
        if legacy.exists() and legacy.resolve() != export.resolve():
            shutil.copy2(export, legacy)
    print(export)
    for base in DESTINATIONS:
        # The two final manuscripts refer directly to the exported flat
        # benchmark_*.pdf names; historical drafts retain their old layout.
        if base in FINAL_BMC_FIGURES and relative_destination.parts[0] == "benchmark" \
                and not relative_destination.name.startswith("fig_"):
            target = base / export_name
        else:
            target = base / relative_destination
        target.parent.mkdir(parents=True, exist_ok=True)
        if source.resolve() != target.resolve():
            shutil.copy2(source, target)
        print(target)


def main(*, collect_only: bool = False, benchmark_only: bool = False) -> None:
    if not collect_only:
        run(CODE / "src" / "plot_final_five_benchmarks.py")
        run(CODE / "src" / "export_scenicplus_promoter_pdfs.py")
        # These two entry points redraw the UMAP, TF-target, expression,
        # and enrichment panels and save fig3a-f / fig4a-f to PAPER_RESULT.
        if not benchmark_only:
            run(ROOT / "render_mouse_figure3.py")
            run(ROOT / "render_hesc_figure4.py")

    for stem in ("cd4_t_activated", "cd4_t_naive", "gsd", "hsc", "dyn_cy"):
        copy_pdf(BENCHMARK / f"{stem}.pdf", Path("benchmark") / f"{stem}.pdf")
    for cell in ("gm12878", "hepg2", "k562"):
        name = f"fig_scenicplus_promoter_{cell}.pdf"
        copy_pdf(PAPER_RESULT / name, Path("benchmark") / name)
    if benchmark_only:
        return
    for figure in (3, 4):
        for panel, suffix in (("a", "umap"), ("b", "tf_targets"),
                              ("c", "tf_target_scores"), ("d", "gene_expression"),
                              ("e", "go_bp"), ("f", "kegg")):
            name = f"fig{figure}{panel}_{suffix}.pdf"
            copy_pdf(PAPER_RESULT / name, Path(name))
    run(ROOT / "render_heargrn_framework.py")
    copy_pdf(PAPER_RESULT / "HEARGRN_framework.pdf",
             Path("HEARGRN_framework.pdf"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collect-only", action="store_true",
                        help="Collect existing PDFs without regenerating plots")
    parser.add_argument("--benchmark-only", action="store_true",
                        help="Redraw and collect only the eight benchmark datasets")
    args = parser.parse_args()
    main(collect_only=args.collect_only, benchmark_only=args.benchmark_only)
