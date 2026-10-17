"""Render title-free single-panel UMAP PDFs for the two full-input case figures."""
from __future__ import annotations

import argparse
import re
import shutil
from pathlib import Path

import pandas as pd

from case_study_non_bmmc import plot_umap, read_matrix
from run_case_full_candidates import ROOT
from mouse_figure3_palette import CONTEXT_COLORS, HUMAN_TIME_COLORS

PAPER_OUT = Path(__file__).resolve().parents[1] / "paper_result"


def render_mouse(out) -> None:
    names = ("mHSC-E", "mHSC-GM", "mHSC-L")
    mouse = {name: read_matrix(name) for name in names}
    if any(not mouse[name].index.equals(mouse[names[0]].index) for name in names[1:]):
        raise ValueError("Mouse gene order differs across trajectories")
    memberships = {name: set(frame.columns) for name, frame in mouse.items()}
    count = {cell: sum(cell in memberships[name] for name in names)
             for cell in set.union(*memberships.values())}
    columns = []
    labels = []
    seen = set()
    for name in names:
        for cell in mouse[name].columns:
            if cell in seen:
                continue
            seen.add(cell)
            columns.append(mouse[name][[cell]])
            labels.append("Shared" if count[cell] > 1 else name.replace("mHSC-", ""))
    combined = pd.concat(columns, axis=1)
    if combined.columns.duplicated().any() or len(combined.columns) != 1656:
        raise AssertionError("Mouse UMAP deduplication failed")
    plot_umap(combined, labels, "", out / "mouse_umap.pdf",
              ["Shared", "E", "GM", "L"],
              CONTEXT_COLORS,
              show_title=False)
    PAPER_OUT.mkdir(parents=True, exist_ok=True)
    shutil.copy2(out / "mouse_umap.pdf", PAPER_OUT / "fig3a_umap.pdf")


def render_human(out) -> None:
    human = read_matrix("hESC")
    hours = []
    for cell in human.columns:
        match = re.search(r"_(\d\d)h", cell, re.IGNORECASE)
        if match is None:
            raise ValueError(f"Unknown hESC time: {cell}")
        hours.append(int(match.group(1)))
    plot_umap(human, [f"{hour} h" for hour in hours], "", out / "human_umap.pdf",
              [f"{hour} h" for hour in (0, 12, 24, 36, 72, 96)],
              {f"{hour} h": color for hour, color in zip(
                  (0, 12, 24, 36, 72, 96),
              HUMAN_TIME_COLORS)},
              show_title=False)
    PAPER_OUT.mkdir(parents=True, exist_ok=True)
    shutil.copy2(out / "human_umap.pdf", PAPER_OUT / "fig4a_umap.pdf")

def main(study: str = "both") -> None:
    out = ROOT / "composite_panels"
    out.mkdir(parents=True, exist_ok=True)
    if study in ("mouse", "both"):
        render_mouse(out)
        print(f"Rendered {out / 'mouse_umap.pdf'}")
    if study in ("human", "both"):
        render_human(out)
        print(f"Rendered {out / 'human_umap.pdf'}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--study", choices=("mouse", "human", "both"), default="both")
    main(parser.parse_args().study)
