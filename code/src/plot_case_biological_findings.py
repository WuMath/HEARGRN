"""Render focused, descriptive biological summaries from frozen case outputs.

Only already computed edge scores and enrichment results are read. A blank
enrichment cell means no FDR-significant result, not absence of the process.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd


ROOT = Path("code/result/independent_case_full_candidates_2026-10-08")
RUN = "full_input_screen64_budget1000"
COLORS = {"mHSC-E": "#548aa9", "mHSC-GM": "#b0708e", "mHSC-L": "#9d9a4e",
          "0-24 h": "#548aa9", "36 h": "#b0708e", "72-96 h": "#9d9a4e"}
STUDIES = {
    "mouse": {
        "contexts": ["mHSC-E", "mHSC-GM", "mHSC-L"],
        "edges": {"mHSC-E": [("MEIS1", "CAR1"), ("GATA2", "HBA-A2"), ("MEIS1", "BLVRB")],
                  "mHSC-GM": [("IRF8", "LY86"), ("IRF8", "IL6ST"), ("IRF8", "CSF1R")],
                  "mHSC-L": [("TCF19", "TK1"), ("E2F8", "NEIL3"), ("TCF19", "TPX2")]},
        "terms": [("GO:BP", "DNA replication"), ("GO:BP", "cell cycle process"),
                  ("KEGG", "Cell cycle"), ("GO:BP", "DNA repair")],
    },
    "human": {
        "contexts": ["0-24 h", "36 h", "72-96 h"],
        "edges": {"0-24 h": [("EOMES", "SHISA2"), ("EOMES", "SP5"), ("EOMES", "NODAL")],
                  "36 h": [("SHOX", "CHP2"), ("SHOX", "DAND5"), ("IRF1", "TBXA2R")],
                  "72-96 h": [("SHOX", "TMEM236"), ("GATA2", "TEK"), ("SOX9", "NID2")]},
        "terms": [("GO:BP", "eosinophil migration"), ("GO:BP", "respiratory burst"),
                  ("GO:BP", "leukocyte mediated immunity"),
                  ("GO:BP", "adaptive immune response")],
    },
}


def render(study: str, out: Path) -> None:
    cfg = STUDIES[study]
    contexts = cfg["contexts"]
    edge_file = ROOT / study / RUN / "top_supported_edges.csv"
    term_file = ROOT / RUN / "enrichment" / f"{study}_significant_terms.csv"
    edge_df = pd.read_csv(edge_file)
    term_df = pd.read_csv(term_file)
    rows = []
    for ctx in contexts:
        for tf, target in cfg["edges"][ctx]:
            match = edge_df.loc[(edge_df.context == ctx) & (edge_df.regulator == tf) &
                                (edge_df.target == target)]
            if len(match) != 1:
                raise ValueError(f"Missing or repeated frozen edge: {study}/{ctx}/{tf}/{target}")
            rows.append(match.iloc[0].to_dict())
    selected = pd.DataFrame(rows)
    term_rows = []
    for ctx in contexts:
        for source, name in cfg["terms"]:
            hit = term_df.loc[(term_df.context == ctx) & (term_df.source == source) &
                              (term_df.term_name == name)]
            if len(hit) > 1:
                raise ValueError(f"Repeated enrichment term: {study}/{ctx}/{source}/{name}")
            if len(hit):
                term_rows.append(hit.iloc[0].to_dict())
    terms = pd.DataFrame(term_rows)
    out.mkdir(parents=True, exist_ok=True)
    selected.to_csv(out / f"{study}_selected_edges.csv", index=False)
    terms.to_csv(out / f"{study}_selected_terms.csv", index=False)

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "pdf.fonttype": 42})
    fig = plt.figure(figsize=(10.1, 6.3), layout="constrained")
    gs = fig.add_gridspec(1, 2, width_ratios=[1.35, 1], wspace=.10)
    ax = fig.add_subplot(gs[0, 0])
    ay = fig.add_subplot(gs[0, 1])
    y_positions = []
    labels = []
    for ci, ctx in enumerate(contexts):
        group = selected.loc[selected.context == ctx]
        for j, (_, row) in enumerate(group.iterrows()):
            yy = ci * 4.2 + j
            ax.barh(yy, row.score, height=.67, color=COLORS[ctx], alpha=.88)
            ax.text(row.score + .008, yy, f"{row.score:.3f}", va="center", fontsize=8)
            y_positions.append(yy)
            labels.append(f"{row.regulator} → {row.target}")
    ax.set_yticks(y_positions, labels)
    ax.invert_yaxis()
    ax.set_xlim(0, max(.45, selected.score.max() * 1.24))
    ax.set_xlabel("HEARGRN edge score")
    ax.legend(handles=[Patch(facecolor=COLORS[ctx], label=ctx) for ctx in contexts],
              loc="lower left", bbox_to_anchor=(0, 1.01), ncol=3,
              frameon=False, fontsize=8, borderaxespad=0)
    ax.grid(axis="x", color="#e8ebee", linewidth=.7)
    ax.set_axisbelow(True)

    display_names = [f"{source}: {name}" for source, name in cfg["terms"]]
    ay.set_xticks(range(len(contexts)), contexts)
    ay.set_yticks(range(len(display_names)), display_names)
    ay.set_xlim(-.55, len(contexts)-.45)
    ay.set_ylim(len(display_names)-.5, -.5)
    ay.grid(color="#e8ebee", linewidth=.7)
    ay.set_axisbelow(True)
    for ti, (source, name) in enumerate(cfg["terms"]):
        for ci, ctx in enumerate(contexts):
            hit = terms.loc[(terms.context == ctx) & (terms.source == source) &
                            (terms.term_name == name)]
            if hit.empty:
                continue
            row = hit.iloc[0]
            strength = -np.log10(float(row.adjusted_p))
            color = plt.cm.YlOrRd(min(strength, 25) / 25)
            ay.scatter(ci, ti, s=70 + 14*int(row.overlap), color=color,
                       edgecolor="#7b6a64", linewidth=.65, zorder=3)
            ay.text(ci, ti, str(int(row.overlap)), va="center", ha="center",
                    fontsize=7.3, color="white" if strength > 8 else "#28333c", zorder=4)
    ay.text(0, -0.13, "Number in dot = overlap genes; blank = no FDR-significant term",
            transform=ay.transAxes, fontsize=7.8, color="#58636d")
    fig.savefig(out / f"{study}_biological_findings.pdf", bbox_inches="tight")
    fig.savefig(out / f"{study}_biological_findings.png", dpi=190, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=ROOT / "biological_findings")
    args = parser.parse_args()
    for study in STUDIES:
        render(study, args.out)


if __name__ == "__main__":
    main()
