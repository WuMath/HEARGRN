"""Render audit plots from frozen independent-case RNA outputs."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT = Path("result/independent_case_full_candidates_2026-10-08")
AUDIT = ROOT / "method_signature_audit"
TAG = "full_input_screen64_budget1000"
CONTEXTS = {
    "mouse": [("mHSC_E", "E"), ("mHSC_GM", "GM"), ("mHSC_L", "L")],
    "human": [("0_24_h", "0–24 h"), ("36_h", "36 h"),
              ("72_96_h", "72–96 h")],
}
COLORS = ("#577EA1", "#BD7754", "#679780")


def points(study: str, context: str) -> pd.DataFrame:
    path = ROOT / study / context / TAG / "evidence_details.json"
    data = json.loads(path.read_text(encoding="utf-8"))["gene"]
    rows = []
    for target, regulators in data.items():
        for regulator, evidence in regulators.items():
            pred, stab = evidence.get("pred"), evidence.get("stab")
            if pred is None or stab is None:
                continue
            rows.append((regulator, target, float(pred), float(stab),
                         float(pred) > 0 and float(stab) >= 1 / 3))
    return pd.DataFrame(rows, columns=["regulator", "target", "pred_gain",
                                       "stability", "passes_core_rules"])


def main() -> None:
    table = pd.read_csv(AUDIT / "evidence_funnel.csv")
    fig, axes = plt.subplots(2, 2, figsize=(9.0, 6.8),
                             gridspec_kw={"width_ratios": [0.9, 1.1]},
                             layout="constrained")
    plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42})
    stages = ["Input pairs", "Candidates", "Core queried", "Supported"]
    columns = ["all_pairs", "candidate_pairs", "both_queried", "supported"]
    for row_index, (study, contexts) in enumerate(CONTEXTS.items()):
        funnel, evidence_ax = axes[row_index]
        combined = []
        for color, (context, label) in zip(COLORS, contexts):
            record = table.loc[(table.study == study) &
                               (table.context == context)].iloc[0]
            values = record[columns].to_numpy(dtype=float)
            funnel.plot(range(4), values, color=color, linewidth=1.7,
                        marker="o", markersize=4.5, label=label)
            measured = points(study, context)
            if len(measured) != int(record.both_queried):
                raise ValueError(f"Evidence count mismatch: {study}/{context}")
            if int(measured.passes_core_rules.sum()) != int(record.supported):
                raise ValueError(f"Support rule mismatch: {study}/{context}")
            measured["context"] = label
            measured["color"] = color
            combined.append(measured)
        funnel.set_yscale("log")
        funnel.set_ylim(60, 1.5e7)
        funnel.set_xticks(range(4), stages, rotation=17, ha="right")
        funnel.set_ylabel("No. of TF–target pairs")
        funnel.grid(axis="y", linewidth=0.5, alpha=0.3)
        funnel.spines[["top", "right"]].set_visible(False)
        funnel.legend(frameon=False, fontsize=8, ncol=3,
                      loc="upper right", handlelength=1.2,
                      columnspacing=0.7)
        all_points = pd.concat(combined, ignore_index=True)
        failed = all_points.loc[~all_points.passes_core_rules]
        evidence_ax.scatter(failed.pred_gain, failed.stability,
                            s=10, color="#B8B9BA", alpha=0.55,
                            linewidths=0, rasterized=True)
        for measured in combined:
            passed = measured.loc[measured.passes_core_rules]
            evidence_ax.scatter(passed.pred_gain, passed.stability,
                                s=15, color=measured.color.iloc[0],
                                alpha=0.74, linewidths=0, rasterized=True)
        evidence_ax.axvline(0, color="#555555", linewidth=0.9,
                            linestyle="--")
        evidence_ax.axhline(1 / 3, color="#555555", linewidth=0.9,
                            linestyle="--")
        evidence_ax.set_xlabel("Held-out prediction gain")
        evidence_ax.set_ylabel("Bootstrap selection frequency")
        evidence_ax.set_ylim(-0.04, 1.04)
        evidence_ax.spines[["top", "right"]].set_visible(False)
        evidence_ax.grid(alpha=0.17, linewidth=0.5)
        funnel.text(-0.16, 1.03, "a" if row_index == 0 else "c",
                    transform=funnel.transAxes, fontsize=12, fontweight="bold")
        evidence_ax.text(-0.12, 1.03, "b" if row_index == 0 else "d",
                         transform=evidence_ax.transAxes, fontsize=12,
                         fontweight="bold")
    AUDIT.mkdir(parents=True, exist_ok=True)
    fig.savefig(AUDIT / "case_method_evidence.pdf", bbox_inches="tight")
    fig.savefig(AUDIT / "case_method_evidence.png", dpi=210,
                bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
