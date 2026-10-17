"""Audit case-study evidence funnels and cross-context comparability.

Reads frozen case outputs only. No benchmark reference or GRN refit is used.
The overlap table describes operational support, not differential regulation.
"""

from __future__ import annotations

import csv
import json
from itertools import combinations
from pathlib import Path

import pandas as pd


ROOT = Path("result/independent_case_full_candidates_2026-10-08")
TAG = "full_input_screen64_budget1000"
STUDIES = {
    "mouse": ("mHSC_E", "mHSC_GM", "mHSC_L"),
    "human": ("0_24_h", "36_h", "72_96_h"),
}
OUTPUT = ROOT / "method_signature_audit"


def number(value: str) -> float | None:
    if value == "" or value is None:
        return None
    return float(value)


def read_context(study: str, context: str) -> tuple[dict, set, set]:
    path = ROOT / study / context / TAG / "predicted_edges.csv"
    counts = {"study": study, "context": context, "all_pairs": 0,
              "candidate_pairs": 0, "pred_queried": 0,
              "stability_queried": 0, "both_queried": 0,
              "both_positive": 0, "supported": 0,
              "supported_without_cond": 0,
              "supported_low_abs_corr_0_1": 0}
    measured, supported = set(), set()
    with path.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            counts["all_pairs"] += 1
            pair = (row["regulator"], row["target"])
            counts["candidate_pairs"] += row["candidate"] == "1"
            pred = number(row["pred_gain"])
            stab = number(row["stability"])
            counts["pred_queried"] += pred is not None
            counts["stability_queried"] += stab is not None
            complete = pred is not None and stab is not None
            counts["both_queried"] += complete
            if complete:
                measured.add(pair)
                counts["both_positive"] += pred > 0 and stab >= 1 / 3
            if row["state"] == "Supported":
                supported.add(pair)
                counts["supported"] += 1
                counts["supported_without_cond"] += not row["cond_assoc"]
                corr = number(row["discovery_abs_corr"])
                counts["supported_low_abs_corr_0_1"] += corr is not None and corr < 0.1
    counts["fraction_candidates_complete"] = (
        counts["both_queried"] / counts["candidate_pairs"]
        if counts["candidate_pairs"] else 0)
    counts["fraction_complete_supported"] = (
        counts["supported"] / counts["both_queried"]
        if counts["both_queried"] else 0)
    return counts, measured, supported


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    counts, overlaps = [], []
    for study, contexts in STUDIES.items():
        results = {context: read_context(study, context) for context in contexts}
        counts.extend(results[c][0] for c in contexts)
        for left, right in combinations(contexts, 2):
            left_measured, left_supported = results[left][1:]
            right_measured, right_supported = results[right][1:]
            common = left_measured & right_measured
            overlaps.append({
                "study": study, "context_a": left, "context_b": right,
                "measured_a": len(left_measured),
                "measured_b": len(right_measured),
                "measured_in_both": len(common),
                "supported_in_both": len(common & left_supported & right_supported),
                "supported_only_a_among_jointly_measured": len(common & (left_supported - right_supported)),
                "supported_only_b_among_jointly_measured": len(common & (right_supported - left_supported)),
            })
    pd.DataFrame(counts).to_csv(OUTPUT / "evidence_funnel.csv", index=False)
    pd.DataFrame(overlaps).to_csv(OUTPUT / "jointly_measured_overlap.csv", index=False)
    (OUTPUT / "manifest.json").write_text(json.dumps({
        "source": str(ROOT), "run": TAG,
        "interpretation": "Exploratory operational support; shared tested pairs are required before context comparisons. Scores are not differential-regulation p-values.",
    }, indent=2), encoding="utf-8")
    print(pd.DataFrame(counts).to_string(index=False))
    print(pd.DataFrame(overlaps).to_string(index=False))


if __name__ == "__main__":
    main()
