"""Audit full candidate scope in the two independent RNA case studies.

This prepares discovery-only expressed-TF and differential-expression
candidate lists. Cell-level P values are exploratory because biological
replicates are unavailable; the script does not infer a GRN.
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind

from case_study_non_bmmc import SEED, read_matrix, split_indices, tf_set


OUT = Path("result/independent_case_scope_audit_2026-10-08")
MIN_DETECTION_FRACTION = 0.10
MIN_ABS_MEAN_LOG1P_DIFFERENCE = 0.25
MAX_BH_Q = 0.05


def bh_adjust(p: np.ndarray) -> np.ndarray:
    p = np.where(np.isfinite(p), p, 1.0)
    order = np.argsort(p)
    ranked = p[order]
    q = np.minimum.accumulate((ranked * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    adjusted = np.empty_like(q)
    adjusted[order] = np.clip(q, 0, 1)
    return adjusted


def groups_for(study: str) -> dict[str, pd.DataFrame]:
    if study == "mouse":
        data = {n: read_matrix(n) for n in ("mHSC-E", "mHSC-GM", "mHSC-L")}
        memberships = {n: set(df.columns) for n, df in data.items()}
        return {n: df[[c for c in df.columns
                       if sum(c in ids for ids in memberships.values()) == 1]]
                for n, df in data.items()}
    human = read_matrix("hESC")
    hours = {}
    for cell in human.columns:
        match = re.search(r"_(\d\d)h", cell, re.IGNORECASE)
        if match is None:
            raise ValueError(f"Unknown hESC time: {cell}")
        hours[cell] = int(match.group(1))
    return {
        "0-24 h": human[[c for c, h in hours.items() if h in (0, 12, 24)]],
        "36 h": human[[c for c, h in hours.items() if h == 36]],
        "72-96 h": human[[c for c, h in hours.items() if h in (72, 96)]],
    }


def audit_study(study: str) -> dict:
    groups = groups_for(study)
    names = list(groups)
    genes = groups[names[0]].index.to_numpy(dtype=str)
    if any(not groups[n].index.equals(groups[names[0]].index) for n in names[1:]):
        raise ValueError("Gene order differs across contexts")
    discovery = {}
    for name, frame in groups.items():
        d, _ = split_indices(frame.shape[1], 0.6, SEED)
        discovery[name] = frame.iloc[:, d].to_numpy(dtype=float)
    annotated_tf = np.isin(genes, sorted(tf_set(study)))
    excluded = np.array([g.startswith(("ERCC", "MT-")) for g in genes])
    detected = {n: (a > 0).mean(axis=1) >= MIN_DETECTION_FRACTION
                for n, a in discovery.items()}
    detected_any = np.logical_or.reduce(list(detected.values()))
    # One-versus-rest comparisons use only discovery cells, on log1p expression.
    rows = []
    per_context = {}
    for name in names:
        a = np.log1p(discovery[name])
        b = np.log1p(np.concatenate([discovery[other] for other in names if other != name], axis=1))
        delta = a.mean(axis=1) - b.mean(axis=1)
        p = ttest_ind(a, b, axis=1, equal_var=False, nan_policy="omit").pvalue
        q = bh_adjust(p)
        eligible_target = ~annotated_tf & ~excluded & detected_any
        deg = eligible_target & (q < MAX_BH_Q) & (np.abs(delta) >= MIN_ABS_MEAN_LOG1P_DIFFERENCE)
        tf_here = annotated_tf & detected[name]
        per_context[name] = {"discovery_cells": a.shape[1],
                             "expressed_annotated_tf": int(tf_here.sum()),
                             "differential_non_tf_targets": int(deg.sum()),
                             "possible_tf_target_pairs": int(tf_here.sum() * deg.sum())}
        for i, gene in enumerate(genes):
            if tf_here[i] or deg[i]:
                rows.append({"study": study, "context": name, "gene": gene,
                             "role": "expressed_TF" if tf_here[i] else "differential_non_TF_target",
                             "detection_fraction": float((discovery[name][i] > 0).mean()),
                             "mean_log1p_difference_vs_other_contexts": float(delta[i]),
                             "welch_p": float(p[i]) if np.isfinite(p[i]) else 1.0,
                             "bh_q": float(q[i])})
    table = pd.DataFrame(rows)
    table.to_csv(OUT / f"{study}_candidate_genes.csv", index=False)
    tf_union = sorted(table.loc[table.role.eq("expressed_TF"), "gene"].unique())
    target_union = sorted(table.loc[table.role.eq("differential_non_TF_target"), "gene"].unique())
    summary = {"source_contexts": names, "input_genes": len(genes),
               "annotation_matched_TF": int(annotated_tf.sum()),
               "detection_rule": f">= {MIN_DETECTION_FRACTION:.0%} nonzero discovery cells in that context",
               "differential_rule": ("one-versus-rest Welch test on log1p discovery expression; "
                                     f"BH q < {MAX_BH_Q}; absolute mean difference >= "
                                     f"{MIN_ABS_MEAN_LOG1P_DIFFERENCE}; non-TF targets only"),
               "contexts": per_context, "union_expressed_tf": len(tf_union),
               "union_differential_non_tf_targets": len(target_union),
               "note": "Cell-level DE P values are exploratory without biological replicates; no GRN has been fitted."}
    (OUT / f"{study}_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", choices=("mouse", "human", "both"),
                        default="both")
    choice = parser.parse_args().study
    studies = ("mouse", "human") if choice == "both" else (choice,)
    OUT.mkdir(parents=True, exist_ok=True)
    result = {study: audit_study(study) for study in studies}
    if choice == "both":
        (OUT / "summary.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
