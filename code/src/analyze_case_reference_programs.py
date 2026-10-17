"""Descriptive TF-program analyses inspired by published GRN case studies.

Only frozen AbductGRN edges are used. Expression summaries use each context's
inference cells and a fixed TF target set across contexts. These are not
independent edge validation or formal differential-network tests.
"""

from __future__ import annotations

from heargrn.paths import data_path, cellline_path

import gzip
import json
import re
import urllib.request
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT = Path("result/independent_case_full_candidates_2026-10-08")
OUT = ROOT / "reference_inspired_programs"
SOURCE = data_path('BEELINE-data/inputs/scRNA-Seq')
TAG = "full_input_screen64_budget1000"
CASES = {
    "mouse_nfia": {
        "study": "mouse", "source": "mHSC-E", "context": "mHSC-E", "slug": "mHSC_E",
        "tf": "NFIA", "groups": ("mHSC-E", "mHSC-GM", "mHSC-L"),
        "group_slugs": ("mHSC_E", "mHSC_GM", "mHSC_L"),
        "examples": ("SPHK1", "ERMAP", "KEL"), "organism": "mmusculus",
    },
    "mouse": {
        "source": "mHSC-GM", "context": "mHSC-GM", "slug": "mHSC_GM",
        "tf": "IRF8", "groups": ("mHSC-E", "mHSC-GM", "mHSC-L"),
        "group_slugs": ("mHSC_E", "mHSC_GM", "mHSC_L"),
        "examples": ("LY86", "IL6ST", "CSF1R"), "organism": "mmusculus",
    },
    "human": {
        "source": "hESC", "context": "0-24 h", "slug": "0_24_h",
        "tf": "EOMES", "groups": ("0 h", "12 h", "24 h", "36 h", "72 h", "96 h"),
        "group_slugs": ("0_24_h", "36_h", "72_96_h"),
        "examples": ("SHISA2", "SP5", "NODAL"), "organism": "hsapiens",
    },
    "mouse_e2f8": {
        "study": "mouse", "source": "mHSC-L", "context": "mHSC-L", "slug": "mHSC_L",
        "tf": "E2F8", "groups": ("mHSC-E", "mHSC-GM", "mHSC-L"),
        "group_slugs": ("mHSC_E", "mHSC_GM", "mHSC_L"),
        "examples": ("NEIL3", "ESCO2", "SGO1"), "organism": "mmusculus",
    },
}


def load_targets(study: str, case: dict) -> pd.DataFrame:
    path = ROOT / study / case["slug"] / TAG / "predicted_edges.csv"
    parts = []
    for part in pd.read_csv(path, usecols=["regulator", "target", "score", "state", "pred_gain", "stability"], chunksize=250_000):
        hit = part.loc[(part.regulator == case["tf"]) & (part.state == "Supported")]
        if not hit.empty:
            parts.append(hit)
    result = pd.concat(parts, ignore_index=True).sort_values("score", ascending=False)
    if result.target.duplicated().any():
        raise ValueError(f"Duplicate targets: {study}")
    return result


def heldout_expression(study: str, case: dict) -> tuple[pd.DataFrame, pd.Series]:
    if study == "mouse":
        matrices = {name: pd.read_csv(SOURCE / name / "ExpressionData.csv", index_col=0)
                    for name in case["groups"]}
        ids = {name: set(frame.columns) for name, frame in matrices.items()}
        frames = []
        labels = {}
        for name, slug in zip(case["groups"], case["group_slugs"]):
            allowed = [cell for cell in matrices[name].columns
                       if sum(cell in ids[other] for other in case["groups"]) == 1]
            heldout = json.loads((ROOT / study / slug / TAG / "splits.json").read_text(encoding="utf-8"))["inference_cell_ids"]
            if not set(heldout) <= set(allowed):
                raise ValueError(f"Non-unique mouse inference cell: {name}")
            frames.append(matrices[name][heldout])
            labels.update({cell: name for cell in heldout})
        expression = pd.concat(frames, axis=1)
    else:
        expression = pd.read_csv(SOURCE / "hESC" / "ExpressionData.csv", index_col=0)
        labels = {}
        selected = []
        for slug in case["group_slugs"]:
            heldout = json.loads((ROOT / study / slug / TAG / "splits.json").read_text(encoding="utf-8"))["inference_cell_ids"]
            selected.extend(heldout)
            for cell in heldout:
                match = re.search(r"_(\d\d)h", cell, re.IGNORECASE)
                if match is None:
                    raise ValueError(f"No hESC time: {cell}")
                labels[cell] = f"{int(match.group(1))} h"
        expression = expression[selected]
    expression.index = expression.index.astype(str).str.upper()
    if expression.index.has_duplicates or expression.columns.has_duplicates:
        raise ValueError(f"Duplicate expression identifiers: {study}")
    return expression, pd.Series(labels).reindex(expression.columns)


def enrichment(study: str, case: dict, targets: list[str]) -> dict:
    cache = OUT / f"{study}_{case['tf']}_gprofiler.json.gz"
    if cache.exists():
        with gzip.open(cache, "rt", encoding="utf-8") as handle:
            return json.load(handle)
    scope = pd.read_csv("result/independent_case_scope_audit_2026-10-08/"
                        f"{study}_candidate_genes.csv")
    background = sorted(scope.loc[(scope.context == case["context"]) &
                                  (scope.role == "differential_non_TF_target"), "gene"].unique())
    if not set(targets) <= set(background):
        raise ValueError(f"Targets outside background: {study}")
    payload = {
        "organism": case["organism"], "query": sorted(targets),
        "background": background, "domain_scope": "custom",
        "sources": ["GO:BP", "KEGG"], "significance_threshold_method": "fdr",
        "user_threshold": 0.05, "all_results": True, "no_evidences": True,
    }
    request = urllib.request.Request(
        "https://biit.cs.ut.ee/gprofiler/api/gost/profile/",
        data=json.dumps(payload).encode("utf-8"),
        headers={"Content-Type": "application/json", "User-Agent": "AbductGRN-case-programs/1.0"},
    )
    try:
        import truststore
        truststore.inject_into_ssl()
    except ImportError:
        pass
    with urllib.request.urlopen(request, timeout=90) as response:
        result = json.load(response)
    with gzip.open(cache, "wt", encoding="utf-8") as handle:
        json.dump(result, handle)
    return result


def analyze(study: str, case: dict) -> dict:
    targets = load_targets(study, case)
    names = targets.target.astype(str).str.upper().tolist()
    expression, groups = heldout_expression(study, case)
    missing = set(names + [case["tf"], *case["examples"]]) - set(expression.index)
    if missing:
        raise ValueError(f"Missing expression rows: {sorted(missing)}")
    logged = np.log1p(expression.loc[names + [case["tf"]]].astype(float))
    if not np.isfinite(logged.to_numpy()).all():
        raise ValueError("Non-finite expression")
    target_logged = logged.loc[names]
    gene_mean = target_logged.mean(axis=1)
    gene_sd = target_logged.std(axis=1, ddof=0).replace(0, np.nan)
    z = target_logged.sub(gene_mean, axis=0).div(gene_sd, axis=0)
    score = z.mean(axis=0, skipna=True)
    if z.notna().sum(axis=0).min() < len(names) - 2:
        raise ValueError("Too many constant target genes")
    cells = pd.DataFrame({"cell": expression.columns, "group": groups.to_numpy(),
                          "program_score": score.to_numpy(),
                          "tf_log1p": logged.loc[case["tf"]].to_numpy()})
    cells.to_csv(OUT / f"{study}_{case['tf']}_heldout_cells.csv", index=False)
    summaries = []
    for group in case["groups"]:
        subset = cells.loc[cells.group == group]
        summaries.append({"group": group, "n_cells": len(subset),
                          "program_median": float(subset.program_score.median()),
                          "program_q1": float(subset.program_score.quantile(.25)),
                          "program_q3": float(subset.program_score.quantile(.75)),
                          "tf_mean_log1p": float(subset.tf_log1p.mean())})
    summary = pd.DataFrame(summaries)
    summary.to_csv(OUT / f"{study}_{case['tf']}_group_summary.csv", index=False)
    rows = []
    genes = [case["tf"], *case["examples"]]
    for gene in genes:
        for group in case["groups"]:
            columns = cells.loc[cells.group == group, "cell"]
            rows.append({"gene": gene, "group": group,
                         "mean_log1p": float(logged.loc[gene, columns].mean())})
    profile = pd.DataFrame(rows)
    profile.to_csv(OUT / f"{study}_{case['tf']}_gene_profiles.csv", index=False)
    target_export = targets[["regulator", "target", "score", "pred_gain", "stability"]]
    target_export.to_csv(OUT / f"{study}_{case['tf']}_supported_targets.csv", index=False)
    try:
        go = enrichment(study, case, names)
        terms = pd.DataFrame(go["result"])
        terms = terms.loc[terms.source.isin(["GO:BP", "KEGG"])]
        terms.to_csv(OUT / f"{study}_{case['tf']}_enrichment.csv", index=False)
        significant = terms.loc[terms.significant].sort_values("p_value")
        go_summary = {
            "status": "complete", "version": go.get("meta", {}).get("version"),
            "significant_go_bp": int(sum(significant.source == "GO:BP")),
            "significant_kegg": int(sum(significant.source == "KEGG")),
            "top_terms": significant[["source", "native", "name", "p_value", "intersection_size"]]
            .head(8).to_dict("records"),
        }
    except Exception as exc:
        go_summary = {"status": "unavailable", "error": repr(exc)}
    # Shared targets among the most frequent supported TFs in the same context.
    result = {"study": study, "tf": case["tf"], "source_context": case["context"],
              "supported_target_count": len(names), "heldout_cells": len(cells),
              "groups": summaries, "go": go_summary,
              "interpretation": "Descriptive expression on the case inference cells;"
              " targets and edges were selected from the same study; no independent validation."}
    (OUT / f"{study}_{case['tf']}_summary.json").write_text(
        json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8")
    plot(study, case, cells, profile, len(names), go_summary)
    return result


def plot(study: str, case: dict, cells: pd.DataFrame, profile: pd.DataFrame,
         target_count: int, go_summary: dict) -> None:
    plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.6), layout="constrained",
                             gridspec_kw={"width_ratios": [1.05, 1.0]})
    ax, bx = axes
    order = list(case["groups"])
    values = [cells.loc[cells.group == group, "program_score"].to_numpy() for group in order]
    bp = ax.boxplot(values, tick_labels=order, showfliers=False, patch_artist=True,
                    medianprops={"color": "#27333c", "linewidth": 1.5})
    for patch in bp["boxes"]:
        patch.set(facecolor="#a9c6d5", edgecolor="#597b8d", alpha=.85)
    ax.axhline(0, color="#7d8a90", linewidth=.7, linestyle="--")
    ax.set_ylabel("Mean target-gene z score")
    ax.set_title(f"{case['tf']} target program ({target_count} genes)")
    ax.tick_params(axis="x", rotation=35)
    ax.grid(axis="y", alpha=.22)
    genes = [case["tf"], *case["examples"]]
    matrix = profile.pivot(index="gene", columns="group", values="mean_log1p").loc[genes, order]
    row_mean = matrix.mean(axis=1)
    row_sd = matrix.std(axis=1, ddof=0).replace(0, np.nan)
    shown = matrix.sub(row_mean, axis=0).div(row_sd, axis=0).fillna(0)
    image = bx.imshow(shown, cmap="RdBu_r", vmin=-1.7, vmax=1.7, aspect="auto")
    bx.set_yticks(range(len(genes)), genes)
    bx.set_xticks(range(len(order)), order, rotation=35, ha="right")
    bx.set_title("Mean expression by context / time")
    for i in range(len(genes)):
        for j in range(len(order)):
            bx.text(j, i, f"{matrix.iloc[i,j]:.2f}", ha="center", va="center",
                    color="white" if abs(shown.iloc[i,j]) > 1.0 else "#25323a", fontsize=8)
    colorbar = fig.colorbar(image, ax=bx, shrink=.78, pad=.02)
    colorbar.set_label("Gene-wise z of mean log1p expression")
    fig.savefig(OUT / f"{study}_{case['tf']}_program.pdf", bbox_inches="tight")
    fig.savefig(OUT / f"{study}_{case['tf']}_program.png", dpi=220, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    results = {key: analyze(case.get("study", key), case)
               for key, case in CASES.items()}
    (OUT / "summary.json").write_text(
        json.dumps(results, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps({study: {"target_count": result["supported_target_count"],
                              "go": result["go"], "groups": result["groups"]}
                      for study, result in results.items()}, indent=2))


if __name__ == "__main__":
    main()
