"""Score completed 20x100 BMMC pilot reruns on the same covered PU reference.

Unlabelled pairs are 0 only for operational agreement metrics. They are not
biologically verified negatives. A missing method output is never zero-filled.
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

ROOT = Path("result/bmmc_data_driven_panel")
METHODS = ("AbductGRN", "GENIE3", "GRNBoost2", "Pando", "FigR", "CellOracle")


def expected_topk(y, scores, fraction=.2):
    k = max(1, int(np.ceil(len(y) * fraction)))
    used = 0
    tp = 0.0
    for value in np.unique(scores)[::-1]:
        block = scores == value
        n = int(block.sum())
        take = min(k - used, n)
        tp += take * float(y[block].mean())
        used += take
        if used == k:
            break
    p = int(y.sum())
    return k, tp / k, tp / p, 2 * tp / (k + p)


def load_scores(folder, method):
    if method == "AbductGRN":
        path = folder / "abductgrn" / "predicted_edges.csv"
        if not path.exists():
            return None
        frame = pd.read_csv(path)
        return frame[["regulator", "target", "score", "candidate"]].copy()
    if method in ("GENIE3", "GRNBoost2"):
        path = folder / "tree_baseline_edges.csv"
        if not path.exists():
            return None
        frame = pd.read_csv(path)
        return frame[frame.method == method][["regulator", "target", "score"]].copy()
    if method == "Pando":
        path = folder / "pando_input" / "pando_coefficients.csv"
        if not path.exists():
            return None
        frame = pd.read_csv(path)
        if frame.empty:
            return pd.DataFrame(columns=["regulator", "target", "score"])
        frame["score"] = frame.estimate.abs()
        return (frame.groupby(["tf", "target"], as_index=False).score.max()
                .rename(columns={"tf": "regulator"}))
    if method == "FigR":
        path = folder / "figr_input" / "figr_grn.csv"
        if not path.exists():
            return None
        frame = pd.read_csv(path)
        if frame.empty:
            return pd.DataFrame(columns=["regulator", "target", "score"])
        frame["score"] = frame.Score.abs()
        return (frame.groupby(["Motif", "DORC"], as_index=False).score.max()
                .rename(columns={"Motif": "regulator", "DORC": "target"}))
    if method == "CellOracle":
        path = folder / "celloracle_grn.csv"
        if not path.exists():
            return None
        frame = pd.read_csv(path)
        frame["score"] = frame.coef_mean.abs()
        return (frame.groupby(["source", "target"], as_index=False).score.max()
                .rename(columns={"source": "regulator"}))
    raise ValueError(method)


def main():
    panel = pd.read_csv(ROOT / "benchmark_panel_pairs.csv")
    reference = pd.read_csv(ROOT / "structural_reference_pairs.tsv", sep="\t")
    covered = panel.merge(reference, on=["cell_type", "regulator", "target"], how="inner",
                          validate="one_to_one")
    rows = []
    edge_scores = []
    for context, group in covered.groupby("cell_type", sort=True):
        folder = ROOT / context.replace(" ", "_").replace("+", "plus")
        y = (group.reference_status == "structural_positive").to_numpy(dtype=int)
        for method in METHODS:
            scores = load_scores(folder, method)
            if scores is None:
                continue
            if scores.duplicated(["regulator", "target"]).any():
                raise ValueError(f"Duplicate {method} scores in {context}")
            scored = group.merge(scores, on=["regulator", "target"], how="left", validate="one_to_one")
            available = int(scored.score.notna().sum())
            s = scored.score.fillna(0).to_numpy(dtype=float)
            if not np.isfinite(s).all():
                raise ValueError(f"Nonfinite {method} scores in {context}")
            k, precision, recall, f1 = expected_topk(y, s)
            rows.append({"cell_type": context, "method": method, "n_covered_pairs": len(y),
                         "structural_positives": int(y.sum()), "prevalence": float(y.mean()),
                         "method_scored_pairs": available, "nonzero_scores": int((s > 0).sum()),
                         "candidate_positive_recall": (
                             float(scored.loc[y.astype(bool), "candidate"].fillna(0).sum() / y.sum())
                             if method == "AbductGRN" else np.nan),
                         "ap": float(average_precision_score(y, s)), "top_k": k,
                         "precision_at_k": precision, "recall_at_k": recall, "f1_at_k": f1})
            edge_scores.append(scored[["cell_type", "regulator", "target", "reference_status"]]
                               .assign(method=method, score=s))
    result = pd.DataFrame(rows)
    result.to_csv(ROOT / "new_method_score_table.csv", index=False)
    result.to_csv(ROOT / "pilot_20tf_100target_method_score_table.csv", index=False)
    if edge_scores:
        edge_table = pd.concat(edge_scores, ignore_index=True)
        edge_table.to_csv(ROOT / "new_method_scored_pairs.csv", index=False)
        edge_table.to_csv(ROOT / "pilot_20tf_100target_scored_pairs.csv", index=False)
    tf_selection = pd.read_csv(ROOT / "tf_selection.csv")
    all_targets = set(pd.read_csv(ROOT / "selected_targets.csv").target)
    tf_by_context = {c: set(g.tf) for c, g in tf_selection[tf_selection.selected].groupby("cell_type")}
    full_pairs = sum(len(tfs) * len(all_targets) - len(tfs & all_targets)
                     for tfs in tf_by_context.values())
    manifest = {"reference": "positive-unlabelled HOCOMOCO12 motif + Javierre pCHi-C + heldout ATAC",
                "panel": "top 20 TF by fitting-donor detection per context and common 100 DE targets",
                "status": "pilot_only_not_full_benchmark; exploratory development contexts; labels from these cell types were viewed in earlier tuning",
                "full_required_scope": {"union_tfs": len(set.union(*tf_by_context.values())),
                                        "union_targets": len(all_targets),
                                        "per_context_tfs": {c: len(tfs) for c, tfs in tf_by_context.items()},
                                        "all_nonself_pairs": full_pairs,
                                        "structural_reference_covered_pairs": len(reference)},
                "missing_method_files": [f"{c}: {m}" for c in sorted(covered.cell_type.unique())
                                         for m in METHODS if not ((result.cell_type == c) & (result.method == m)).any()],
                "warning": "AP and F1 describe agreement with an incomplete structural reference; unlabelled is not confirmed negative."}
    (ROOT / "new_method_score_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(result.to_string(index=False))
    print("MISSING", manifest["missing_method_files"])


if __name__ == "__main__":
    main()
