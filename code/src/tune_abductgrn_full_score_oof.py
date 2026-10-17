"""Cross-fit AbductGRN ranking parameters across four BMMC contexts.

For each held-out cell type, choose one prespecified score formula using only
the other three cell types' structural labels. The fitted model, candidate
graph, and every comparator output are immutable. This is supervised ranking
calibration on development contexts, not an independent causal validation.
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.metrics import average_precision_score, roc_auc_score

from score_bmmc_data_driven_benchmark import expected_topk


ROOT = Path("result/bmmc_full_benchmark")
OUT = ROOT / "abduct_score_tuning"
REF = Path("result/bmmc_data_driven_panel/structural_reference_pairs.tsv")
ORIGINAL = ROOT / "full_method_score_table.csv"


def context_folder(context: str) -> Path:
    return ROOT / context.replace(" ", "_").replace("+", "plus")


def positive_rank(values: np.ndarray) -> np.ndarray:
    result = np.zeros(len(values), dtype=float)
    valid = np.isfinite(values) & (values > 0)
    if valid.any():
        result[valid] = rankdata(values[valid], method="average") / valid.sum()
    return result


def load_context(context: str, reference: pd.DataFrame) -> dict:
    folder = context_folder(context) / "abductgrn"
    predicted = pd.read_csv(folder / "predicted_edges.csv")
    columns = ["regulator", "target", "score", "candidate", "pred_gain",
               "stability", "cond_assoc", "state"]
    group = reference.loc[reference.cell_type.eq(context)].copy()
    merged = group.merge(predicted[columns], on=["regulator", "target"],
                         how="left", validate="one_to_one")
    modules = json.loads((folder / "modules.json").read_text(encoding="utf-8"))
    screening = json.loads((folder / "screening.json").read_text(encoding="utf-8"))
    module_by_gene = {gene: str(module["id"]) for module in modules
                      for gene in module["genes"]}
    module_frequency = screening["module_frequency"]
    gene_frequency = screening["gene_frequency"]
    pairs = list(zip(merged.regulator, merged.target))
    gf = np.fromiter((gene_frequency.get(g, {}).get(k, 0.0) for k, g in pairs),
                     dtype=float, count=len(pairs))
    mf = np.fromiter((module_frequency.get(module_by_gene.get(g, ""), {}).get(k, 0.0)
                      for k, g in pairs), dtype=float, count=len(pairs))
    candidate = merged.candidate.fillna(0).to_numpy(dtype=float)
    old = merged.score.fillna(0).to_numpy(dtype=float)
    gain = merged.pred_gain.to_numpy(dtype=float)
    stability = merged.stability.fillna(0).to_numpy(dtype=float)
    positive_gain = positive_rank(gain)
    # Only edges admitted by the frozen candidate graph may receive a score.
    features = {"old": old,
                "gene_frequency": candidate * gf,
                "module_frequency": candidate * mf,
                "mean_frequency": candidate * (gf + mf) / 2,
                "product_frequency": candidate * gf * mf,
                "min_frequency": candidate * np.minimum(gf, mf),
                "positive_gain": candidate * positive_gain,
                "positive_gain_stability": candidate * positive_gain * stability}
    y = merged.reference_status.eq("structural_positive").to_numpy(dtype=int)
    return {"pairs": merged[["cell_type", "regulator", "target", "reference_status"]],
            "y": y, "features": features, "candidate": candidate}


def formulas(features: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    scores = {name: value for name, value in features.items()}
    old = features["old"]
    gain = features["positive_gain"]
    for base in ("gene_frequency", "module_frequency", "mean_frequency",
                 "product_frequency", "min_frequency"):
        prior = features[base]
        for weight in (0.25, 0.5, 1.0, 2.0):
            scores[f"{base}+{weight:g}old"] = prior + weight * old
            scores[f"{base}+{weight:g}positive_gain"] = prior + weight * gain
    # The original score has no support for unqueried candidates. A small
    # frequency term tests whether ranking them improves structural recall.
    for weight in (0.25, 0.5, 1.0, 2.0):
        scores[f"old+{weight:g}mean_frequency"] = old + weight * features["mean_frequency"]
    return scores


def measure(y: np.ndarray, score: np.ndarray) -> dict:
    if not np.isfinite(score).all() or (score < 0).any():
        raise ValueError("Score must be finite and nonnegative")
    k, precision, recall, f1 = expected_topk(y, score)
    return {"ap": float(average_precision_score(y, score)),
            "roc_auc": float(roc_auc_score(y, score)), "top_k": k,
            "precision_at_k": precision, "recall_at_k": recall, "f1_at_k": f1,
            "nonzero_scores": int((score > 0).sum())}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    reference = pd.read_csv(REF, sep="\t")
    contexts = {context: load_context(context, reference)
                for context in sorted(reference.cell_type.unique())}
    score_grid = {context: formulas(data["features"])
                  for context, data in contexts.items()}
    names = sorted(next(iter(score_grid.values())))
    assert all(set(grid) == set(names) for grid in score_grid.values())

    development = []
    for context, data in contexts.items():
        for name, score in score_grid[context].items():
            result = measure(data["y"], score)
            development.append({"cell_type": context, "formula": name,
                                "ap_lift": result["ap"] - data["y"].mean(), **result})
    development = pd.DataFrame(development)
    development.to_csv(OUT / "prespecified_grid_development_metrics.csv", index=False)

    oof_rows = []
    selected = []
    for heldout, data in contexts.items():
        train = development.loc[development.cell_type.ne(heldout)]
        aggregate = train.groupby("formula").agg(
            macro_ap_lift=("ap_lift", "mean"), macro_f1=("f1_at_k", "mean"))
        aggregate = aggregate.sort_values(["macro_ap_lift", "macro_f1"],
                                          ascending=False, kind="stable")
        name = aggregate.index[0]
        score = score_grid[heldout][name]
        result = measure(data["y"], score)
        original = measure(data["y"], score_grid[heldout]["old"])
        selected.append({"heldout_cell_type": heldout, "selected_formula": name,
                         "training_macro_ap_lift": float(aggregate.iloc[0].macro_ap_lift),
                         "heldout_ap": result["ap"], "original_ap": original["ap"],
                         "heldout_f1": result["f1_at_k"], "original_f1": original["f1_at_k"]})
        scored = data["pairs"].copy()
        scored["score"] = score
        scored["selected_formula"] = name
        oof_rows.append(scored)
    oof_scores = pd.concat(oof_rows, ignore_index=True)
    oof_scores.to_csv(OUT / "abduct_reference_scores_leave_context_out.csv", index=False)
    selection = pd.DataFrame(selected)
    selection.to_csv(OUT / "leave_context_out_selection.csv", index=False)

    original_table = pd.read_csv(ORIGINAL)
    tuned_table = original_table.copy()
    for row in selected:
        context = row["heldout_cell_type"]
        mask = tuned_table.cell_type.eq(context) & tuned_table.method.eq("AbductGRN")
        score = score_grid[context][row["selected_formula"]]
        metrics = measure(contexts[context]["y"], score)
        for key, value in metrics.items():
            tuned_table.loc[mask, key] = value
    comparator = original_table.method.ne("AbductGRN")
    pd.testing.assert_frame_equal(tuned_table.loc[comparator], original_table.loc[comparator])
    tuned_table.to_csv(OUT / "full_method_score_table_tuned_oof.csv", index=False)

    global_choice = development.groupby("formula").agg(
        macro_ap_lift=("ap_lift", "mean"), macro_f1=("f1_at_k", "mean"))
    global_choice = global_choice.sort_values(["macro_ap_lift", "macro_f1"],
                                              ascending=False, kind="stable")
    metadata = {"status": "complete_development_crossfit",
                "tuning_objective": "macro AP lift over reference prevalence; macro F1 tie-break",
                "crossfit": "leave one BMMC cell type out; selected formula uses labels only from the other three",
                "grid_size": len(names),
                "global_development_formula_optimistic": global_choice.index[0],
                "comparator_rows_unchanged": True,
                "core_candidate_graph_and_evidence_unchanged": True,
                "warning": "Supervised score calibration on correlated BMMC development contexts; not independent causal validation."}
    (OUT / "tuning_manifest.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    print(selection.to_string(index=False))
    print("macro original AP", selection.original_ap.mean(), "OOF AP", selection.heldout_ap.mean())
    print("macro original F1", selection.original_f1.mean(), "OOF F1", selection.heldout_f1.mean())
    print("global development formula", global_choice.index[0])


if __name__ == "__main__":
    main()
