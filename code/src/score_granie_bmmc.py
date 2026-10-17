"""Score completed, official GRaNIE eGRNs on the frozen four-context BMMC panel.

Input for each context is the foreground table returned by
getGRNConnections(GRN, type='all.filtered', background=FALSE). This script
never substitutes motif hits, the structural reference, or an unrun method for
GRaNIE output. Existing method rows are copied byte for byte to an addendum.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

from score_bmmc_data_driven_benchmark import expected_topk


CONTEXTS = (
    "CD14+ Mono", "CD4+ T activated", "CD4+ T naive", "Naive CD20+ B"
)
BENCHMARK = Path("result/bmmc_full_benchmark")
REFERENCE = Path("result/bmmc_data_driven_panel/structural_reference_pairs.tsv")
ORIGINAL = (BENCHMARK / "abduct_score_tuning"
            / "abductgrn_multiome_rescue_m1_a05_b01"
            / "full_method_score_table.csv")


def folder_name(context: str) -> str:
    return context.replace(" ", "_").replace("+", "plus")


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_granie_edges(path: Path) -> pd.DataFrame:
    """Reduce the native tripartite table to a fixed TF-target ranking.

    The maximum product of absolute TF-peak and peak-gene correlations across
    retained peaks is a transparent ranking proxy, not a GRaNIE probability.
    The native GRaNIE filters must be applied before this export.
    """
    data = pd.read_csv(path, sep="\t")
    required = {"TF.name", "gene.name", "TF_peak.r", "peak_gene.r"}
    if not required <= set(data.columns):
        raise ValueError(f"Not a GRaNIE all.filtered export ({path}); missing {required - set(data.columns)}")
    if data.empty:
        raise ValueError(f"Empty GRaNIE export: {path}")
    tf = data["TF.name"].astype(str).str.replace(r"\..*$", "", regex=True)
    target = data["gene.name"].astype(str)
    a = pd.to_numeric(data["TF_peak.r"], errors="raise").to_numpy(dtype=float)
    b = pd.to_numeric(data["peak_gene.r"], errors="raise").to_numpy(dtype=float)
    if not (np.isfinite(a).all() and np.isfinite(b).all()):
        raise ValueError(f"Nonfinite GRaNIE correlations: {path}")
    edges = pd.DataFrame({"regulator": tf, "target": target,
                          "score": np.abs(a * b)})
    if edges[["regulator", "target"]].isna().any().any():
        raise ValueError(f"Missing regulator/target labels: {path}")
    edges = edges.groupby(["regulator", "target"], as_index=False,
                          sort=False)["score"].max()
    return edges


def score_context(group: pd.DataFrame, edges: pd.DataFrame) -> tuple[dict, pd.DataFrame]:
    scored = group.merge(edges, on=["regulator", "target"], how="left",
                         validate="one_to_one")
    n_found = int(scored.score.notna().sum())
    if n_found == 0:
        raise ValueError(f"GRaNIE has no evaluation pairs in {group.cell_type.iloc[0]}")
    y = group.reference_status.eq("structural_positive").to_numpy(dtype=int)
    s = scored.score.fillna(0).to_numpy(dtype=float)
    k, precision, recall, f1 = expected_topk(y, s)
    positive = int(y.sum())
    expected_tp = precision * k
    beta2 = 0.01
    row = {
        "cell_type": str(group.cell_type.iloc[0]), "method": "GRaNIE",
        "all_candidate_pairs": None, "n_covered_pairs": len(y),
        "structural_positives": positive, "prevalence": float(y.mean()),
        "method_scored_pairs": n_found, "nonzero_scores": int((s > 0).sum()),
        "candidate_positive_recall": float(((y == 1) & scored.score.notna().to_numpy()).sum() / positive),
        "ap": float(average_precision_score(y, s)),
        "roc_auc": float(roc_auc_score(y, s)), "top_k": k,
        "precision_at_k": precision, "recall_at_k": recall,
        "f1_at_k": f1,
        "f0_1_at_k": float((1 + beta2) * expected_tp / (beta2 * positive + k)),
    }
    pairs = scored[["cell_type", "regulator", "target", "reference_status"]].copy()
    pairs["method"] = "GRaNIE"
    pairs["score"] = s
    return row, pairs


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--granie-root", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path,
                        default=BENCHMARK / "granie_addendum")
    parser.add_argument("--preflight", action="store_true")
    args = parser.parse_args()
    paths = {c: args.granie_root / folder_name(c) / "granie_all_filtered.tsv"
             for c in CONTEXTS}
    missing = [str(path) for path in paths.values() if not path.is_file()]
    if args.preflight:
        print(json.dumps({"missing_official_outputs": missing,
                          "expected_paths": {c: str(p) for c, p in paths.items()}},
                         ensure_ascii=False, indent=2))
        return
    if missing:
        raise FileNotFoundError("Official GRaNIE outputs missing; no scores written:\n"
                                + "\n".join(missing))

    base = pd.read_csv(ORIGINAL)
    ref = pd.read_csv(REFERENCE, sep="\t")
    if set(ref.cell_type) != set(CONTEXTS) or "GRaNIE" in set(base.method):
        raise ValueError("Unexpected reference contexts or pre-existing GRaNIE rows")
    hashes = {str(p): digest(p) for p in (ORIGINAL, REFERENCE)}
    rows, pairs = [], []
    for context in CONTEXTS:
        group = ref.loc[ref.cell_type.eq(context)].copy()
        row, pair_table = score_context(group, load_granie_edges(paths[context]))
        row["all_candidate_pairs"] = int(base.loc[base.cell_type.eq(context),
                                               "all_candidate_pairs"].iloc[0])
        rows.append(row)
        pairs.append(pair_table)
    if {str(p): digest(p) for p in (ORIGINAL, REFERENCE)} != hashes:
        raise RuntimeError("Original scores or reference changed during scoring")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    metrics = pd.DataFrame(rows)
    metrics.to_csv(args.output_dir / "granie_metrics.csv", index=False)
    pd.concat(pairs, ignore_index=True).to_csv(
        args.output_dir / "granie_scored_pairs.csv", index=False)
    original_text = ORIGINAL.read_text(encoding="utf-8")
    if not original_text.endswith("\n"):
        original_text += "\n"
    extra = metrics[base.columns].to_csv(index=False, header=False)
    (args.output_dir / "full_method_score_table_with_granie.csv").write_text(
        original_text + extra, encoding="utf-8")
    manifest = {
        "status": "official_granie_output_scored", "method": "GRaNIE",
        "input_files_sha256": {str(p): digest(p) for p in paths.values()},
        "unchanged_inputs_sha256": hashes,
        "ranking": "max over retained peaks of abs(TF_peak.r * peak_gene.r)",
        "caution": "Structural positives versus unlabelled pairs; shared motif input can bias agreement.",
    }
    (args.output_dir / "manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    print(metrics.to_string(index=False))


if __name__ == "__main__":
    main()
