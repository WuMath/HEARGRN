"""Append official LINGER BMMC scores without rewriting existing method rows.

LINGER's official cell-type trans-regulatory output has target genes in rows
and TFs in columns. This script requires a completed output for all four BMMC
contexts. It never treats an absent LINGER run as a zero-scored method.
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
    "CD14+ Mono",
    "CD4+ T activated",
    "CD4+ T naive",
    "Naive CD20+ B",
)
BENCHMARK = Path("result/bmmc_full_benchmark")
REFERENCE = Path("result/bmmc_data_driven_panel/structural_reference_pairs.tsv")
ORIGINAL = (
    BENCHMARK / "abduct_score_tuning" / "abductgrn_multiome_rescue_m1_a05_b01"
    / "full_method_score_table.csv"
)
OUTPUT_NAME = "cell_type_specific_trans_regulatory_{cell_type}.txt"


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def folder_name(cell_type: str) -> str:
    return cell_type.replace(" ", "_").replace("+", "plus")


def output_path(root: Path, cell_type: str) -> Path:
    folder = folder_name(cell_type)
    return root / folder / OUTPUT_NAME.format(cell_type=folder)


def load_official_matrix(path: Path) -> pd.DataFrame:
    matrix = pd.read_csv(path, sep="\t", index_col=0)
    matrix.index = matrix.index.astype(str)
    matrix.columns = matrix.columns.astype(str)
    if matrix.empty or matrix.index.has_duplicates or matrix.columns.has_duplicates:
        raise ValueError(f"Empty or duplicate LINGER target/TF names: {path}")
    numeric = matrix.apply(pd.to_numeric, errors="raise")
    values = numeric.to_numpy(dtype=float)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError(f"LINGER output has negative or nonfinite strengths: {path}")
    return numeric


def f_beta(tp: float, predicted: int, positive: int, beta: float) -> float:
    return (1 + beta * beta) * tp / (beta * beta * positive + predicted)


def score_context(group: pd.DataFrame, matrix: pd.DataFrame) -> tuple[dict, pd.DataFrame]:
    # pandas stack retains only observed matrix entries. Every absent evaluation
    # pair is explicitly assigned zero after the left join, as for other methods.
    scores = matrix.stack().rename("score").reset_index()
    scores.columns = ["target", "regulator", "score"]
    scored = group.merge(scores, on=["regulator", "target"], how="left", validate="one_to_one")
    available = int(scored.score.notna().sum())
    if available == 0:
        raise ValueError(f"LINGER has no scores in {group.cell_type.iloc[0]}")
    y = group.reference_status.eq("structural_positive").to_numpy(dtype=int)
    s = scored.score.fillna(0).to_numpy(dtype=float)
    k, precision, recall, f1 = expected_topk(y, s)
    positives = int(y.sum())
    # At top-k, precision = E[TP]/k under random selection within a score tie.
    tp = precision * k
    row = {
        "cell_type": str(group.cell_type.iloc[0]), "method": "LINGER",
        "all_candidate_pairs": None, "n_covered_pairs": len(y),
        "structural_positives": positives, "prevalence": float(y.mean()),
        "method_scored_pairs": available, "nonzero_scores": int((s > 0).sum()),
        "candidate_positive_recall": None, "ap": float(average_precision_score(y, s)),
        "roc_auc": float(roc_auc_score(y, s)), "top_k": k,
        "precision_at_k": precision, "recall_at_k": recall,
        "f1_at_k": f1, "f0_1_at_k": f_beta(tp, k, positives, 0.1),
    }
    pairs = scored[["cell_type", "regulator", "target", "reference_status"]].copy()
    pairs["method"] = "LINGER"
    pairs["score"] = s
    return row, pairs


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--linger-root", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path,
                        default=BENCHMARK / "linger_addendum")
    parser.add_argument("--preflight", action="store_true",
                        help="Report missing official outputs without scoring")
    args = parser.parse_args()
    paths = {context: output_path(args.linger_root, context) for context in CONTEXTS}
    missing = [str(path) for path in paths.values() if not path.is_file()]
    if args.preflight:
        print(json.dumps({"missing_official_outputs": missing,
                          "expected_paths": {k: str(v) for k, v in paths.items()}},
                         ensure_ascii=False, indent=2))
        return
    if missing:
        raise FileNotFoundError("Official LINGER output missing; no scores written:\n"
                                + "\n".join(missing))

    base = pd.read_csv(ORIGINAL)
    reference = pd.read_csv(REFERENCE, sep="\t")
    if set(reference.cell_type) != set(CONTEXTS) or "LINGER" in set(base.method):
        raise ValueError("Unexpected reference contexts or pre-existing LINGER row")
    old_hashes = {str(path): digest(path) for path in (ORIGINAL, REFERENCE)}
    rows, pair_tables = [], []
    for context in CONTEXTS:
        group = reference.loc[reference.cell_type.eq(context)].copy()
        matrix = load_official_matrix(paths[context])
        row, pairs = score_context(group, matrix)
        row["all_candidate_pairs"] = int(base.loc[base.cell_type.eq(context),
                                                   "all_candidate_pairs"].iloc[0])
        rows.append(row)
        pair_tables.append(pairs)

    if {str(path): digest(path) for path in (ORIGINAL, REFERENCE)} != old_hashes:
        raise RuntimeError("Original score table or reference changed during scoring")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(args.output_dir / "linger_metrics.csv", index=False)
    pd.concat(pair_tables, ignore_index=True).to_csv(
        args.output_dir / "linger_scored_pairs.csv", index=False)
    # Preserve every existing CSV row byte for byte. The supplementary F0.1
    # column is retained in linger_metrics.csv and calculated separately for
    # the current manuscript table.
    extra = pd.DataFrame(rows)[base.columns].to_csv(index=False, header=False)
    original_text = ORIGINAL.read_text(encoding="utf-8")
    if not original_text.endswith("\n"):
        original_text += "\n"
    (args.output_dir / "full_method_score_table_with_linger.csv").write_text(
        original_text + extra, encoding="utf-8")
    manifest = {
        "status": "official_linger_output_scored",
        "method": "LINGER", "source_code": "Durenlab/LINGER",
        "input_files_sha256": {str(path): digest(path) for path in paths.values()},
        "unchanged_inputs_sha256": old_hashes,
        "scoring": "Same structural covered pairs and expected top-20% tie handling as existing BMMC table; missing LINGER pairs score zero; target rows and TF columns.",
        "warning": "Structural positives versus unlabelled pairs; not verified negatives or causal GRN accuracy.",
    }
    (args.output_dir / "manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    main()
