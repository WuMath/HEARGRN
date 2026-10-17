"""Evaluate a locked RNA prediction table against an independent partial ChIP reference.

The reference is never used for fitting or target/TF selection. Unlisted pairs
are unknown, so this script avoids interpreting AP as classification accuracy.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import hypergeom, rankdata

from heargrn.pipeline import average_precision, read_beeline_expression


def rows_from_csv(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def topk_partial(labels: np.ndarray, scores: np.ndarray, k: int) -> dict:
    """Give exact top-k hits when no boundary tie, otherwise the possible range."""
    if not 0 < k <= len(scores):
        raise ValueError("invalid k")
    order = np.argsort(-scores, kind="stable")
    cut = scores[order[k - 1]]
    above = scores > cut
    tied = scores == cut
    slots = k - int(above.sum())
    known_above = int(labels[above].sum())
    known_tied = int(labels[tied].sum())
    minimum = known_above + max(0, slots - (int(tied.sum()) - known_tied))
    maximum = known_above + min(slots, known_tied)
    expected = known_above + slots * known_tied / int(tied.sum())
    total_known = int(labels.sum())
    return {
        "k": k, "known_hits_min": minimum, "known_hits_max": maximum,
        "known_hits_tie_expected": expected,
        "known_recall_tie_expected": expected / total_known if total_known else None,
        "random_expected_hits": k * total_known / len(labels),
        "enrichment_vs_random": expected / (k * total_known / len(labels)) if total_known else None,
        "boundary_score": float(cut), "boundary_tie_size": int(tied.sum()),
        "hypergeom_p_if_tie_resolved": float(hypergeom.sf(minimum - 1, len(labels), total_known, k)) if total_known else None,
    }


def evaluate(predictions: Path, reference: Path, expression: Path | None, output: Path) -> dict:
    rows = rows_from_csv(predictions)
    pairs = [(row["regulator"], row["target"]) for row in rows]
    if len(pairs) != len(set(pairs)):
        raise ValueError("duplicate predicted pairs")
    normalized_pairs = [(a.upper(), b.upper()) for a, b in pairs]
    if len(normalized_pairs) != len(set(normalized_pairs)):
        raise ValueError("case-normalized gene symbol collision in predictions")
    with reference.open(newline="", encoding="utf-8-sig") as stream:
        truth = {(row["Gene1"].upper(), row["Gene2"].upper())
                 for row in csv.DictReader(stream)}
    labels = np.asarray([pair in truth for pair in normalized_pairs], dtype=int)
    scores = np.asarray([float(row["score"]) for row in rows])
    known = int(labels.sum())
    if not known:
        raise ValueError("no reference edges overlap predicted evaluation space")
    result = {
        "interpretation": "partial ChIP known-edge retrieval; unlisted pairs are unknown",
        "prediction_file": str(predictions.resolve()),
        "reference_file": str(reference.resolve()),
        "evaluation_pairs": len(rows), "known_reference_pairs": known,
        "reference_pairs_total_unique": len(truth),
        "gene_match_policy": "case-insensitive symbol match; prediction collisions rejected",
        "known_candidates": int(sum(bool(int(row["candidate"])) and label for row, label in zip(rows, labels))),
        "known_supported": int(sum(row["state"] == "Supported" and label for row, label in zip(rows, labels))),
        "methods": {"abductgrn": {
            "topk": [topk_partial(labels, scores, k) for k in (10, 20, 40) if k <= len(rows)],
            "unlabeled_as_negative_AP_sensitivity_only": average_precision(labels, scores),
        }},
    }
    if expression:
        genes, _, x = read_beeline_expression(expression)
        loc = {gene: j for j, gene in enumerate(genes)}
        if not all(a in loc and b in loc for a, b in pairs):
            raise ValueError("prediction genes missing from expression")
        z = rankdata(x, axis=0)
        z -= z.mean(axis=0)
        z /= np.maximum(np.linalg.norm(z, axis=0), 1e-12)
        baseline = np.asarray([abs(float(z[:, loc[a]] @ z[:, loc[b]])) for a, b in pairs])
        result["methods"]["absolute_spearman_all_cells_difficulty_comparator"] = {
            "topk": [topk_partial(labels, baseline, k) for k in (10, 20, 40) if k <= len(rows)],
            "unlabeled_as_negative_AP_sensitivity_only": average_precision(labels, baseline),
        }
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2), encoding="utf-8")
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--predictions", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--expression", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = evaluate(args.predictions, args.reference, args.expression, args.output)
    print(json.dumps({"evaluation_pairs": result["evaluation_pairs"],
                      "known_reference_pairs": result["known_reference_pairs"],
                      "abductgrn_topk": result["methods"]["abductgrn"]["topk"]}, ensure_ascii=False))


if __name__ == "__main__":
    main()
