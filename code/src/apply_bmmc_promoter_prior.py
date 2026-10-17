"""Create a separate AbductGRN + promoter motif variant for four BMMC contexts.

The official CellOracle hg38 promoter prior is an input. Structural-reference
labels are loaded only after every prediction file has been written.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd

from heargrn.promoter_prior import apply_promoter_prior
from evaluate_abduct_full_variant import REF, ROOT, measure
from report_bmmc_per_cell_fbeta import fbeta


PRIOR = ROOT.parent / "bmmc_differential_case" / "celloracle_hg38_promoter_prior.parquet"
CONTEXTS = ("CD14+ Mono", "CD4+ T activated", "CD4+ T naive", "Naive CD20+ B")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(2**20), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--weight", type=float, default=1.0)
    parser.add_argument("--output-name", default="abductgrn_promoter_prior_w1")
    args = parser.parse_args()
    if not args.output_name.replace("_", "").replace("-", "").isalnum():
        raise ValueError("output name must be a simple directory name")
    outputs = {}
    for context in CONTEXTS:
        folder = ROOT / context.replace(" ", "_").replace("+", "plus")
        source = folder / "abductgrn" / "predicted_edges.csv"
        dest = folder / args.output_name
        dest.mkdir(parents=True, exist_ok=True)
        predictions = apply_promoter_prior(pd.read_csv(source), PRIOR, args.weight)
        output = dest / "predicted_edges.csv"
        predictions.to_csv(output, index=False)
        outputs[context] = output
        (dest / "variant_manifest.json").write_text(json.dumps({
            "mode": "AbductGRN RNA gain rank plus CellOracle hg38 promoter motif prior",
            "prior_path": str(PRIOR.resolve()), "prior_sha256": sha256(PRIOR),
            "rna_prediction_sha256": sha256(source), "prior_weight": args.weight,
            "reference_used_for_scoring": False,
            "note": "This is a multimodal development variant, not the RNA-only method."
        }, indent=2), encoding="utf-8")
    reference = pd.read_csv(REF, sep="\t")
    original_table = pd.read_csv(ROOT / "full_method_score_table.csv")
    new_table = original_table.copy()
    results = []
    for context in CONTEXTS:
        group = reference[reference.cell_type.eq(context)]
        metrics = measure(group, pd.read_csv(outputs[context]))
        metric_row = {"cell_type": context, **metrics,
                      "f01_at_k": fbeta(metrics["precision_at_k"], metrics["recall_at_k"], .1)}
        results.append(metric_row)
        mask = new_table.cell_type.eq(context) & new_table.method.eq("AbductGRN")
        if mask.sum() != 1:
            raise AssertionError("expected one original AbductGRN row per context")
        for key in metrics:
            if key in new_table.columns:
                new_table.loc[mask, key] = metrics[key]
        new_table.loc[mask, "method"] = "AbductGRN+PromoterPrior"
    comparator_mask = original_table.method.ne("AbductGRN")
    pd.testing.assert_frame_equal(new_table.loc[comparator_mask].reset_index(drop=True),
                                  original_table.loc[comparator_mask].reset_index(drop=True))
    out = ROOT / "abduct_score_tuning" / args.output_name
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(results).to_csv(out / "per_cell_metrics.csv", index=False)
    new_table.to_csv(out / "full_method_score_table.csv", index=False)
    (out / "comparison_manifest.json").write_text(json.dumps({
        "mode": "multimodal exploratory development comparison",
        "prior_source": "CellOracle official hg38 promoter motif base network",
        "prior_sha256": sha256(PRIOR), "prior_weight": args.weight,
        "other_five_methods_unchanged": True,
        "original_full_method_score_table_sha256": sha256(ROOT / "full_method_score_table.csv"),
        "reference_sha256": sha256(REF),
        "qualification": "Motif is also part of the structural reference; independent ChIP or perturbation validation is required."
    }, indent=2), encoding="utf-8")
    print(pd.DataFrame(results)[["cell_type", "ap", "precision_at_k", "recall_at_k", "f1_at_k", "f01_at_k"]].to_string(index=False))


if __name__ == "__main__":
    main()
