"""Apply fixed RNA + motif + discovery-ATAC candidate rescue to four BMMC fits."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from heargrn.multiome_rescue import apply_multiome_rescue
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
    parser.add_argument("--motif-weight", type=float, default=1.0)
    parser.add_argument("--atac-weight", type=float, default=0.5)
    parser.add_argument("--screen-bonus", type=float, default=0.1)
    parser.add_argument("--output-name", default="abductgrn_multiome_rescue_m1_a05_b01")
    args = parser.parse_args()
    if not args.output_name.replace("_", "").replace("-", "").isalnum():
        raise ValueError("output name must be a simple directory name")
    outputs = {}
    for context in CONTEXTS:
        folder = ROOT / context.replace(" ", "_").replace("+", "plus")
        source = folder / "abductgrn" / "predicted_edges.csv"
        splits = json.loads((folder / "abductgrn" / "splits.json").read_text())
        discovery = np.asarray(splits["discovery_indices"], dtype=int)
        with (folder / "input" / "ExpressionData.csv").open(newline="") as stream:
            cell_ids = next(csv.reader(stream))[1:]
        pando_dir = folder / "pando_input"
        output_dir = folder / args.output_name
        output_dir.mkdir(parents=True, exist_ok=True)
        ranked = apply_multiome_rescue(
            pd.read_csv(source), PRIOR, pando_dir, discovery, cell_ids,
            args.motif_weight, args.atac_weight, args.screen_bonus)
        output = output_dir / "predicted_edges.csv"
        ranked.to_csv(output, index=False)
        outputs[context] = output
        (output_dir / "variant_manifest.json").write_text(json.dumps({
            "mode": "AbductGRN RNA gain with motif-supported candidate rescue and discovery-ATAC promoter openness",
            "motif_weight": args.motif_weight,
            "atac_weight": args.atac_weight,
            "rna_screen_bonus": args.screen_bonus,
            "original_rna_prediction_sha256": sha256(source),
            "celloracle_promoter_prior_sha256": sha256(PRIOR),
            "training_atac_sha256": sha256(pando_dir / "atac.mtx.gz"),
            "discovery_split_sha256": sha256(folder / "abductgrn" / "splits.json"),
            "evaluation_reference_used_for_scoring": False,
            "note": "Development variant of a frozen RNA fit; not a new RNA model refit."
        }, indent=2), encoding="utf-8")
        print(context, "predictions written", flush=True)
    reference = pd.read_csv(REF, sep="\t")
    original = pd.read_csv(ROOT / "full_method_score_table.csv")
    table = original.copy()
    metrics_rows = []
    for context in CONTEXTS:
        group = reference[reference.cell_type.eq(context)]
        metrics = measure(group, pd.read_csv(outputs[context]))
        metrics_rows.append({"cell_type": context, **metrics,
                             "f01_at_k": fbeta(metrics["precision_at_k"], metrics["recall_at_k"], .1)})
        mask = table.cell_type.eq(context) & table.method.eq("AbductGRN")
        if mask.sum() != 1:
            raise AssertionError("expected one AbductGRN row per cell type")
        for key, value in metrics.items():
            if key in table.columns:
                table.loc[mask, key] = value
        table.loc[mask, "method"] = "AbductGRN+MultiomeRescue"
    keep = original.method.ne("AbductGRN")
    pd.testing.assert_frame_equal(table.loc[keep].reset_index(drop=True),
                                  original.loc[keep].reset_index(drop=True))
    out = ROOT / "abduct_score_tuning" / args.output_name
    out.mkdir(parents=True, exist_ok=True)
    table.to_csv(out / "full_method_score_table.csv", index=False)
    pd.DataFrame(metrics_rows).to_csv(out / "per_cell_metrics.csv", index=False)
    (out / "comparison_manifest.json").write_text(json.dumps({
        "status": "exploratory_development_benchmark",
        "fixed_rule": "RNA gain rank + motif + 0.5 discovery-ATAC promoter openness percentile + 0.1 motif-and-RNA-screen bonus",
        "five_comparator_rows_unchanged": True,
        "original_full_method_score_table_sha256": sha256(ROOT / "full_method_score_table.csv"),
        "reference_sha256": sha256(REF),
        "warning": "Weights inspected on the same structural reference; motif/ATAC evidence overlaps the evaluation definition. Independent validation required."
    }, indent=2), encoding="utf-8")
    print(pd.DataFrame(metrics_rows)[["cell_type", "candidate_positive_recall", "ap",
                                      "precision_at_k", "recall_at_k", "f1_at_k", "f01_at_k"]].to_string(index=False))


if __name__ == "__main__":
    main()
