"""Apply the project's fixed motif and discovery-ATAC rescue to GM12878."""

import csv
import json
from pathlib import Path

import numpy as np
import pandas as pd

from heargrn.multiome_rescue import apply_multiome_rescue
from benchmark_gm12878 import OUT, ROOT, digest


def main():
    prior = ROOT / "result" / "bmmc_differential_case" / "celloracle_hg38_promoter_prior.parquet"
    source = OUT / "abductgrn" / "predicted_edges.csv"
    splits = json.loads((OUT / "abductgrn" / "splits.json").read_text(encoding="utf-8"))
    with (OUT / "input" / "ExpressionData.csv").open(newline="", encoding="utf-8") as stream:
        cells = next(csv.reader(stream))[1:]
    output = OUT / "abductgrn_multiome"
    output.mkdir(exist_ok=True)
    ranked = apply_multiome_rescue(
        pd.read_csv(source), prior, OUT / "pando_input",
        np.asarray(splits["discovery_indices"], dtype=int), cells,
        motif_weight=1.0, open_weight=0.5, rna_screen_bonus=0.1)
    ranked.to_csv(output / "predicted_edges.csv", index=False)
    (output / "manifest.json").write_text(json.dumps({
        "variant": "AbductGRN+MultiomeRescue",
        "fixed_weights": {"motif": 1.0, "discovery_ATAC": 0.5, "RNA_screen_bonus": 0.1},
        "rna_prediction_sha256": digest(source), "motif_prior_sha256": digest(prior),
        "atac_matrix_sha256": digest(OUT / "pando_input" / "atac.mtx.gz"),
        "evaluation_labels_used_for_inference": False,
    }, indent=2), encoding="utf-8")
    print("multiome scores", len(ranked), flush=True)


if __name__ == "__main__":
    main()
