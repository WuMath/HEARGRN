"""Tune existing multiome weights on non-CD4 development contexts only.

This reuses frozen RNA fits, motif hits, and discovery-ATAC ranks. CD4 labels
are read only after selecting the weights from CD14 Mono and naive B cells.
All structural references have been inspected in earlier work, so this remains
an exploratory sensitivity check rather than an independent test.
"""

from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

from score_bmmc_data_driven_benchmark import expected_topk


ROOT = Path(__file__).resolve().parents[1] / "result"
REF = ROOT / "bmmc_data_driven_panel" / "structural_reference_pairs.tsv"
INPUT = ROOT / "bmmc_full_benchmark"
OUT = INPUT / "abduct_score_tuning" / "fixed_weight_development_2026-10-12"
VARIANT = "abductgrn_multiome_rescue_m1_a05_b01"
DEVELOPMENT = ("CD14+ Mono", "Naive CD20+ B")
HELDOUT = ("CD4+ T activated", "CD4+ T naive")


def context_data(context: str, reference: pd.DataFrame) -> dict:
    folder = INPUT / context.replace(" ", "_").replace("+", "plus")
    predicted = pd.read_csv(folder / VARIANT / "predicted_edges.csv")
    required = ["regulator", "target", "score_rna_rank", "promoter_motif",
                "promoter_open_rank", "candidate_rna", "candidate"]
    merged = reference[reference.cell_type.eq(context)].merge(
        predicted[required], on=["regulator", "target"], how="left",
        validate="one_to_one")
    y = merged.reference_status.eq("structural_positive").to_numpy(int)
    fields = {name: merged[name].fillna(0).to_numpy(float)
              for name in required[2:]}
    return {"y": y, "fields": fields}


def measure(data: dict, weights: tuple[float, float, float]) -> dict:
    motif_weight, atac_weight, screen_bonus = weights
    f = data["fields"]
    s = (f["score_rna_rank"] + motif_weight * f["promoter_motif"]
         + atac_weight * f["promoter_open_rank"] * f["candidate"]
         + screen_bonus * f["promoter_motif"] * f["candidate_rna"])
    _, precision, recall, f1 = expected_topk(data["y"], s)
    b2 = .01
    f01 = ((1 + b2) * precision * recall / (b2 * precision + recall)
           if precision + recall else 0.0)
    return {"precision": precision, "recall": recall, "f1": f1,
            "f01": f01, "auroc": roc_auc_score(data["y"], s)}


def main() -> None:
    reference = pd.read_csv(REF, sep="\t")
    data = {context: context_data(context, reference)
            for context in (*DEVELOPMENT, *HELDOUT)}
    grid = list(itertools.product((.5, 1., 2.), (.25, .5, 1.), (0., .1, .2)))
    dev_rows = []
    for weights in grid:
        values = [measure(data[context], weights) for context in DEVELOPMENT]
        dev_rows.append({"motif_weight": weights[0], "atac_weight": weights[1],
                         "screen_bonus": weights[2],
                         "dev_macro_f1": np.mean([x["f1"] for x in values]),
                         "dev_macro_auroc": np.mean([x["auroc"] for x in values])})
    development = pd.DataFrame(dev_rows).sort_values(
        ["dev_macro_f1", "dev_macro_auroc"], ascending=False, kind="stable")
    choice = development.iloc[0]
    weights = (choice.motif_weight, choice.atac_weight, choice.screen_bonus)
    heldout_rows = []
    for context in HELDOUT:
        for name, used in (("selected_on_non_CD4", weights),
                           ("existing", (1., .5, .1))):
            heldout_rows.append({"cell_type": context, "configuration": name,
                                 **measure(data[context], used)})
    OUT.mkdir(parents=True, exist_ok=True)
    development.to_csv(OUT / "development_grid.csv", index=False)
    pd.DataFrame(heldout_rows).to_csv(OUT / "cd4_evaluation.csv", index=False)
    (OUT / "manifest.json").write_text(json.dumps({
        "status": "exploratory_weight_sensitivity",
        "selection_contexts": DEVELOPMENT,
        "selection_rule": "maximize development macro F1, break ties by macro AUROC",
        "selected_weights": weights,
        "heldout_contexts": HELDOUT,
        "comparator_predictions_untouched": True,
        "warning": "Previously inspected related structural labels; not independent validation.",
    }, indent=2), encoding="utf-8")
    print("selected weights", weights)
    print(pd.DataFrame(heldout_rows).round(5).to_string(index=False))


if __name__ == "__main__":
    main()
