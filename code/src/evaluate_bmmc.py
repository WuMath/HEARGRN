"""Descriptive ranking against held-out-donor promoter accessibility association."""

import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import rankdata, spearmanr

from heargrn.pipeline import read_beeline_expression


ROOT = Path("result/followup_bmmc")


def csv_rows(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def summary(scores, effects):
    order = np.argsort(-scores, kind="stable")
    rho = spearmanr(scores, effects).statistic
    return {"rank_correlation": None if np.isnan(rho) else float(rho),
            "top10_mean_absolute_crossmodal_rho": float(effects[order[:10]].mean())}


def main():
    predictions = csv_rows(ROOT / "model/CD4_T_activated_RNA_input/predicted_edges.csv")
    reference = {(r["regulator"], r["target"]): r for r in
                 csv_rows(ROOT / "heldout_promoter_association.csv")
                 if r["mean_absolute_rho"] not in ("", "None")}
    included = [r for r in predictions if (r["regulator"], r["target"]) in reference]
    pairs = [(r["regulator"], r["target"]) for r in included]
    scores = np.asarray([float(r["score"]) for r in included])
    effects = np.asarray([float(reference[p]["mean_absolute_rho"]) for p in pairs])
    genes, _, x = read_beeline_expression(ROOT / "CD4_T_activated_RNA_input/ExpressionData.csv")
    loc = {gene: j for j, gene in enumerate(genes)}
    z = rankdata(x, axis=0)
    z -= z.mean(axis=0)
    z /= np.maximum(np.linalg.norm(z, axis=0), 1e-12)
    baseline = np.asarray([abs(float(z[:, loc[a]] @ z[:, loc[b]])) for a, b in pairs])
    result = {"interpretation": "descriptive cross-modal concordance in two held-out donors; not direct-edge truth",
              "evaluable_pairs": len(pairs),
              "mean_absolute_crossmodal_rho": float(effects.mean()),
              "abductgrn": summary(scores, effects),
              "absolute_spearman_input_cells": summary(baseline, effects)}
    (ROOT / "crossmodal_evaluation.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
