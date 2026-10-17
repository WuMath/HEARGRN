"""Evaluate locked GRN scores against disjoint-control perturbation responses."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import rankdata, spearmanr

from heargrn.pipeline import read_beeline_expression


def read_rows(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def describe(scores, effects, labels):
    order = np.argsort(-scores, kind="stable")
    rho = spearmanr(scores, effects).statistic
    return {"spearman_score_vs_absolute_response": None if np.isnan(rho) else float(rho),
            "topk": [{"k": k, "mean_absolute_response": float(effects[order[:k]].mean()),
                      "thresholded_response_hits": int(labels[order[:k]].sum())}
                     for k in (10, 20, 40) if k <= len(scores)]}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--predictions", type=Path, required=True)
    parser.add_argument("--response", type=Path, required=True)
    parser.add_argument("--expression", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    pred = read_rows(args.predictions)
    reference = {(r["regulator"], r["target"]): r for r in read_rows(args.response)}
    included = [r for r in pred if (r["regulator"], r["target"]) in reference]
    pairs = [(r["regulator"], r["target"]) for r in included]
    if len(pairs) != len(set(pairs)):
        raise ValueError("duplicate prediction pair")
    effect = np.asarray([float(reference[p]["absolute_delta"]) for p in pairs])
    labels = np.asarray([int(reference[p]["response_label"]) for p in pairs])
    scores = np.asarray([float(r["score"]) for r in included])
    genes, _, x = read_beeline_expression(args.expression)
    loc = {gene: j for j, gene in enumerate(genes)}
    z = rankdata(x, axis=0)
    z -= z.mean(axis=0)
    z /= np.maximum(np.linalg.norm(z, axis=0), 1e-12)
    baseline = np.asarray([abs(float(z[:, loc[a]] @ z[:, loc[b]])) for a, b in pairs])
    result = {"interpretation": "continuous perturbation response; not direct TF binding",
              "pairs": len(pairs), "thresholded_response_labels": int(labels.sum()),
              "overall_mean_absolute_response": float(effect.mean()),
              "prediction_input": str(args.predictions.resolve()),
              "response_reference": str(args.response.resolve()),
              "methods": {"abductgrn": describe(scores, effect, labels),
                          "absolute_spearman_input_controls": describe(baseline, effect, labels)}}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result, ensure_ascii=False))


if __name__ == "__main__":
    main()
