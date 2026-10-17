"""Dictys-inspired disjoint-cell network reproducibility diagnostic."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

from heargrn.pipeline import Config, jaspar_tf_names, read_beeline_expression, run_dataset
from run_paper_style_sensitivity import DATA, JASPAR, write_subset


def read_scores(path: Path) -> dict[tuple[str, str], float]:
    with path.open(newline="", encoding="utf-8") as stream:
        return {(r["regulator"], r["target"]): float(r["score"])
                for r in csv.DictReader(stream)}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path("result/paper_style_sensitivity"))
    parser.add_argument("--repeats", type=int, default=10)
    args = parser.parse_args()
    cfg = Config(calibration_fraction=0.25)
    tf_names = jaspar_tf_names(JASPAR)
    records = []
    for family in ("GSD", "HSC"):
        for repeat in range(1, args.repeats + 1):
            name = f"{family}-2000-{repeat}"
            source = DATA / family / name
            genes, cells, x = read_beeline_expression(source / "ExpressionData.csv")
            order = np.random.default_rng(cfg.seed + repeat * 101 +
                                          (0 if family == "GSD" else 10000)).permutation(len(cells))
            half = round(len(cells) * 0.5)
            second = np.sort(order[half:])
            tag = f"{name}-second-n{len(second)}"
            staged = args.root / "input_subsets" / tag
            write_subset(source, staged, second, genes, cells, x)
            result = run_dataset(staged, args.root / "models" / tag / "default",
                                 cfg, tf_names=tf_names)
            first_path = args.root / "models" / f"{name}-n{half}" / "default" / "predicted_edges.csv"
            first, other = read_scores(first_path), read_scores(
                args.root / "models" / tag / "default" / "predicted_edges.csv")
            if first.keys() != other.keys():
                raise ValueError("half networks have different TF-target spaces")
            pairs = sorted(first)
            a = np.asarray([first[p] for p in pairs])
            b = np.asarray([other[p] for p in pairs])
            k = min(20, len(pairs))
            top_a = set(sorted(pairs, key=lambda p: (-first[p], p))[:k])
            top_b = set(sorted(pairs, key=lambda p: (-other[p], p))[:k])
            intersection = len(top_a & top_b)
            rho = spearmanr(a, b).statistic
            records.append({"family": family, "repeat": repeat, "cells_per_half": half,
                            "pairs": len(pairs), "top_k": k,
                            "top_k_overlap": intersection,
                            "top_k_jaccard": intersection / (2 * k - intersection),
                            "random_expected_overlap": k * k / len(pairs),
                            "score_spearman": None if np.isnan(rho) else float(rho),
                            "first_boundary_ties": int(np.sum(a == np.sort(a)[-k])),
                            "second_boundary_ties": int(np.sum(b == np.sort(b)[-k])),
                            "second_half_ap_diagnostic": result["average_precision"]})
            (args.root / "split_reproducibility.json").write_text(
                json.dumps({"interpretation": "disjoint halves within same simulated instance; top-k tie broken by pair name",
                            "records": records}, indent=2), encoding="utf-8")
            print(name, "top20 overlap", intersection, "Jaccard",
                  round(records[-1]["top_k_jaccard"], 3), flush=True)


if __name__ == "__main__":
    main()
