"""Resumable full-TF GENIE3/GRNBoost2 fits for every covered target.

Each target fit is independent in Arboreto, so targets lacking structural
reference coverage need no fit for the full reference score table. All
selected TFs are supplied; no top-TF truncation occurs.
"""

import argparse
import csv
import json
from pathlib import Path

import pandas as pd
from arboreto.algo import RF_KWARGS, SGBM_KWARGS
from arboreto.core import infer_partial_network

from heargrn.pipeline import read_beeline_expression

ROOT = Path("result/bmmc_full_benchmark")
REFERENCE = Path("result/bmmc_data_driven_panel/structural_reference_pairs.tsv")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cell-type", required=True)
    args = parser.parse_args()
    manifest = json.loads((ROOT / "full_benchmark_manifest.json").read_text())
    tfs = manifest["selection"][args.cell_type]["tfs"]
    folder = ROOT / args.cell_type.replace(" ", "_").replace("+", "plus")
    genes, _, x = read_beeline_expression(folder / "input" / "ExpressionData.csv")
    tf_matrix = x[:, [genes.index(tf) for tf in tfs]]
    covered = pd.read_csv(REFERENCE, sep="\t", usecols=["cell_type", "target"])
    targets = sorted(set(covered.loc[covered.cell_type == args.cell_type, "target"]))
    if len(targets) != len(set(targets)) or not set(targets) <= set(genes):
        raise ValueError("Reference target mismatch")
    chunks_root = folder / "tree_chunks"
    chunks_root.mkdir(exist_ok=True)
    for method, kind, options in (("GENIE3", "RF", RF_KWARGS),
                                  ("GRNBoost2", "GBM", SGBM_KWARGS)):
        method_dir = chunks_root / method
        method_dir.mkdir(exist_ok=True)
        for i, target in enumerate(targets, 1):
            dest = method_dir / f"{target}.csv"
            if dest.exists():
                continue
            result = infer_partial_network(kind, options, tf_matrix, tfs, target,
                                           x[:, genes.index(target)], include_meta=False,
                                           seed=20261006)
            tmp = dest.with_suffix(".partial")
            result.to_csv(tmp, index=False)
            tmp.replace(dest)
            if i % 25 == 0:
                print(args.cell_type, method, i, "/", len(targets), flush=True)
    output = folder / "tree_baseline_edges.csv"
    with output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["method", "regulator", "target", "score"])
        for method in ("GENIE3", "GRNBoost2"):
            for target in targets:
                path = chunks_root / method / f"{target}.csv"
                if not path.exists():
                    raise RuntimeError(f"Missing fit: {path}")
                frame = pd.read_csv(path)
                for row in frame.itertuples(index=False):
                    writer.writerow([method, row.TF, row.target, row.importance])
    print(args.cell_type, "complete", len(targets), "covered targets per method", flush=True)


if __name__ == "__main__":
    main()
