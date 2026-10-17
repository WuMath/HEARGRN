"""Run Arboreto GENIE3 and GRNBoost2 on the 20x100 pilot panel."""
import argparse
import csv
import json
from pathlib import Path

import pandas as pd
from arboreto.algo import RF_KWARGS, SGBM_KWARGS
from arboreto.core import infer_partial_network

from heargrn.pipeline import read_beeline_expression

ROOT = Path("result/bmmc_data_driven_panel")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cell-type", required=True)
    args = parser.parse_args()
    panel = json.loads((ROOT / "benchmark_panel.json").read_text())
    chosen = panel["selection"][args.cell_type]
    folder = ROOT / args.cell_type.replace(" ", "_").replace("+", "plus")
    genes, _, x = read_beeline_expression(folder / "input" / "ExpressionData.csv")
    tfs = chosen["tfs"]
    tf_matrix = x[:, [genes.index(tf) for tf in tfs]]
    rows = []
    for method, kind, options in (("GENIE3", "RF", RF_KWARGS),
                                  ("GRNBoost2", "GBM", SGBM_KWARGS)):
        chunks = []
        for i, target in enumerate(chosen["targets"], 1):
            chunks.append(infer_partial_network(kind, options, tf_matrix, tfs, target,
                                                x[:, genes.index(target)],
                                                include_meta=False, seed=20261006))
            if i % 20 == 0:
                print(args.cell_type, method, i, "targets", flush=True)
        frame = pd.concat(chunks, ignore_index=True)
        lookup = {(r.TF, r.target): float(r.importance) for r in frame.itertuples(index=False)}
        for tf in tfs:
            for target in chosen["targets"]:
                if tf != target:
                    rows.append({"method": method, "regulator": tf, "target": target,
                                 "score": lookup.get((tf, target), 0.0)})
    with (folder / "tree_baseline_edges.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=["method", "regulator", "target", "score"])
        writer.writeheader()
        writer.writerows(rows)
    print(args.cell_type, "saved", len(rows), "method-pairs", flush=True)


if __name__ == "__main__":
    main()
