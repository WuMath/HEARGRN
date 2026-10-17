"""Export the original fitting cells with the data-selected benchmark genes."""

from heargrn.paths import data_path, cellline_path

import csv
import json
from pathlib import Path

import h5py
import numpy as np

from prepare_bmmc_case import decode, selected_rows

SOURCE = data_path('GSE194122_openproblems_neurips2021_multiome_BMMC_processed.h5ad')
ROOT = Path("result/bmmc_data_driven_panel")
OLD = Path("result/bmmc_differential_case")


def main():
    panel = json.loads((ROOT / "benchmark_panel.json").read_text())
    with h5py.File(SOURCE) as h:
        ids = decode(h["obs"]["_index"][:])
        row_by_id = {x: i for i, x in enumerate(ids)}
        features = decode(h["var"]["_index"][:])
        gex = np.flatnonzero(h["var"]["feature_types"][:] == 1)
        gene_by_name = {features[j]: j for j in gex}
        for context, chosen in panel["selection"].items():
            names = list(dict.fromkeys(chosen["tfs"] + chosen["targets"]))
            missing = set(names) - set(gene_by_name)
            if missing:
                raise ValueError(f"Missing RNA genes: {missing}")
            old = OLD / context.replace(" ", "_").replace("+", "plus") / "input" / "ExpressionData.csv"
            with old.open(newline="", encoding="utf-8") as stream:
                cells = next(csv.reader(stream))[1:]
            rows = np.asarray([row_by_id[cell] for cell in cells], dtype=int)
            raw = selected_rows(h["layers"]["counts"], rows)
            library = np.asarray(raw[:, gex].sum(axis=1)).ravel()
            matrix = raw[:, [gene_by_name[name] for name in names]].toarray().astype(float)
            normalized = np.log1p(matrix * (1e4 / np.maximum(library, 1))[:, None])
            dest = ROOT / context.replace(" ", "_").replace("+", "plus") / "input"
            dest.mkdir(parents=True, exist_ok=True)
            with (dest / "ExpressionData.csv").open("w", newline="", encoding="utf-8") as stream:
                writer = csv.writer(stream)
                writer.writerow([""] + cells)
                for j, name in enumerate(names):
                    writer.writerow([name] + normalized[:, j].tolist())
            print(context, len(cells), "cells", len(names), "genes", flush=True)


if __name__ == "__main__":
    main()
