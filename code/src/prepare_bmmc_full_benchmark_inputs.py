"""Prepare the full motif-expressed TF x DE-target BMMC RNA benchmark.

No top-K TF or target truncation is applied. The four contexts use the same
training cells as the earlier pilot, and reference labels are never read here.
"""

from heargrn.paths import data_path, cellline_path

import csv
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from prepare_bmmc_case import decode, selected_rows

SOURCE = data_path('GSE194122_openproblems_neurips2021_multiome_BMMC_processed.h5ad')
SELECTION = Path("result/bmmc_data_driven_panel")
OLD = Path("result/bmmc_differential_case")
ROOT = Path("result/bmmc_full_benchmark")
CONTEXTS = ("CD4+ T activated", "CD4+ T naive", "CD14+ Mono", "Naive CD20+ B")


def main():
    tf_rows = pd.read_csv(SELECTION / "tf_selection.csv")
    targets = sorted(pd.read_csv(SELECTION / "selected_targets.csv").target.tolist())
    selection = {}
    with h5py.File(SOURCE) as h:
        ids = decode(h["obs"]["_index"][:])
        index = {name: j for j, name in enumerate(ids)}
        features = decode(h["var"]["_index"][:])
        gex = np.flatnonzero(h["var"]["feature_types"][:] == 1)
        gene_index = {features[j]: int(j) for j in gex}
        for context in CONTEXTS:
            tfs = sorted(tf_rows[(tf_rows.cell_type == context) & tf_rows.selected].tf.tolist())
            genes = list(dict.fromkeys(tfs + targets))
            if set(genes) - set(gene_index):
                raise ValueError(f"Genes absent from RNA: {set(genes)-set(gene_index)}")
            old = OLD / context.replace(" ", "_").replace("+", "plus") / "input" / "ExpressionData.csv"
            with old.open(newline="", encoding="utf-8") as stream:
                cells = next(csv.reader(stream))[1:]
            rows = np.asarray([index[cell] for cell in cells], dtype=int)
            raw = selected_rows(h["layers"]["counts"], rows)
            library = np.asarray(raw[:, gex].sum(axis=1)).ravel()
            matrix = raw[:, [gene_index[gene] for gene in genes]].toarray().astype(np.float64)
            normalized = np.log1p(matrix * (1e4 / np.maximum(library, 1))[:, None])
            folder = ROOT / context.replace(" ", "_").replace("+", "plus") / "input"
            folder.mkdir(parents=True, exist_ok=True)
            with (folder / "ExpressionData.csv").open("w", newline="", encoding="utf-8") as stream:
                writer = csv.writer(stream)
                writer.writerow([""] + cells)
                for j, gene in enumerate(genes):
                    writer.writerow([gene] + normalized[:, j].tolist())
            (folder / "tfs.txt").write_text("\n".join(tfs) + "\n", encoding="utf-8")
            (folder / "targets.txt").write_text("\n".join(targets) + "\n", encoding="utf-8")
            selection[context] = {"tfs": tfs, "targets": targets, "n_cells": len(cells),
                                  "n_input_genes": len(genes),
                                  "nonself_candidate_pairs": len(tfs) * len(targets) - len(set(tfs) & set(targets))}
            print(context, len(cells), "cells", len(tfs), "TFs", len(targets), "targets",
                  selection[context]["nonself_candidate_pairs"], "pairs", flush=True)
    manifest = {"source": str(SOURCE), "selection_source": str(SELECTION),
                "status": "full_inputs_prepared", "selection": selection,
                "union_tfs": len(set().union(*(set(x["tfs"]) for x in selection.values()))),
                "union_targets": len(targets),
                "total_nonself_candidate_pairs": sum(x["nonself_candidate_pairs"] for x in selection.values()),
                "method_caps": "Set max_real_tfs and max_real_targets above these per-context counts; assert no internal truncation."}
    (ROOT / "full_benchmark_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
