"""Export paired raw-count BMMC inputs for the official LINGER workflow.

Uses exactly the cells in the existing four-context BMMC benchmark. Neither
the structural reference nor any benchmark method score is read. These files
are inputs only; their presence does not imply that LINGER has been run.
"""

from __future__ import annotations

from heargrn.paths import data_path, cellline_path

import argparse
import csv
import hashlib
import json
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd

from prepare_bmmc_case import decode, selected_rows


SOURCE = data_path('GSE194122_openproblems_neurips2021_multiome_BMMC_processed.h5ad')
BENCHMARK = Path("result/bmmc_full_benchmark")
CONTEXTS = ("CD14+ Mono", "CD4+ T activated", "CD4+ T naive", "Naive CD20+ B")


def folder_name(cell_type: str) -> str:
    return cell_type.replace(" ", "_").replace("+", "plus")


def peak_name(name: str) -> str:
    chrom, start, end = name.rsplit("-", 2)
    if not chrom.startswith("chr") or not start.isdigit() or not end.isdigit():
        raise ValueError(f"Unexpected ATAC peak name: {name}")
    return f"{chrom}:{start}-{end}"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=SOURCE)
    parser.add_argument("--output-dir", type=Path,
                        default=Path("result/bmmc_linger/input"))
    parser.add_argument("--context", choices=CONTEXTS, action="append",
                        help="Export one or more contexts; omit to export all four")
    args = parser.parse_args()
    contexts = args.context or CONTEXTS
    manifest = {"source": str(args.source.resolve()),
                "cell_selection": "existing full BMMC benchmark ExpressionData.csv headers",
                "matrix": "raw paired RNA/ATAC counts",
                "peak_format": "chr:start-end for official LINGER preprocessing",
                "contexts": {}}
    with h5py.File(args.source) as h:
        cell_names = decode(h["obs"]["_index"][:])
        cell_index = {name: i for i, name in enumerate(cell_names)}
        if len(cell_index) != len(cell_names):
            raise ValueError("Duplicate source cell names")
        feature_names = decode(h["var"]["_index"][:])
        types = h["var"]["feature_types"][:]
        rna_cols = np.flatnonzero(types == 1)
        atac_all = np.flatnonzero(types == 0)
        genes = [feature_names[j] for j in rna_cols]
        canonical = {f"chr{i}" for i in range(1, 23)} | {"chrX"}
        atac_cols = np.asarray([j for j in atac_all
                                if feature_names[j].split("-", 1)[0] in canonical], dtype=int)
        peaks = [peak_name(feature_names[j]) for j in atac_cols]
        if len(set(genes)) != len(genes) or len(set(peaks)) != len(peaks):
            raise ValueError("Duplicate RNA gene or ATAC peak names")
        donors = h["obs"]["DonorID"][:]

        for context in contexts:
            folder = folder_name(context)
            expression = BENCHMARK / folder / "input" / "ExpressionData.csv"
            with expression.open(newline="", encoding="utf-8") as stream:
                cells = next(csv.reader(stream))[1:]
            if not cells or len(set(cells)) != len(cells):
                raise ValueError(f"Empty or duplicate benchmark cell list: {context}")
            rows = np.asarray([cell_index[cell] for cell in cells], dtype=np.int64)
            counts = selected_rows(h["layers"]["counts"], rows)
            metadata = pd.DataFrame({"barcode": cells, "sample": donors[rows].astype(str),
                                     "label": [context] * len(cells)}, index=cells)
            dest = args.output_dir / folder
            dest.mkdir(parents=True, exist_ok=True)
            for name, columns, features in (("RNA", rna_cols, genes),
                                            ("ATAC", atac_cols, peaks)):
                matrix = counts[:, columns].astype(np.float32)
                data = ad.AnnData(X=matrix,
                                  obs=metadata.copy(),
                                  var=pd.DataFrame({"gene_ids": features}, index=features))
                data.write_h5ad(dest / f"adata_{name}.h5ad", compression="gzip")
            (dest / "Peaks.txt").write_text("\n".join(peaks) + "\n", encoding="utf-8")
            manifest["contexts"][context] = {
                "cells": len(cells), "rna_genes": len(genes), "atac_peaks": len(peaks),
                "donors": int(len(set(donors[rows]))),
                "cell_list_sha256": hashlib.sha256("\n".join(cells).encode()).hexdigest(),
                "directory": str(dest),
            }
            print(context, len(cells), "cells", len(genes), "genes", len(peaks), "peaks", flush=True)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    (args.output_dir / "manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
