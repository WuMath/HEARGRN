"""Export genome-wide ATAC peaks required by FigR's background matching."""

import csv
import gzip
from pathlib import Path

import h5py
import numpy as np
from scipy.io import mmwrite

from prepare_bmmc_case import decode, selected_rows
from run_bmmc_differential_case import CELL_TYPES, OUT, SOURCE


def main():
    with h5py.File(SOURCE) as h:
        obs_ids = decode(h["obs"]["_index"][:])
        index = {cell: i for i, cell in enumerate(obs_ids)}
        types = h["var"]["feature_types"][:]
        peaks = np.flatnonzero(types == 0)
        names = decode(h["var"]["_index"][peaks])
        for cell_type in CELL_TYPES:
            group = cell_type.replace(" ", "_").replace("+", "plus")
            source_folder = OUT / group / "pando_input"
            dest = OUT / group / "figr_input"
            dest.mkdir(exist_ok=True)
            if (dest / "atac.mtx.gz").exists():
                continue
            for name in ("genes.txt", "cells.txt", "gene_annotations.tsv", "rna.mtx.gz"):
                (dest / name).write_bytes((source_folder / name).read_bytes())
            cells = (dest / "cells.txt").read_text(encoding="utf-8").splitlines()
            rows = np.array(sorted(index[cell] for cell in cells), dtype=int)
            raw = selected_rows(h["layers"]["counts"], rows)
            with gzip.open(dest / "atac.mtx.gz", "wb") as stream:
                mmwrite(stream, raw[:, peaks].T)
            (dest / "peaks.txt").write_text("\n".join(names) + "\n", encoding="utf-8")
            print(group, "FigR genome-wide peaks", len(peaks), "cells", len(rows), flush=True)


if __name__ == "__main__":
    main()
