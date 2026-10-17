"""Export all GM12878 ATAC peaks for the project's FigR runner."""

import gzip
import shutil

import h5py
import numpy as np
from scipy.io import mmwrite

from benchmark_gm12878 import OUT, SOURCE
from prepare_gm12878_pando import decode, matrix


def main():
    source = OUT / "pando_input"
    dest = OUT / "figr_input"
    dest.mkdir(exist_ok=True)
    for name in ("genes.txt", "cells.txt", "gene_annotations.tsv", "rna.mtx.gz"):
        shutil.copyfile(source / name, dest / name)
    cells = (source / "cells.txt").read_text(encoding="utf-8").splitlines()
    with h5py.File(SOURCE / "atac_origin.h5ad") as h:
        ids = decode(h["obs/_index"][:])
        order = np.array([ids.index(c) for c in cells], dtype=int)
        peak_names = decode(h["var/_index"][:])
        atac = matrix(h["X"])[order].T
    with gzip.open(dest / "atac.mtx.gz", "wb") as stream:
        mmwrite(stream, atac)
    (dest / "peaks.txt").write_text("\n".join(peak_names) + "\n", encoding="utf-8")
    print("peaks", len(peak_names), "cells", len(cells), flush=True)


if __name__ == "__main__":
    main()
