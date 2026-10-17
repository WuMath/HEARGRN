"""Export matched raw RNA and cis ATAC peaks for the GM12878 Pando runner."""

from heargrn.paths import data_path, cellline_path

import csv
import gzip
import re
from pathlib import Path

import h5py
import numpy as np
from scipy.io import mmwrite
from scipy.sparse import csr_matrix

from benchmark_gm12878 import OUT, SOURCE


GTF = data_path('gencode.V49.annotation.gtf')


def decode(values):
    return [v.decode() if isinstance(v, bytes) else str(v) for v in values]


def matrix(group):
    return csr_matrix((group["data"][:], group["indices"][:], group["indptr"][:]),
                      shape=tuple(group.attrs["shape"]))


def annotations(wanted):
    gene_name = re.compile(r'gene_name "([^"]+)"')
    gene_id = re.compile(r'gene_id "([^"]+)"')
    found = {}
    with GTF.open(encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            fields = line.rstrip().split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            match = gene_name.search(fields[8])
            if match and match.group(1) in wanted and match.group(1) not in found:
                uid = gene_id.search(fields[8])
                found[match.group(1)] = (fields[0], int(fields[3]),
                                        int(fields[4]), fields[6],
                                        uid.group(1) if uid else "")
            if len(found) == len(wanted):
                break
    return found


def main():
    folder = OUT / "pando_input"
    folder.mkdir(exist_ok=True)
    tf = (OUT / "input" / "tfs.txt").read_text(encoding="utf-8").splitlines()
    with (OUT / "input" / "ExpressionData.csv").open(newline="", encoding="utf-8") as stream:
        reader = csv.reader(stream)
        cells = next(reader)[1:]
        genes = [row[0] for row in reader]
    targets = [g for g in genes if g not in tf]
    ann = annotations(set(genes))
    present_genes = [g for g in genes if g in ann]
    present_targets = [g for g in targets if g in ann]
    if len(present_genes) < 40 or len(present_targets) < 30:
        raise ValueError(f"Too few GENCODE annotations: {len(present_genes)} genes")
    with h5py.File(SOURCE / "rna_origin.h5ad") as h:
        ids = decode(h["obs/_index"][:])
        names = decode(h["var/Geneid"][:])
        order = np.array([ids.index(c) for c in cells], dtype=int)
        columns = [names.index(g) for g in present_genes]
        rna = matrix(h["X"])[order][:, columns].T
    with h5py.File(SOURCE / "atac_origin.h5ad") as h:
        ids = decode(h["obs/_index"][:])
        peak_names = decode(h["var/_index"][:])
        order = np.array([ids.index(c) for c in cells], dtype=int)
        intervals = []
        for gene in present_targets:
            chrom, start, end, strand, _ = ann[gene]
            tss = start if strand == "+" else end
            intervals.append((chrom, tss - 100000, tss + 100000))
        selected = []
        for i, peak in enumerate(peak_names):
            try:
                chrom, a, b = peak.rsplit("-", 2)
                a, b = int(a), int(b)
            except ValueError:
                continue
            if any(chrom == c and b >= lo and a <= hi for c, lo, hi in intervals):
                selected.append(i)
        atac = matrix(h["X"])[order][:, selected].T
        selected_peaks = [peak_names[i] for i in selected]
    with gzip.open(folder / "rna.mtx.gz", "wb") as stream:
        mmwrite(stream, rna)
    with gzip.open(folder / "atac.mtx.gz", "wb") as stream:
        mmwrite(stream, atac)
    for name, values in (("genes.txt", present_genes), ("peaks.txt", selected_peaks),
                         ("cells.txt", cells), ("tfs.txt", tf),
                         ("targets.txt", present_targets)):
        (folder / name).write_text("\n".join(values) + "\n", encoding="utf-8")
    with (folder / "gene_annotations.tsv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["gene", "chrom", "start", "end", "strand", "gene_id"])
        for gene in present_genes:
            writer.writerow([gene, *ann[gene]])
    print("genes", len(present_genes), "targets", len(present_targets),
          "peaks", len(selected_peaks), "cells", len(cells), flush=True)


if __name__ == "__main__":
    main()
