"""Export the matched BMMC RNA/ATAC training cells for a direct Pando run."""

from heargrn.paths import data_path, cellline_path

import csv
import gzip
import re
from pathlib import Path

import h5py
import numpy as np
from scipy.io import mmwrite

from prepare_bmmc_case import decode, selected_rows
from run_bmmc_differential_case import CELL_TYPES, OUT, SOURCE, TARGETS, TFS


GTF = data_path('gencode.V49.annotation.gtf')


def annotations(wanted):
    pattern = re.compile(r'gene_name "([^"]+)"')
    id_pattern = re.compile(r'gene_id "([^"]+)"')
    result = {}
    with GTF.open(encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            parts = line.rstrip().split("\t")
            if len(parts) < 9 or parts[2] != "gene":
                continue
            match = pattern.search(parts[8])
            if match and match.group(1) in wanted and match.group(1) not in result:
                gene_id = id_pattern.search(parts[8])
                result[match.group(1)] = (parts[0], int(parts[3]), int(parts[4]),
                                          parts[6], gene_id.group(1) if gene_id else "")
    return result


def main():
    annotations_by_gene = annotations(set(TFS + TARGETS))
    if set(TFS + TARGETS) - set(annotations_by_gene):
        raise ValueError("missing GENCODE annotation")
    with h5py.File(SOURCE) as h:
        obs_ids = decode(h["obs"]["_index"][:])
        obs_index = {name: index for index, name in enumerate(obs_ids)}
        features = decode(h["var"]["_index"][:])
        feature_type = h["var"]["feature_types"][:]
        gene_idx = {features[i]: i for i in np.flatnonzero(feature_type == 1)}
        atac_idx = np.flatnonzero(feature_type == 0)
        intervals = []
        for gene in TARGETS:
            chrom, start, end, strand, _ = annotations_by_gene[gene]
            tss = start if strand == "+" else end
            intervals.append((chrom, tss - 100000, tss + 100000))
        chosen_peaks = []
        for i in atac_idx:
            try:
                chrom, start, end = features[i].rsplit("-", 2)
                start, end = int(start), int(end)
            except ValueError:
                continue
            if any(chrom == c and end >= a and start <= b for c, a, b in intervals):
                chosen_peaks.append(int(i))
        print("Candidate ATAC peaks near the 24 targets:", len(chosen_peaks), flush=True)
        columns = [gene_idx[name] for name in TFS + TARGETS]
        for group in CELL_TYPES:
            folder = OUT / group.replace(" ", "_").replace("+", "plus")
            with (folder / "input" / "ExpressionData.csv").open(newline="", encoding="utf-8") as stream:
                cells = next(csv.reader(stream))[1:]
            rows = np.array(sorted(obs_index[cell] for cell in cells), dtype=int)
            raw = selected_rows(h["layers"]["counts"], rows)
            dest = folder / "pando_input"
            dest.mkdir(exist_ok=True)
            with gzip.open(dest / "rna.mtx.gz", "wb") as stream:
                mmwrite(stream, raw[:, columns].T)
            with gzip.open(dest / "atac.mtx.gz", "wb") as stream:
                mmwrite(stream, raw[:, chosen_peaks].T)
            (dest / "genes.txt").write_text("\n".join(TFS + TARGETS) + "\n", encoding="utf-8")
            (dest / "peaks.txt").write_text("\n".join(features[i] for i in chosen_peaks) + "\n", encoding="utf-8")
            (dest / "cells.txt").write_text("\n".join(obs_ids[i] for i in rows) + "\n", encoding="utf-8")
            with (dest / "gene_annotations.tsv").open("w", newline="", encoding="utf-8") as stream:
                writer = csv.writer(stream, delimiter="\t")
                writer.writerow(["gene", "chrom", "start", "end", "strand", "gene_id"])
                for gene in TFS + TARGETS:
                    writer.writerow([gene, *annotations_by_gene[gene]])
            print(group, len(rows), flush=True)


if __name__ == "__main__":
    main()
