"""Export matched RNA/ATAC counts for multiome baselines on the new panel."""

from heargrn.paths import data_path, cellline_path

import csv
import gzip
import json
import re
import argparse
from collections import defaultdict
from pathlib import Path

import h5py
import numpy as np
from scipy.io import mmwrite

from prepare_bmmc_case import decode, selected_rows

DATA = data_path('')
SOURCE = DATA / "GSE194122_openproblems_neurips2021_multiome_BMMC_processed.h5ad"
GTF = DATA / "gencode.V49.annotation.gtf"
ROOT = Path("result/bmmc_data_driven_panel")


def annotations(wanted):
    result = {}
    name_re = re.compile(r'gene_name "([^"]+)"')
    id_re = re.compile(r'gene_id "([^"]+)"')
    with GTF.open(encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "gene":
                continue
            match = name_re.search(parts[8])
            if not match or match.group(1) not in wanted or match.group(1) in result:
                continue
            gene = match.group(1)
            gene_id = id_re.search(parts[8])
            result[gene] = (parts[0], int(parts[3]), int(parts[4]), parts[6],
                            gene_id.group(1) if gene_id else "")
            if len(result) == len(wanted):
                break
    if set(result) != set(wanted):
        print("Genes absent from GENCODE annotation; multiome methods will not score them:",
              sorted(set(wanted)-set(result)), flush=True)
    return result


def write_matrix(path, matrix):
    with gzip.open(path, "wb") as stream:
        mmwrite(stream, matrix.T)


def main(root=ROOT, panel_path=None):
    panel_path = panel_path or (root / "benchmark_panel.json")
    panel = json.loads(panel_path.read_text())["selection"]
    all_genes = set().union(*(set(v["tfs"]) | set(v["targets"]) for v in panel.values()))
    ann = annotations(all_genes)
    with h5py.File(SOURCE) as h:
        obs_ids = decode(h["obs"]["_index"][:])
        row_by_id = {name: j for j, name in enumerate(obs_ids)}
        feature_names = decode(h["var"]["_index"][:])
        feature_type = h["var"]["feature_types"][:]
        gex_idx = {feature_names[j]: int(j) for j in np.flatnonzero(feature_type == 1)}
        atac_idx = np.flatnonzero(feature_type == 0)
        tss_by_chr = defaultdict(list)
        for target in set().union(*(set(v["targets"]) for v in panel.values())):
            if target not in ann:
                continue
            chrom, start, end, strand, _ = ann[target]
            tss_by_chr[chrom].append(start if strand == "+" else end)
        for chrom in tss_by_chr:
            tss_by_chr[chrom].sort()
        from bisect import bisect_left
        nearby = []
        for j in atac_idx:
            name = feature_names[j]
            try:
                chrom, start, end = name.rsplit("-", 2)
                start, end = int(start), int(end)
            except ValueError:
                continue
            positions = tss_by_chr.get(chrom, ())
            idx = bisect_left(positions, start - 100000)
            if idx < len(positions) and positions[idx] <= end + 100000:
                nearby.append(int(j))
        print("Pando nearby ATAC peaks", len(nearby), flush=True)
        for context, chosen in panel.items():
            group = context.replace(" ", "_").replace("+", "plus")
            source = root / group / "input" / "ExpressionData.csv"
            with source.open(newline="", encoding="utf-8") as stream:
                cells = next(csv.reader(stream))[1:]
            rows = np.asarray([row_by_id[cell] for cell in cells], dtype=int)
            raw = selected_rows(h["layers"]["counts"], rows)
            genes = [gene for gene in dict.fromkeys(chosen["tfs"] + chosen["targets"]) if gene in ann]
            for mode, peaks in (("pando_input", nearby), ("figr_input", atac_idx)):
                dest = root / group / mode
                dest.mkdir(parents=True, exist_ok=True)
                write_matrix(dest / "rna.mtx.gz", raw[:, [gex_idx[name] for name in genes]])
                write_matrix(dest / "atac.mtx.gz", raw[:, peaks])
                (dest / "genes.txt").write_text("\n".join(genes) + "\n", encoding="utf-8")
                (dest / "peaks.txt").write_text("\n".join(feature_names[j] for j in peaks) + "\n", encoding="utf-8")
                (dest / "cells.txt").write_text("\n".join(cells) + "\n", encoding="utf-8")
                (dest / "tfs.txt").write_text("\n".join(x for x in chosen["tfs"] if x in ann) + "\n", encoding="utf-8")
                (dest / "targets.txt").write_text("\n".join(x for x in chosen["targets"] if x in ann) + "\n", encoding="utf-8")
                with (dest / "gene_annotations.tsv").open("w", newline="", encoding="utf-8") as stream:
                    writer = csv.writer(stream, delimiter="\t")
                    writer.writerow(["gene", "chrom", "start", "end", "strand", "gene_id"])
                    for gene in genes:
                        writer.writerow([gene, *ann[gene]])
            print(context, len(cells), "cells", len(genes), "genes", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--panel-json", type=Path)
    args = parser.parse_args()
    main(args.root, args.panel_json)
