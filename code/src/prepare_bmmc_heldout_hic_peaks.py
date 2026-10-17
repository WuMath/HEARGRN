"""Intersect external pCHi-C PIRs with ATAC peaks accessible in both held-out donors."""
import csv
from bisect import bisect_left
from collections import defaultdict
from pathlib import Path

import h5py
import numpy as np

from prepare_bmmc_case import decode, selected_rows
from run_bmmc_differential_case import CELL_TYPES, OUT, SOURCE

CONTACTS = OUT / "hic_panel_interactions_lifted.tsv"
PEAKS = OUT / "hic_heldout_peak_contacts.tsv"

def main():
    with CONTACTS.open(newline="") as stream:
        contacts = list(csv.DictReader(stream, delimiter="\t"))
    with h5py.File(SOURCE) as h:
        cell_ids = decode(h["obs"]["_index"][:])
        row_by_cell = {c: i for i, c in enumerate(cell_ids)}
        features = decode(h["var"]["_index"][:])
        is_atac = h["var"]["feature_types"][:] == 0
        atac_indices = np.flatnonzero(is_atac)
        peak_coords = []
        for j, source_index in enumerate(atac_indices):
            name = features[source_index]
            try:
                chrom, start, end = name.rsplit("-", 2)
                peak_coords.append((chrom, int(start), int(end), j, name))
            except ValueError:
                continue
        output = []
        for context in CELL_TYPES:
            folder = OUT / context.replace(" ", "_").replace("+", "plus")
            with (folder / "heldout_cells.tsv").open(newline="") as stream:
                cells = list(csv.DictReader(stream, delimiter="\t"))
            donor_counts = {}
            for donor in sorted({row["donor"] for row in cells}):
                indices = np.array([row_by_cell[row["cell_id"]] for row in cells if row["donor"] == donor])
                counts = selected_rows(h["layers"]["counts"], indices)[:, atac_indices].getnnz(axis=0)
                donor_counts[donor] = counts
            accessible = np.ones(len(atac_indices), dtype=bool)
            for counts in donor_counts.values():
                accessible &= counts >= 2
            indexed = defaultdict(list)
            for chrom, start, end, j, name in peak_coords:
                if accessible[j]:
                    indexed[chrom].append((start, end, name,
                                           *(int(donor_counts[d][j]) for d in sorted(donor_counts))))
            for chrom in indexed:
                indexed[chrom].sort()
            context_contacts = [x for x in contacts if x["cell_type"] == context]
            for row in context_contacts:
                chrom, start, end = row["hg38_chr"], int(row["hg38_start"]), int(row["hg38_end"])
                for p_start, p_end, name, n1, n2 in indexed[chrom]:
                    if p_start > end:
                        break
                    if p_end < start:
                        continue
                    output.append({"cell_type": context, "target": row["target"], "baitID": row["baitID"],
                                   "oeID": row["oeID"], "fragment_id": row["fragment_id"],
                                   "hic_score": row["hic_score"], "peak_id": name, "peak_chr": chrom,
                                   "peak_start": p_start, "peak_end": p_end,
                                   "accessible_cells_donor_1": n1, "accessible_cells_donor_2": n2})
            print(context, "accessible peaks", int(accessible.sum()), "overlap rows",
                  sum(x["cell_type"] == context for x in output), flush=True)
    fields = list(output[0]) if output else []
    with PEAKS.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(output)
    unique = {(r["peak_id"],r["peak_chr"],r["peak_start"],r["peak_end"]) for r in output}
    with (OUT / "hic_heldout_unique_peaks.tsv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["peak_id","chr","start","end"])
        writer.writerows(sorted(unique))
    print("unique peaks", len(unique))

if __name__ == "__main__":
    main()
