"""Lift external pCHi-C contacts and intersect held-out-donor ATAC peaks.

This produces interval-level evidence for a subsequent independent motif scan.
It never turns an unsupported pair into a verified negative.
"""

from heargrn.paths import data_path, cellline_path

import csv
import json
from bisect import bisect_left
from collections import defaultdict
from pathlib import Path

import h5py
import numpy as np
from pyliftover import LiftOver

from prepare_bmmc_case import decode, selected_rows
from prepare_bmmc_motif_hic_reference import convert_interval


DATA = data_path('')
SOURCE = DATA / "GSE194122_openproblems_neurips2021_multiome_BMMC_processed.h5ad"
ROOT = Path("result/bmmc_data_driven_panel")
OLD = Path("result/bmmc_differential_case")
CONTEXTS = ("CD4+ T activated", "CD4+ T naive", "CD14+ Mono", "Naive CD20+ B")


def tsv(path, rows, fields):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main():
    lo = LiftOver(str(DATA / "hg19ToHg38.over.chain.gz"))
    cache = {}
    contacts = []
    seen = set()
    with (ROOT / "hic_target_contacts_hg19.tsv").open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            source = (row["oeChr"], int(row["oeStart"]), int(row["oeEnd"]))
            if source not in cache:
                cache[source] = convert_interval(lo, *source)
            mapped = cache[source]
            if mapped is None:
                continue
            chrom, start, end = mapped
            key = (row["cell_type"], row["target"], row["baitID"], row["oeID"])
            if key in seen:
                continue
            seen.add(key)
            contacts.append({"cell_type": row["cell_type"], "target": row["target"],
                             "baitID": row["baitID"], "oeID": row["oeID"],
                             "fragment_id": f"{chrom}:{start}-{end}", "chr": chrom,
                             "start": start, "end": end, "hic_score": float(row["hic_score"])})
    tsv(ROOT / "hic_contacts_lifted.tsv", contacts,
        ["cell_type", "target", "baitID", "oeID", "fragment_id", "chr", "start", "end", "hic_score"])

    by_context = defaultdict(list)
    for row in contacts:
        by_context[row["cell_type"]].append(row)
    peak_contacts = []
    with h5py.File(SOURCE) as h:
        ids = decode(h["obs"]["_index"][:])
        cell_index = {cell: i for i, cell in enumerate(ids)}
        features = decode(h["var"]["_index"][:])
        atac = np.flatnonzero(h["var"]["feature_types"][:] == 0)
        peaks = []
        for j, feature_index in enumerate(atac):
            name = features[feature_index]
            try:
                chrom, a, b = name.rsplit("-", 2)
                peaks.append((chrom, int(a), int(b), j, name))
            except ValueError:
                pass
        for context in CONTEXTS:
            old_folder = OLD / context.replace(" ", "_").replace("+", "plus")
            with (old_folder / "heldout_cells.tsv").open(newline="", encoding="utf-8") as stream:
                held = list(csv.DictReader(stream, delimiter="\t"))
            donor_counts = {}
            for donor in sorted({row["donor"] for row in held}):
                indices = np.asarray([cell_index[r["cell_id"]] for r in held if r["donor"] == donor])
                donor_counts[donor] = selected_rows(h["layers"]["counts"], indices)[:, atac].getnnz(axis=0)
            if len(donor_counts) != 2:
                raise ValueError(f"Expected two held-out donors for {context}")
            available = np.logical_and.reduce([counts >= 2 for counts in donor_counts.values()])
            indexed = defaultdict(list)
            donor_names = sorted(donor_counts)
            for chrom, a, b, j, name in peaks:
                if available[j]:
                    indexed[chrom].append((a, b, name,
                                          int(donor_counts[donor_names[0]][j]),
                                          int(donor_counts[donor_names[1]][j])))
            starts = {}
            max_width = {}
            for chrom in indexed:
                indexed[chrom].sort()
                starts[chrom] = [x[0] for x in indexed[chrom]]
                max_width[chrom] = max(x[1] - x[0] for x in indexed[chrom])
            for row in by_context[context]:
                chrom, a, b = row["chr"], row["start"], row["end"]
                if chrom not in indexed:
                    continue
                j0 = bisect_left(starts[chrom], a - max_width[chrom])
                for j in range(j0, len(indexed[chrom])):
                    p_a, p_b, name, n1, n2 = indexed[chrom][j]
                    if p_a > b:
                        break
                    if p_b < a:
                        continue
                    peak_contacts.append({**row, "peak_id": name, "peak_chr": chrom,
                                          "peak_start": p_a, "peak_end": p_b,
                                          "accessible_cells_donor_1": n1,
                                          "accessible_cells_donor_2": n2})
    fields = ["cell_type", "target", "baitID", "oeID", "fragment_id", "chr", "start", "end",
              "hic_score", "peak_id", "peak_chr", "peak_start", "peak_end",
              "accessible_cells_donor_1", "accessible_cells_donor_2"]
    tsv(ROOT / "hic_heldout_peak_contacts.tsv", peak_contacts, fields)
    unique = sorted({(r["peak_id"], r["peak_chr"], r["peak_start"], r["peak_end"])
                     for r in peak_contacts})
    tsv(ROOT / "hic_heldout_unique_peaks.tsv",
        [{"peak_id": x[0], "chr": x[1], "start": x[2], "end": x[3]} for x in unique],
        ["peak_id", "chr", "start", "end"])
    summary = {"lifted_contacts": len(contacts), "failed_liftover_fragments": sum(v is None for v in cache.values()),
               "peak_contact_rows": len(peak_contacts), "unique_accessible_peaks": len(unique),
               "covered_targets_by_context": {c: len({r["target"] for r in peak_contacts if r["cell_type"] == c})
                                              for c in CONTEXTS},
               "note": "These are reference coverage intervals, not TF-target positive or negative labels."}
    (ROOT / "reference_interval_manifest.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
