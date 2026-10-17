"""Donor-held-out BMMC RNA/ATAC case study (descriptive cross-modal check).

This is not an edge-truth benchmark: target promoter accessibility is not TF
binding or perturbation evidence. Donors are disjoint between RNA GRN input
and the two-donor cross-modal check.
"""

from heargrn.paths import data_path, cellline_path

import csv
import json
from pathlib import Path
import re

import h5py
import numpy as np
from scipy.sparse import csr_matrix
from scipy.stats import spearmanr


SOURCE = data_path('GSE194122_openproblems_neurips2021_multiome_BMMC_processed.h5ad')
GTF = data_path('gencode.V49.annotation.gtf')
TF_LIST = data_path('official_beeline_v4/extracted/human-tfs.csv')
OUT = Path("result/followup_bmmc")
HOLDOUT_DONORS = {18303, 19593}


def decode(values):
    return [v.decode() if isinstance(v, bytes) else str(v) for v in values]


def selected_rows(group, rows: np.ndarray) -> csr_matrix:
    ptr = group["indptr"][:]
    lengths = ptr[rows + 1] - ptr[rows]
    out_ptr = np.r_[0, np.cumsum(lengths)]
    data = np.empty(int(out_ptr[-1]), dtype=group["data"].dtype)
    cols = np.empty(int(out_ptr[-1]), dtype=group["indices"].dtype)
    for j, row in enumerate(rows):
        a, b = int(ptr[row]), int(ptr[row + 1])
        dest = slice(int(out_ptr[j]), int(out_ptr[j + 1]))
        data[dest] = group["data"][a:b]
        cols[dest] = group["indices"][a:b]
    return csr_matrix((data, cols, out_ptr), shape=(len(rows), int(group.attrs["shape"][1])))


def gene_tss(names: set[str]):
    result = {}
    pattern = re.compile(r'gene_name "([^"]+)"')
    with GTF.open(encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            found = pattern.search(fields[8])
            if found and found.group(1) in names and found.group(1) not in result:
                start, end = int(fields[3]), int(fields[4])
                result[found.group(1)] = (fields[0], start if fields[6] == "+" else end)
    return result


def main() -> None:
    with TF_LIST.open(newline="", encoding="utf-8-sig") as stream:
        known_tfs = {row["TF"] for row in csv.DictReader(stream)}
    with h5py.File(SOURCE) as h5:
        obs = h5["obs"]
        cell_types = obs["cell_type"][:]
        label_names = decode(obs["__categories"]["cell_type"][:])
        label = label_names.index("CD4+ T activated")
        donor = obs["DonorID"][:]
        pool = np.flatnonzero(cell_types == label)
        rng = np.random.default_rng(20261006)
        train_rows, test_rows = [], []
        for d in sorted(set(donor[pool])):
            candidates = rng.permutation(pool[donor[pool] == d])[:100]
            (test_rows if int(d) in HOLDOUT_DONORS else train_rows).extend(candidates.tolist())
        train_rows, test_rows = np.sort(train_rows), np.sort(test_rows)
        if set(donor[train_rows]) & set(donor[test_rows]):
            raise AssertionError("donor leakage")
        genes = decode(h5["var"]["_index"][:])
        types = h5["var"]["feature_types"][:]
        gex = np.flatnonzero(types == 1)
        atac = np.flatnonzero(types == 0)
        raw_train = selected_rows(h5["layers"]["counts"], train_rows)
        raw_test = selected_rows(h5["layers"]["counts"], test_rows)
        cell_ids = decode(obs["_index"][train_rows])
    gex_name = [genes[j] for j in gex]
    if len(gex_name) != len(set(gex_name)):
        raise ValueError("duplicate GEX gene names")
    gex_train = raw_train[:, gex].toarray().astype(float)
    gex_test = raw_test[:, gex].toarray().astype(float)
    gex_train = np.log1p(gex_train * (1e4 / np.maximum(gex_train.sum(axis=1), 1))[:, None])
    gex_test = np.log1p(gex_test * (1e4 / np.maximum(gex_test.sum(axis=1), 1))[:, None])
    variance = gex_train.var(axis=0, ddof=1)
    tfs = [j for j, gene in enumerate(gex_name) if gene in known_tfs]
    non_tfs = [j for j, gene in enumerate(gex_name) if gene not in known_tfs]
    chosen_tfs = sorted(tfs, key=lambda j: (-variance[j], gex_name[j]))[:6]
    chosen_targets = sorted(non_tfs, key=lambda j: (-variance[j], gex_name[j]))[:20]
    chosen = chosen_tfs + chosen_targets
    target_names = [gex_name[j] for j in chosen_targets]
    OUT.mkdir(parents=True, exist_ok=True)
    folder = OUT / "CD4_T_activated_RNA_input"
    folder.mkdir(exist_ok=True)
    with (folder / "ExpressionData.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow([""] + cell_ids)
        for j in chosen:
            writer.writerow([gex_name[j]] + gex_train[:, j].tolist())
    with (OUT / "selected_tfs.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["TF"])
        writer.writerows([[gex_name[j]] for j in chosen_tfs])
    tss = gene_tss(set(target_names))
    peak_cols = {}
    for gene in target_names:
        if gene not in tss:
            peak_cols[gene] = []
            continue
        chrom, center = tss[gene]
        matches = []
        for j in atac:
            peak = genes[j]
            if not peak.startswith(chrom + "-"):
                continue
            try:
                _, a, b = peak.rsplit("-", 2)
                if int(a) <= center + 2000 and int(b) >= center - 2000:
                    matches.append(int(j))
            except ValueError:
                continue
        peak_cols[gene] = matches
    atac_test_total = np.asarray(raw_test[:, atac].sum(axis=1)).ravel()
    accessibility = {}
    for gene, cols in peak_cols.items():
        if cols:
            counts = np.asarray(raw_test[:, cols].sum(axis=1)).ravel()
            accessibility[gene] = np.log1p(counts * 1e4 / np.maximum(atac_test_total, 1))
    rows = []
    heldout_donors = donor[test_rows]
    for j in chosen_tfs:
        for g in chosen_targets:
            gene = gex_name[g]
            if gene not in accessibility:
                continue
            donor_rho = {}
            for d in sorted(HOLDOUT_DONORS):
                mask = heldout_donors == d
                rho = spearmanr(gex_test[mask, j], accessibility[gene][mask]).statistic
                donor_rho[str(d)] = None if np.isnan(rho) else float(rho)
            valid = [value for value in donor_rho.values() if value is not None]
            rows.append({"regulator": gex_name[j], "target": gene,
                         "promoter_peaks": len(peak_cols[gene]),
                         "mean_absolute_rho": float(np.mean(np.abs(valid))) if valid else None,
                         "donor_18303_rho": donor_rho.get("18303"),
                         "donor_19593_rho": donor_rho.get("19593")})
    with (OUT / "heldout_promoter_association.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    manifest = {"source": str(SOURCE), "annotation": str(GTF),
                "cell_type": "CD4+ T activated", "input_cells": len(train_rows),
                "heldout_cells": len(test_rows),
                "input_donors": sorted(int(d) for d in set(donor[train_rows])),
                "heldout_donors": sorted(HOLDOUT_DONORS),
                "tfs": [gex_name[j] for j in chosen_tfs], "targets": target_names,
                "targets_with_promoter_peaks": len(accessibility),
                "promoter_window_bp": 2000,
                "note": "descriptive TF RNA versus target promoter ATAC correlation in held-out donors; no TF occupancy or direct-edge truth"}
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(json.dumps({k: manifest[k] for k in ("input_cells", "heldout_cells", "input_donors",
                                             "heldout_donors", "targets_with_promoter_peaks")}))


if __name__ == "__main__":
    main()
