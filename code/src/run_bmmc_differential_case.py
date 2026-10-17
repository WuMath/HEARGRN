"""Four-lineage BMMC AbductGRN case study with a common edge universe.

The TF/target panel and donor split are fixed before any network fit. The
held-out donors are used only for descriptive replication of RNA associations;
they are not TF-binding truth or a calibration set for edge FDR.
"""

from heargrn.paths import data_path, cellline_path

import csv
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.stats import spearmanr

from heargrn.pipeline import Config, jaspar_tf_names, run_dataset
from prepare_bmmc_case import decode, selected_rows


SOURCE = data_path('GSE194122_openproblems_neurips2021_multiome_BMMC_processed.h5ad')
MOTIFS = data_path('JASPAR2026_CORE_vertebrates_non-redundant_pfms.meme')
OUT = Path("result/bmmc_differential_case")
CELL_TYPES = ("CD4+ T activated", "CD4+ T naive", "CD14+ Mono", "Naive CD20+ B")
HELDOUT_DONORS = {18303, 19593}
TFS = ("BACH2", "BCL11B", "JUN", "FOS", "IKZF1", "RUNX1", "LEF1", "MEF2C", "EBF1", "PAX5", "SPI1", "CEBPA")
TARGETS = ("AFF3", "VCAN", "BANK1", "PLCG2", "SKAP1", "LYN", "CD74", "INPP4B", "BCL2", "PRKCH", "DPYD", "PDE4D", "PLXDC2", "CAMK4", "TNFAIP3", "ANXA1", "AOAH", "FYN", "CD69", "TXNIP", "NKG7", "GZMB", "IL7R", "CCR7")
N_PER_DONOR = 80
SEED = 20261006


def write_expression(path, gene_names, matrix, cell_ids):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow([""] + cell_ids)
        for j, gene in enumerate(gene_names):
            writer.writerow([gene] + matrix[:, j].tolist())


def read_edges(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return {(r["regulator"], r["target"]): r for r in csv.DictReader(stream)}


def main():
    motif_tfs = jaspar_tf_names(MOTIFS)
    assert all(tf in motif_tfs for tf in TFS), "TF panel must have independent motifs"
    genes = TFS + TARGETS
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    samples = {}
    with h5py.File(SOURCE) as h:
        obs = h["obs"]
        labels = decode(obs["__categories"]["cell_type"][:])
        cell_type = obs["cell_type"][:]
        donors = obs["DonorID"][:]
        cell_ids = decode(obs["_index"][:])
        names = decode(h["var"]["_index"][:])
        gex = np.flatnonzero(h["var"]["feature_types"][:] == 1)
        gex_names = [names[j] for j in gex]
        assert len(gex_names) == len(set(gex_names))
        missing = set(genes) - set(gex_names)
        if missing:
            raise ValueError(f"missing genes: {sorted(missing)}")
        columns = [int(gex[gex_names.index(gene)]) for gene in genes]
        all_gex = gex
        for name in CELL_TYPES:
            pool = np.flatnonzero(cell_type == labels.index(name))
            train, test = [], []
            for donor in sorted(set(donors[pool])):
                chosen = rng.permutation(pool[donors[pool] == donor])[:N_PER_DONOR]
                (test if int(donor) in HELDOUT_DONORS else train).extend(chosen.tolist())
            train = np.array(sorted(train), dtype=int)
            test = np.array(sorted(test), dtype=int)
            assert not (set(donors[train]) & set(donors[test]))
            # Preserve full RNA library size when normalizing the fixed panel.
            raw = selected_rows(h["layers"]["counts"], np.r_[train, test])
            library = np.asarray(raw[:, all_gex].sum(axis=1)).ravel()
            panel = raw[:, columns].toarray().astype(np.float64)
            norm = np.log1p(panel * (1e4 / np.maximum(library, 1))[:, None])
            x_train = norm[:len(train)]
            x_test = norm[len(train):]
            folder = OUT / name.replace(" ", "_").replace("+", "plus") / "input"
            write_expression(folder / "ExpressionData.csv", genes, x_train,
                             [cell_ids[i] for i in train])
            (folder.parent / "heldout_cells.tsv").write_text(
                "cell_id\tdonor\n" + "".join(f"{cell_ids[i]}\t{int(donors[i])}\n" for i in test),
                encoding="utf-8")
            samples[name] = {"folder": folder, "train": train, "test": test,
                             "x_test": x_test, "test_donors": donors[test],
                             "train_donors": sorted(map(int, set(donors[train]))),
                             "heldout_donors": sorted(map(int, set(donors[test])))}
            print(f"Prepared {name}: {len(train)} fit cells, {len(test)} held-out cells", flush=True)

    cfg = Config(seed=SEED, modules=3, compare_static=False)
    edge_tables = {}
    summaries = {}
    for name in CELL_TYPES:
        fit_dir = samples[name]["folder"].parent / "fit"
        if (fit_dir / "predicted_edges.csv").exists() and (fit_dir / "summary.json").exists():
            summary = json.loads((fit_dir / "summary.json").read_text(encoding="utf-8"))
        else:
            summary = run_dataset(samples[name]["folder"], fit_dir, cfg, tf_names=motif_tfs)
        edge_tables[name] = read_edges(fit_dir / "predicted_edges.csv")
        summaries[name] = {"cells": summary["cells"], "candidate_edges": summary["candidate_edges"],
                           "supported_edges": summary["supported_edges"],
                           "input_donors": samples[name]["train_donors"],
                           "heldout_donors": samples[name]["heldout_donors"]}
        print(f"Fitted {name}: {summary['candidate_edges']} candidates, {summary['supported_edges']} supported", flush=True)

    rows = []
    for tf in TFS:
        for target in TARGETS:
            scores = np.array([float(edge_tables[name][tf, target]["score"]) for name in CELL_TYPES])
            for group_index, name in enumerate(CELL_TYPES):
                item = edge_tables[name][tf, target]
                x = samples[name]["x_test"]
                held = samples[name]["test_donors"]
                per_donor = []
                for donor in sorted(set(held)):
                    subset = held == donor
                    rho = spearmanr(x[subset, genes.index(tf)], x[subset, genes.index(target)]).statistic
                    per_donor.append(float(rho) if np.isfinite(rho) else np.nan)
                rows.append({"cell_type": name, "regulator": tf, "target": target,
                             "score": scores[group_index], "state": item["state"],
                             "candidate": int(item["candidate"]),
                             "specificity_margin": float(scores[group_index] - np.max(np.delete(scores, group_index))),
                             "heldout_donor1_rho": per_donor[0], "heldout_donor2_rho": per_donor[1],
                             "heldout_mean_absolute_rho": float(np.nanmean(np.abs(per_donor))) if np.isfinite(per_donor).any() else np.nan,
                             "heldout_direction_agreement": int(np.isfinite(per_donor).all() and np.sign(per_donor[0]) == np.sign(per_donor[1]) and per_donor[0] != 0),
                             "pred_gain": item["pred_gain"], "stability": item["stability"],
                             "slope": item["slope"]})
    with (OUT / "differential_edges.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    manifest = {"source": str(SOURCE), "motif_source": str(MOTIFS), "cell_types": CELL_TYPES,
                "tfs": TFS, "targets": TARGETS, "cells_per_donor_cap": N_PER_DONOR,
                "heldout_donors": sorted(HELDOUT_DONORS), "seed": SEED,
                "score_definition": "AbductGRN positive held-out predictive gain times stability, zero for unqueried edges",
                "specificity_margin": "within-cell-type score minus highest score among three other cell types",
                "heldout_check": "two donor-specific TF-target RNA Spearman correlations, descriptive only",
                "warnings": ["Cell types have distinct biological and technical compositions; cross-context score differences are descriptive.",
                             "RNA correlation does not establish direct TF binding or causal regulation.",
                             "Candidate absence produces score zero and is not evidence of no regulation."],
                "summaries": summaries}
    (OUT / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    print("Top specificity margins:")
    for row in sorted((r for r in rows if r["score"] > 0), key=lambda r:-r["specificity_margin"])[:20]:
        print(row["cell_type"], row["regulator"], row["target"], round(row["score"], 4),
              row["state"], round(row["specificity_margin"], 4),
              round(row["heldout_mean_absolute_rho"], 3), row["heldout_direction_agreement"])


if __name__ == "__main__":
    main()
