"""Select BMMC TFs and differential targets without looking at edge labels.

Selection uses only model-fitting donors shared by the four cell types. A TF needs a HOCOMOCO
CORE motif and RNA detection in >=10% of cells in >=4 fitting donors. A target
is a gene upregulated in at least one of four cell types versus the
other three, using donor-paired pseudobulk log2(CPM+1) contrasts. Benjamini-
Hochberg q <= 0.05 and median log2 fold change >= 1 are fixed selection rules.
No ChIP, Hi-C, ATAC, or held-out donor data enter target selection.
"""

from heargrn.paths import data_path, cellline_path

import argparse
import json
import re
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.stats import ttest_1samp

from prepare_bmmc_case import decode, selected_rows


DATA = data_path('GSE194122_openproblems_neurips2021_multiome_BMMC_processed.h5ad')
MOTIFS = data_path('H12CORE_meme_format.meme')
CELL_TYPES = ("CD4+ T activated", "CD4+ T naive", "CD14+ Mono", "Naive CD20+ B")
HELDOUT = {18303, 19593}


def motif_tfs(path):
    return {m.group(1) for m in re.finditer(r"(?m)^MOTIF ([^.\s]+)\.H12CORE\.0\.", path.read_text())}


def bh(p):
    values = np.asarray(p, dtype=float)
    order = np.argsort(values)
    ranks = np.arange(1, len(values) + 1)
    out = np.empty(len(values))
    out[order] = np.minimum(1, np.minimum.accumulate((values[order] * len(values) / ranks)[::-1])[::-1])
    return out


def select(source, motifs, out, cells_per_donor, seed):
    motif_names = motif_tfs(motifs)
    rng = np.random.default_rng(seed)
    with h5py.File(source) as h:
        obs = h["obs"]
        labels = decode(obs["__categories"]["cell_type"][:])
        cell_label = obs["cell_type"][:]
        donors = obs["DonorID"][:]
        names = decode(h["var"]["_index"][:])
        gex_cols = np.flatnonzero(h["var"]["feature_types"][:] == 1)
        genes = np.asarray([names[j] for j in gex_cols])
        if len(set(genes)) != len(genes):
            raise ValueError("Duplicate RNA gene names")
        complete = []
        for context in CELL_TYPES:
            context_donors, counts = np.unique(
                donors[cell_label == labels.index(context)], return_counts=True)
            complete.append({int(d) for d, n in zip(context_donors, counts)
                             if int(d) not in HELDOUT and n >= cells_per_donor})
        training_donors = sorted(set.intersection(*complete))
        if len(training_donors) < 3:
            raise ValueError("Fewer than three complete fitting donors")
        shape = (len(CELL_TYPES), len(training_donors), len(genes))
        sums = np.zeros(shape, dtype=np.float64)
        detection = np.zeros(shape, dtype=np.float64)
        n_cells = np.zeros(shape[:2], dtype=int)
        for ci, context in enumerate(CELL_TYPES):
            pool = np.flatnonzero(cell_label == labels.index(context))
            for donor in sorted(set(map(int, donors[pool]))):
                available = pool[donors[pool] == donor]
                chosen = rng.permutation(available)[:cells_per_donor]
                if donor not in training_donors:
                    continue
                di = training_donors.index(donor)
                matrix = selected_rows(h["layers"]["counts"], chosen)[:, gex_cols]
                sums[ci, di] = np.asarray(matrix.sum(axis=0)).ravel()
                detection[ci, di] = np.asarray((matrix > 0).sum(axis=0)).ravel()
                n_cells[ci, di] = len(chosen)
        if np.any(n_cells == 0):
            raise ValueError("At least one context lacks a fitting donor")

    motif_mask = np.isin(genes, list(motif_names))
    tf_rows = []
    selected_by_context = {}
    for ci, context in enumerate(CELL_TYPES):
        fractions = detection[ci] / n_cells[ci, :, None]
        n_detected_donors = (fractions >= .1).sum(axis=0)
        eligible = motif_mask & (n_detected_donors >= 4)
        selected_by_context[context] = set(genes[eligible])
        for gi in np.flatnonzero(motif_mask):
            tf_rows.append({"cell_type": context, "tf": genes[gi],
                            "mean_detection_fraction": float(fractions[:, gi].mean()),
                            "donors_detected_ge_10pct": int(n_detected_donors[gi]),
                            "selected": bool(eligible[gi])})

    # Equal-cell pseudobulks per donor and context; the denominator is each
    # sample's entire RNA library, not the selected panel library.
    cpm = 1e6 * sums / np.maximum(sums.sum(axis=2, keepdims=True), 1)
    rows = []
    selected_targets = set()
    for ci, context in enumerate(CELL_TYPES):
        other = np.delete(cpm, ci, axis=0).mean(axis=0)
        difference = np.log2(cpm[ci] + 1) - np.log2(other + 1)
        med = np.median(difference, axis=0)
        p = np.nan_to_num(ttest_1samp(difference, 0, axis=0, alternative="greater").pvalue,
                          nan=1.0, posinf=1.0, neginf=1.0)
        p = np.clip(p, 0, 1)
        q = bh(p)
        selected = (q <= .05) & (med >= 1)
        selected_targets.update(genes[selected])
        for gi in np.flatnonzero(selected):
            rows.append({"cell_type": context, "target": genes[gi],
                         "median_log2_cpm_difference": float(med[gi]),
                         "p_value": float(p[gi]), "q_value": float(q[gi])})

    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(tf_rows).to_csv(out / "tf_selection.csv", index=False)
    pd.DataFrame(rows, columns=["cell_type", "target", "median_log2_cpm_difference",
                                "p_value", "q_value"]).to_csv(out / "de_targets.csv", index=False)
    pd.DataFrame({"TF": sorted(set.union(*selected_by_context.values()))}).to_csv(out / "selected_tfs.csv", index=False)
    pd.DataFrame({"target": sorted(selected_targets)}).to_csv(out / "selected_targets.csv", index=False)
    manifest = {"source": str(source), "motif_source": str(motifs),
                "fitting_donors": training_donors, "excluded_holdout_donors": sorted(HELDOUT),
                "cells_per_donor": cells_per_donor, "seed": seed,
                "tf_rule": "HOCOMOCO12 CORE motif and RNA detection >=10% in >=4 fitting donors per cell type",
                "target_rule": "donor-paired pseudobulk one-sided t test, BH q<=0.05 and median log2(CPM+1) difference>=1 in >=1 of four contexts; TF targets allowed, self-edges excluded at scoring",
                "tf_counts": {c: len(selected_by_context[c]) for c in CELL_TYPES},
                "de_counts": pd.Series([r["cell_type"] for r in rows]).value_counts().to_dict(),
                "union_tfs": len(set.union(*selected_by_context.values())),
                "union_targets": len(selected_targets),
                "note": "Selection only; structural edge labels and benchmark scores are not computed here."}
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", type=Path, default=DATA)
    parser.add_argument("--motifs", type=Path, default=MOTIFS)
    parser.add_argument("--output", type=Path, default=Path("result/bmmc_data_driven_panel"))
    parser.add_argument("--cells-per-donor", type=int, default=80)
    parser.add_argument("--seed", type=int, default=20261006)
    args = parser.parse_args()
    select(args.source, args.motifs, args.output, args.cells_per_donor, args.seed)
