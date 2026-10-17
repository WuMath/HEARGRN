"""Descriptive UMAPs for the BMMC and K562 case analyses.

Run with envs/.venv-umap/Scripts/python.exe. Embeddings never enter GRN inference.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import sklearn
import umap
from scipy.sparse import csc_matrix
from sklearn.decomposition import PCA

from prepare_bmmc_case import SOURCE as BMMC_SOURCE, HOLDOUT_DONORS, decode as decode_bmmc, selected_rows
from prepare_dixit_validation import SOURCE as DIXIT_SOURCE, categorical, decode as decode_dixit, log_normalized


OUT = Path("result/case_umaps")
SEED = 20261006


def embed(values: np.ndarray, n_hvg: int) -> tuple[np.ndarray, dict]:
    variance = values.var(axis=0)
    keep = np.argsort(-variance, kind="stable")[:min(n_hvg, values.shape[1])]
    x = values[:, keep]
    x = (x - x.mean(axis=0)) / np.maximum(x.std(axis=0), 1e-8)
    n_components = min(30, x.shape[1], len(x) - 1)
    pcs = PCA(n_components=n_components, svd_solver="randomized", random_state=SEED).fit_transform(x)
    coords = umap.UMAP(n_neighbors=30, min_dist=0.3, n_components=2,
                       random_state=SEED, metric="euclidean", n_jobs=1).fit_transform(pcs)
    return coords, {"hvg_count": len(keep), "pca_components": n_components,
                    "umap_neighbors": 30, "umap_min_dist": 0.3,
                    "random_seed": SEED,
                    "software": {"umap_learn": umap.__version__, "scikit_learn": sklearn.__version__}}


def save_rows(path: Path, headers: list[str], rows: list[tuple]) -> None:
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(headers)
        writer.writerows(rows)


def bmmc() -> dict:
    print("BMMC: reading selected cells", flush=True)
    with h5py.File(BMMC_SOURCE) as h5:
        obs = h5["obs"]
        codes = obs["cell_type"][:]
        categories = decode_bmmc(obs["__categories"]["cell_type"][:])
        label = categories.index("CD4+ T activated")
        donor = obs["DonorID"][:]
        case_pool = np.flatnonzero(codes == label)
        rng = np.random.default_rng(SEED)
        input_rows, heldout_rows = [], []
        for d in sorted(set(donor[case_pool])):
            candidates = rng.permutation(case_pool[donor[case_pool] == d])[:100]
            (heldout_rows if int(d) in HOLDOUT_DONORS else input_rows).extend(candidates.tolist())
        input_rows, heldout_rows = np.sort(input_rows), np.sort(heldout_rows)
        case_rows = np.r_[input_rows, heldout_rows]
        # Broad context: up to 120 cells per other annotated cell type.
        context = []
        for code in sorted(set(codes)):
            if code < 0 or code == label:
                continue
            pool = np.flatnonzero(codes == code)
            context.extend(rng.permutation(pool)[:120].tolist())
        rows = np.sort(np.r_[case_rows, context]).astype(int)
        feature_type = h5["var"]["feature_types"][:]
        gex = np.flatnonzero(feature_type == 1)
        counts = selected_rows(h5["layers"]["counts"], rows)[:, gex].toarray().astype(np.float32)
        ids = decode_bmmc(obs["_index"][rows])
        local_codes = codes[rows]
        local_donors = donor[rows]
    library = counts.sum(axis=1)
    values = np.log1p(counts * (1e4 / np.maximum(library, 1))[:, None])
    coords, settings = embed(values, 1500)
    input_set, heldout_set = set(input_rows), set(heldout_rows)
    roles = ["GRN input" if int(row) in input_set else
             "Held-out donor" if int(row) in heldout_set else "Other cell type"
             for row in rows]
    labels = [categories[int(code)] for code in local_codes]
    save_rows(OUT / "bmmc_umap_coordinates.csv",
              ["cell_id", "umap_1", "umap_2", "cell_type", "donor", "role"],
              [(ids[i], float(coords[i, 0]), float(coords[i, 1]), labels[i],
                int(local_donors[i]), roles[i]) for i in range(len(rows))])
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
    palette = plt.get_cmap("tab20")
    for j, cell_type in enumerate(sorted(set(labels))):
        mask = np.asarray([name == cell_type for name in labels])
        axes[0].scatter(coords[mask, 0], coords[mask, 1], s=5, alpha=.65,
                        color=palette(j % 20), label=cell_type, rasterized=True)
    axes[0].set_title("BMMC RNA: annotated cell types")
    axes[0].legend(loc="center left", bbox_to_anchor=(1.01, .5), fontsize=5,
                   frameon=False, markerscale=2)
    ax = axes[1]
    for role, color, size in (("Other cell type", "#c9cbd0", 4),
                              ("GRN input", "#177e89", 8),
                              ("Held-out donor", "#c05a47", 11)):
        mask = np.asarray([value == role for value in roles])
        ax.scatter(coords[mask, 0], coords[mask, 1], s=size, alpha=.75,
                   color=color, label=f"{role} (n={int(mask.sum())})", rasterized=True)
    ax.set_title("CD4+ T activated case: donor split")
    ax.legend(frameon=False, fontsize=7)
    for ax in axes:
        ax.set_xlabel("UMAP 1")
        ax.set_ylabel("UMAP 2")
        ax.set_xticks([])
        ax.set_yticks([])
    fig.tight_layout()
    fig.savefig(OUT / "bmmc_umap.pdf", bbox_inches="tight")
    fig.savefig(OUT / "bmmc_umap.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    return {"source": str(BMMC_SOURCE), "cells": len(rows),
            "grn_input_cells": len(input_rows), "heldout_cells": len(heldout_rows),
            "context_cells": len(context), "independent_donor_split": True,
            "normalization": "log1p(10000 RNA counts / cell RNA library size)",
            "feature_selection": "top 1500 variable RNA genes among plotted cells; visualization only",
            **settings}


def k562() -> dict:
    print("K562: reading selected control and TF-perturbed cells", flush=True)
    with h5py.File(DIXIT_SOURCE) as h5:
        group = h5["X"]
        shape = tuple(int(v) for v in group.attrs["shape"])
        matrix = csc_matrix((group["data"][:], group["indices"][:], group["indptr"][:]), shape=shape)
        genes = decode_dixit(h5["var"]["_index"][:])
        perturbation = categorical(h5["obs"], "perturbation")
        targets = categorical(h5["obs"], "target")
        ids = decode_dixit(h5["obs"]["_index"][:])
    manifest = json.loads(Path("result/followup_dixit/manifest.json").read_text(encoding="utf-8"))
    chosen = manifest["selected_tfs"] + manifest["selected_targets"]
    loc = {gene: j for j, gene in enumerate(genes)}
    control = np.flatnonzero(perturbation == "control")
    rng = np.random.default_rng(SEED)
    shuffled = rng.permutation(control)
    cut = int(len(control) * .7)
    input_rows = np.sort(shuffled[:cut])
    heldout_rows = np.sort(shuffled[cut:])
    treated_rows = []
    for tf in manifest["selected_tfs"]:
        pool = np.flatnonzero((targets == tf) & (perturbation != "control"))
        treated_rows.extend(rng.permutation(pool)[:100].tolist())
    treated_rows = np.sort(np.unique(treated_rows))
    rows = np.sort(np.r_[input_rows, heldout_rows, treated_rows]).astype(int)
    library = np.asarray(matrix.sum(axis=1)).ravel().astype(float)
    values = log_normalized(matrix, rows, [loc[g] for g in chosen], library)
    coords, settings = embed(values, len(chosen))
    input_set, heldout_set = set(input_rows), set(heldout_rows)
    roles = ["GRN input controls" if int(row) in input_set else
             "Held-out controls" if int(row) in heldout_set else "TF perturbation"
             for row in rows]
    save_rows(OUT / "k562_umap_coordinates.csv",
              ["cell_id", "umap_1", "umap_2", "role", "perturbed_tf"],
              [(ids[row], float(coords[i, 0]), float(coords[i, 1]), roles[i],
                str(targets[row]) if roles[i] == "TF perturbation" else "")
               for i, row in enumerate(rows)])
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 4.1))
    for role, color in (("GRN input controls", "#177e89"),
                        ("Held-out controls", "#3a5c9e"),
                        ("TF perturbation", "#c05a47")):
        mask = np.asarray([value == role for value in roles])
        axes[0].scatter(coords[mask, 0], coords[mask, 1], s=5, alpha=.65,
                        color=color, label=f"{role} (n={int(mask.sum())})", rasterized=True)
    axes[0].set_title("K562: input and evaluation cells")
    axes[0].legend(frameon=False, fontsize=7)
    axes[1].scatter(coords[:, 0], coords[:, 1], s=3, color="#d2d3d6", alpha=.45,
                    rasterized=True)
    palette = plt.get_cmap("tab10")
    for j, tf in enumerate(manifest["selected_tfs"]):
        mask = np.asarray([(roles[i] == "TF perturbation" and targets[row] == tf)
                           for i, row in enumerate(rows)])
        axes[1].scatter(coords[mask, 0], coords[mask, 1], s=8, alpha=.8,
                        color=palette(j), label=tf, rasterized=True)
    axes[1].set_title("K562: sampled TF perturbations")
    axes[1].legend(frameon=False, fontsize=7, ncol=2)
    for ax in axes:
        ax.set_xlabel("UMAP 1")
        ax.set_ylabel("UMAP 2")
        ax.set_xticks([])
        ax.set_yticks([])
    fig.tight_layout()
    fig.savefig(OUT / "k562_umap.pdf", bbox_inches="tight")
    fig.savefig(OUT / "k562_umap.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    return {"source": str(DIXIT_SOURCE), "cells": len(rows),
            "grn_input_controls": len(input_rows), "heldout_controls": len(heldout_rows),
            "sampled_perturbed_cells": len(treated_rows),
            "normalization": "log1p(10000 RNA counts / cell RNA library size)",
            "features": "8 TF and 30 target genes selected only from GRN-input controls; visualization only",
            **settings}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    results = {"interpretation": "descriptive UMAP; joint embedding for figure only; not used in GRN fitting or validation statistics",
               "bmmc": bmmc(), "k562": k562()}
    (OUT / "manifest.json").write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(json.dumps({case: {"cells": values["cells"]} for case, values in results.items()
                      if isinstance(values, dict)}), flush=True)


if __name__ == "__main__":
    main()
