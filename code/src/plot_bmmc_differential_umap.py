"""Four-context BMMC UMAP: fit on model-input donors, project held-out donors."""

import csv
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from sklearn.decomposition import PCA
import umap

from prepare_bmmc_case import decode, selected_rows
from run_bmmc_differential_case import CELL_TYPES, OUT, SOURCE


COLORS = ("#e4572e", "#3976c6", "#39a776", "#a344aa")
LABELS = ("Activated CD4 T", "Naive CD4 T", "CD14 monocyte", "Naive B")


def main():
    cell_ids, labels, split, donors = [], [], [], []
    for group_index, group in enumerate(CELL_TYPES):
        folder = OUT / group.replace(" ", "_").replace("+", "plus")
        with (folder / "input" / "ExpressionData.csv").open(newline="", encoding="utf-8") as stream:
            training = next(csv.reader(stream))[1:]
        with (folder / "heldout_cells.tsv").open(newline="", encoding="utf-8") as stream:
            heldout = list(csv.DictReader(stream, delimiter="\t"))
        cell_ids.extend(training)
        labels.extend([group_index] * len(training))
        split.extend(["model input"] * len(training))
        donors.extend([None] * len(training))
        cell_ids.extend(row["cell_id"] for row in heldout)
        labels.extend([group_index] * len(heldout))
        split.extend(["held out"] * len(heldout))
        donors.extend(int(row["donor"]) for row in heldout)
    if len(set(cell_ids)) != len(cell_ids):
        raise ValueError("duplicate case-study cell IDs")
    with h5py.File(SOURCE) as h:
        all_ids = decode(h["obs"]["_index"][:])
        index = {cell: i for i, cell in enumerate(all_ids)}
        requested = np.array([index[cell] for cell in cell_ids])
        ordered = np.argsort(requested)
        gex = np.flatnonzero(h["var"]["feature_types"][:] == 1)
        genes = decode(h["var"]["_index"][gex])
        raw = selected_rows(h["layers"]["counts"], requested[ordered])[:,gex].toarray().astype(np.float32)
    x = np.empty_like(raw)
    x[ordered] = raw
    library = x.sum(axis=1)
    x = np.log1p(x * (1e4 / np.maximum(library, 1))[:,None])
    input_mask = np.array([s == "model input" for s in split])
    variance = x[input_mask].var(axis=0)
    chosen = sorted((i for i,g in enumerate(genes) if not g.startswith(("MT-","RPL","RPS"))),
                    key=lambda i:-variance[i])[:1200]
    pca = PCA(n_components=30, svd_solver="randomized", random_state=20261006)
    z_train = pca.fit_transform(x[input_mask][:,chosen])
    z_test = pca.transform(x[~input_mask][:,chosen])
    reducer = umap.UMAP(n_neighbors=30, min_dist=.25, random_state=20261006,
                        transform_seed=20261006)
    points = np.empty((len(x),2))
    points[input_mask] = reducer.fit_transform(z_train)
    points[~input_mask] = reducer.transform(z_test)
    with (OUT / "bmmc_four_context_umap_coordinates.csv").open("w",newline="",encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["cell_id","cell_type","split","donor_if_heldout","UMAP1","UMAP2"])
        for cell,group,status,donor,coord in zip(cell_ids,labels,split,donors,points):
            writer.writerow([cell,CELL_TYPES[group],status,donor,*coord])
    fig, ax = plt.subplots(1,2,figsize=(11.2,4.9),layout="constrained")
    ax[0].scatter(points[:,0],points[:,1],s=4,c="#e8e8e8",rasterized=True)
    for j,label in enumerate(LABELS):
        use = np.array(labels)==j
        ax[0].scatter(points[use,0],points[use,1],s=4.5,c=COLORS[j],alpha=.75,
                      rasterized=True,label=label)
    ax[0].legend(loc="best",frameon=False,markerscale=3,fontsize=8)
    ax[0].set_title("a  Four annotated cell types",loc="left",fontweight="bold")
    ax[1].scatter(points[input_mask,0],points[input_mask,1],s=4,c="#d4d7dc",
                  alpha=.45,label="Model-input donors",rasterized=True)
    for donor,color in ((18303,"#12a9bd"),(19593,"#d66060")):
        use = np.array(donors,dtype=object)==donor
        ax[1].scatter(points[use,0],points[use,1],s=6,c=color,alpha=.85,
                      label=f"Held-out donor {donor}",rasterized=True)
    ax[1].legend(loc="best",frameon=False,markerscale=2,fontsize=8)
    ax[1].set_title("b  Donor-disjoint descriptive evaluation",loc="left",fontweight="bold")
    for panel in ax:
        panel.set_xlabel("UMAP1")
        panel.set_ylabel("UMAP2")
        panel.spines[["top","right"]].set_visible(False)
        panel.set_xticks([])
        panel.set_yticks([])
    fig.suptitle("BMMC four-context case: 2,396 model-input and 640 held-out cells",fontsize=12)
    for extension in ("png","pdf"):
        fig.savefig(OUT / f"bmmc_four_context_umap.{extension}",dpi=260,bbox_inches="tight")
    plt.close(fig)
    print("UMAP plotted",len(x),"cells", flush=True)


if __name__ == "__main__":
    main()
