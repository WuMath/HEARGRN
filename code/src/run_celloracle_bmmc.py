"""Run CellOracle 0.20.0 on a supplied matched BMMC training gene panel.

Use its hg38 promoter motif prior and bagging-ridge network fit. The supplied
root determines the panel size; this runner supports the full selected-gene
benchmark as well as earlier pilots. Execute in the isolated WSL environment.
"""

import gzip
import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.io import mmread
from sklearn.decomposition import PCA

import celloracle as co


ROOT = Path(__file__).resolve().parents[1] / "result" / "bmmc_differential_case"
PRIOR = ROOT / "celloracle_hg38_promoter_prior.parquet"
GROUPS = ("CD4plus_T_activated", "CD4plus_T_naive", "CD14plus_Mono", "Naive_CD20plus_B")
TFS = ("BACH2", "BCL11B", "JUN", "FOS", "IKZF1", "RUNX1", "LEF1", "MEF2C", "EBF1", "PAX5", "SPI1", "CEBPA")


def run(group, prior):
    folder = ROOT / group
    dest = folder / "celloracle_grn.csv"
    if dest.exists():
        print(group, "cached", flush=True)
        return
    source = folder / "pando_input"
    with gzip.open(source / "rna.mtx.gz", "rb") as stream:
        counts = mmread(stream).T.tocsr().astype(np.float32)
    genes = (source / "genes.txt").read_text().splitlines()
    cells = (source / "cells.txt").read_text().splitlines()
    assert counts.shape == (len(cells), len(genes))
    # CellOracle's variable-gene routine assumes every supplied gene has counts.
    # An all-zero panel gene has no network information and remains zero-scored
    # when the output is projected back to the common TF-target universe.
    present = np.asarray(counts.sum(axis=0)).ravel() > 0
    counts = counts[:, present]
    genes = [gene for gene, keep in zip(genes, present) if keep]
    adata = ad.AnnData(counts)
    adata.var_names = genes
    adata.obs_names = cells
    adata.obs["context"] = group
    transformed = np.log1p(counts.toarray())
    embedding = PCA(n_components=2, random_state=20261006).fit_transform(transformed)
    adata.obsm["X_umap"] = embedding

    oracle = co.Oracle()
    # CellOracle requests n_genes-1 high-variance genes before its own
    # detection filter; a small panel can leave fewer eligible genes and
    # otherwise raise IndexError. Cap only that out-of-range request.
    score_cv_vs_mean = oracle.score_cv_vs_mean
    def score_cv_with_valid_rank(n, *args, **kwargs):
        for rank in range(n, -1, -1):
            try:
                return score_cv_vs_mean(rank, *args, **kwargs)
            except IndexError as error:
                if "out of bounds" not in str(error):
                    raise
        raise RuntimeError("CellOracle found no eligible variable genes")
    oracle.score_cv_vs_mean = score_cv_with_valid_rank
    oracle.import_anndata_as_raw_count(adata, cluster_column_name="context", embedding_name="X_umap")
    oracle.import_TF_data(TF_info_matrix=prior)
    oracle.perform_PCA(n_components=20)
    oracle.knn_imputation(k=15, n_pca_dims=15, balanced=True, b_sight=120, b_maxl=60, n_jobs=1)
    links = oracle.get_links(cluster_name_for_GRN_unit="context", alpha=10,
                             bagging_number=20, verbose_level=0, n_jobs=1)
    edges = links.links_dict[group]
    edges.to_csv(dest, index=False)
    print(group, len(edges), list(edges.columns), flush=True)


def main():
    global ROOT, PRIOR
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--groups", nargs="+", default=list(GROUPS))
    args = parser.parse_args()
    ROOT = args.root.resolve()
    PRIOR = Path(__file__).resolve().parents[1] / "result" / "bmmc_differential_case" / "celloracle_hg38_promoter_prior.parquet"
    prior = pd.read_parquet(PRIOR)
    genes = set()
    tfs = set()
    for group in args.groups:
        folder = ROOT / group / "pando_input"
        genes.update((folder / "genes.txt").read_text().splitlines())
        tfs.update((folder / "tfs.txt").read_text().splitlines() if (folder / "tfs.txt").exists() else TFS)
    absent = tfs - set(prior.columns)
    if absent:
        print("TFs absent from CellOracle motif prior and therefore zero-scored:", sorted(absent), flush=True)
    prior = prior.loc[prior["gene_short_name"].isin(genes), ["peak_id", "gene_short_name", *sorted(tfs - absent)]].copy()
    print("prior", prior.shape, flush=True)
    for group in args.groups:
        run(group, prior)


if __name__ == "__main__":
    main()
