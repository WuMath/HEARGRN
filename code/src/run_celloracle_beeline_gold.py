"""CellOracle 0.20.0 on BEELINE networks with no motif restriction.

The base-GRN uses the same regulator and target panel as each frozen
AbductGRN run. GSD/HSC use externally annotated TFs; dyn-CY has anonymous
synthetic genes, so all observed genes can regulate other observed genes.
This tests CellOracle's regression stage without transferring real-genome
motifs to the simulated expression.
"""

from heargrn.paths import data_path, cellline_path

import argparse
import csv
from pathlib import Path

import anndata as ad
import celloracle as co
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA


ROOT = Path(__file__).resolve().parents[1]
DATA_CANDIDATES = (
    data_path('BEELINE-data/inputs'),
    data_path('BEELINE-data/inputs'),
)
DATA = next((path for path in DATA_CANDIDATES if path.exists()), DATA_CANDIDATES[0])
OUT = ROOT / "result" / "gold_grn_classification" / "celloracle_all_tf_prior"
FAMILIES = ("GSD", "HSC", "mCAD", "VSC", "dyn-BF", "dyn-BFC",
            "dyn-CY", "dyn-LI", "dyn-LL", "dyn-TF")


def run(family, repeat, overwrite=False):
    synthetic = family.startswith("dyn-")
    source = "Synthetic" if synthetic else "Curated"
    cells = 500 if synthetic else 2000
    tag = f"{family}-{cells}-{repeat}"
    key = f"{source}_{family}_{tag}"
    output = OUT / f"{key}_edges.csv"
    if output.exists() and not overwrite:
        print(key, "cached", flush=True)
        return
    np.random.seed(20261013 + FAMILIES.index(family) * 100 + repeat)
    expression = pd.read_csv(DATA / source / family / tag / "ExpressionData.csv", index_col=0).T
    expression.index = expression.index.astype(str)
    original_folder = (ROOT / "result" / "gsd_jaspar_30" if family == "GSD" else
                       ROOT / "result" / "hsc_jaspar_10" if family == "HSC" else
                       ROOT / "result" / "dyn_bf_100_500" if family == "dyn-BF" else
                       ROOT / "result" / "beeline_expanded_2026-10-07")
    original = original_folder / key / "predicted_edges.csv"
    with original.open(newline="", encoding="utf-8") as stream:
        original_rows = list(csv.DictReader(stream))
    tfs = sorted({r["regulator"] for r in original_rows})
    targets = sorted({r["target"] for r in original_rows})
    if not all(gene in expression for gene in tfs + targets):
        raise ValueError(f"missing genes in {tag}")
    genes = list(expression.columns)
    adata = ad.AnnData(expression.to_numpy(dtype=np.float32))
    adata.obs_names = expression.index
    adata.var_names = genes
    adata.obs["context"] = "all"
    adata.obsm["X_umap"] = PCA(n_components=2, random_state=20261006).fit_transform(np.log1p(np.maximum(adata.X, 0)))
    # BoolODE outputs continuous, nonnegative expression, not UMI counts.
    # Import as normalized expression and retain this limitation in reporting.
    adata.layers["raw_count"] = np.maximum(adata.X, 0).copy()
    adata.X = np.log1p(np.maximum(adata.X, 0))
    oracle = co.Oracle()
    oracle.import_anndata_as_normalized_count(adata, cluster_column_name="context", embedding_name="X_umap")
    oracle.import_TF_data(TFdict={gene: [tf for tf in tfs if tf != gene] for gene in genes})
    components = min(8, len(genes) - 2)
    oracle.perform_PCA(n_components=components + 2)
    oracle.knn_imputation(k=15, n_pca_dims=components, balanced=True,
                          b_sight=120, b_maxl=60, n_jobs=1)
    links = oracle.get_links(cluster_name_for_GRN_unit="context", alpha=10,
                             bagging_number=20, verbose_level=0, n_jobs=1)
    edges = links.links_dict["all"]
    output.parent.mkdir(parents=True, exist_ok=True)
    edges.to_csv(output, index=False)
    print(key, len(edges), flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--families", nargs="+", choices=FAMILIES,
                        default=list(FAMILIES))
    parser.add_argument("--repeats", nargs="+", type=int,
                        default=list(range(1, 11)))
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()
    if any(repeat < 1 or repeat > 10 for repeat in args.repeats):
        parser.error("repeats must lie between 1 and 10")
    for family in args.families:
        for repeat in args.repeats:
            run(family, repeat, overwrite=args.overwrite)


if __name__ == "__main__":
    main()
