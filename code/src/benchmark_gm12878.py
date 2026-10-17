"""Matched RNA pilot on the supplied GM12878 simulated data."""

from __future__ import annotations

from heargrn.paths import data_path, cellline_path

import csv
import hashlib
import json
from dataclasses import replace
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from arboreto.algo import RF_KWARGS, SGBM_KWARGS
from arboreto.core import infer_partial_network
from scipy.sparse import csr_matrix
from sklearn.metrics import average_precision_score, roc_auc_score

from heargrn import Config, run_dataset
from score_bmmc_data_driven_benchmark import expected_topk


ROOT = Path(__file__).resolve().parents[1]
SOURCE = cellline_path('GM12878')
OUT = ROOT / "result" / "gm12878_scenicplus_pilot"
SEED = 20261013


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def fbeta(precision, recall, beta=.1):
    den = beta * beta * precision + recall
    return (1 + beta * beta) * precision * recall / den if den else 0.0


def prepare():
    OUT.mkdir(parents=True, exist_ok=True)
    network = pd.read_pickle(SOURCE / "benchmark_tf_gene_network.pkl")
    if network.duplicated(["TF", "Gene"]).any() or not set(network.label.unique()) <= {0, 1}:
        raise ValueError("Invalid network pair labels")
    with h5py.File(SOURCE / "rna_origin.h5ad") as h:
        names = [x.decode() for x in h["var/Geneid"][:]]
        cells = [x.decode() for x in h["obs/_index"][:]]
        g = h["X"]
        raw = csr_matrix((g["data"][:], g["indices"][:], g["indptr"][:]),
                         shape=tuple(g.attrs["shape"]))
    if len(names) != len(set(names)):
        raise ValueError("Duplicate RNA gene names")
    name_index = {gene: i for i, gene in enumerate(names)}
    tf_pool = sorted(set(network.TF) & set(name_index))
    target_pool = sorted((set(network.Gene) & set(name_index)) - set(network.TF))
    all_genes = tf_pool + target_pool
    counts = raw[:, [name_index[g] for g in all_genes]].toarray().astype(np.float64)
    library = np.asarray(raw.sum(axis=1)).ravel()
    x = np.log1p(counts * (1e4 / np.maximum(library, 1))[:, None])
    variance = x.var(axis=0, ddof=1)
    var_by_gene = dict(zip(all_genes, variance))
    tf_selected = sorted(tf_pool, key=lambda g: (-var_by_gene[g], g))[:8]
    target_selected = sorted(target_pool, key=lambda g: (-var_by_gene[g], g))[:40]
    chosen = tf_selected + target_selected
    chosen_x = x[:, [all_genes.index(g) for g in chosen]]
    pairs = network[network.TF.isin(tf_selected) & network.Gene.isin(target_selected)]
    if len(pairs) < 50 or pairs.label.nunique() != 2:
        raise ValueError("Selected panel has insufficient labelled pairs")
    input_dir = OUT / "input"
    input_dir.mkdir(exist_ok=True)
    with (input_dir / "ExpressionData.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow([""] + cells)
        for j, gene in enumerate(chosen):
            writer.writerow([gene] + chosen_x[:, j].tolist())
    (input_dir / "tfs.txt").write_text("\n".join(tf_selected) + "\n", encoding="utf-8")
    pairs[["TF", "Gene", "label"]].rename(columns={"TF": "regulator", "Gene": "target"}).to_csv(
        OUT / "reference_pairs.csv", index=False)
    manifest = {"source": str(SOURCE), "rna_sha256": digest(SOURCE / "rna_origin.h5ad"),
                "network_sha256": digest(SOURCE / "benchmark_tf_gene_network.pkl"),
                "selection": "top 8 network TFs and top 40 non-TF network targets by RNA logCP10k variance",
                "tf": tf_selected, "targets": target_selected, "cells": len(cells),
                "reference_pairs": len(pairs), "reference_positives": int(pairs.label.sum()),
                "full_network_pairs": len(network), "full_network_positives": int(network.label.sum()),
                "label_value_separation": bool(network.loc[network.label.eq(0), "value"].max() <
                                               network.loc[network.label.eq(1), "value"].min()),
                "warning": "Supplied labels are value-thresholded operational labels, not independent causal truth; only listed pairs are evaluated."}
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return chosen, chosen_x, tf_selected, target_selected


def fit_trees(chosen, x, tfs, targets):
    tf_matrix = x[:, [chosen.index(tf) for tf in tfs]]
    rows = []
    for method, kind, options in (("GENIE3", "RF", RF_KWARGS),
                                  ("GRNBoost2", "GBM", SGBM_KWARGS)):
        for i, target in enumerate(targets, 1):
            chunk = infer_partial_network(kind, options, tf_matrix, tfs,
                                          target, x[:, chosen.index(target)],
                                          include_meta=False, seed=SEED)
            for row in chunk.itertuples(index=False):
                rows.append((method, row.TF, row.target, float(row.importance)))
            if i % 10 == 0:
                print(method, i, "/", len(targets), flush=True)
    pd.DataFrame(rows, columns=["method", "regulator", "target", "score"]).to_csv(
        OUT / "tree_edges.csv", index=False)


def score():
    truth = pd.read_csv(OUT / "reference_pairs.csv")
    preds = pd.read_csv(OUT / "abductgrn" / "predicted_edges.csv")
    trees = pd.read_csv(OUT / "tree_edges.csv")
    methods = {
        "AbductGRN-RNA": preds[["regulator", "target", "score"]],
        "GENIE3": trees.loc[trees.method.eq("GENIE3"), ["regulator", "target", "score"]],
        "GRNBoost2": trees.loc[trees.method.eq("GRNBoost2"), ["regulator", "target", "score"]],
    }
    multiome_path = OUT / "abductgrn_multiome" / "predicted_edges.csv"
    if multiome_path.exists():
        methods["AbductGRN+MultiomeRescue"] = pd.read_csv(multiome_path)[
            ["regulator", "target", "score"]]
    pando_path = OUT / "pando_input" / "pando_coefficients.csv"
    if pando_path.exists():
        pando = pd.read_csv(pando_path)
        pando["score"] = pando.estimate.abs()
        methods["Pando"] = (pando.groupby(["tf", "target"], as_index=False).score.max()
                            .rename(columns={"tf": "regulator"}))
    figr_path = OUT / "figr_input" / "figr_grn.csv"
    if figr_path.exists():
        figr = pd.read_csv(figr_path)
        if len(figr):
            figr["score"] = figr.Score.abs()
            methods["FigR"] = (figr.groupby(["Motif", "DORC"], as_index=False).score.max()
                               .rename(columns={"Motif": "regulator", "DORC": "target"}))
        else:
            methods["FigR"] = pd.DataFrame(columns=["regulator", "target", "score"])
    oracle_path = OUT / "GM12878" / "celloracle_grn.csv"
    if oracle_path.exists():
        oracle = pd.read_csv(oracle_path)
        oracle["score"] = oracle.coef_mean.abs()
        methods["CellOracle"] = (oracle.groupby(["source", "target"], as_index=False).score.max()
                                 .rename(columns={"source": "regulator"}))
    results, edges = [], []
    for method, source in methods.items():
        if source.duplicated(["regulator", "target"]).any():
            raise ValueError(f"Duplicate {method} edges")
        frame = truth.merge(source[["regulator", "target", "score"]],
                            on=["regulator", "target"], how="left", validate="one_to_one")
        y = frame.label.to_numpy(dtype=int)
        s = frame.score.fillna(0).to_numpy(dtype=float)
        if not np.isfinite(s).all() or (s < 0).any():
            raise ValueError(f"Invalid {method} score")
        k, precision, recall, f1 = expected_topk(y, s)
        results.append({"method": method, "n_pairs": len(y), "positives": int(y.sum()),
                        "prevalence": float(y.mean()), "top_k": k,
                        "scored_pairs": int(frame.score.notna().sum()),
                        "nonzero_scores": int((s > 0).sum()),
                        "precision_at_k": precision, "recall_at_k": recall,
                        "f1_at_k": f1, "f01_at_k": fbeta(precision, recall),
                        "ap": float(average_precision_score(y, s)),
                        "auroc": float(roc_auc_score(y, s))})
        edges.append(frame.assign(method=method, score=s))
    pd.DataFrame(results).to_csv(OUT / "metrics.csv", index=False)
    pd.concat(edges, ignore_index=True).to_csv(OUT / "scored_pairs.csv", index=False)
    manifest_path = OUT / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["completed_methods"] = list(methods)
    manifest["metric_policy"] = "Listed pairs only; top ceil(20%) with expected TP for tied boundary; full-list AP and AUROC; absent predictions score zero."
    network = pd.read_pickle(SOURCE / "benchmark_tf_gene_network.pkl")
    manifest["label_value_boundary"] = {
        "max_label_0": float(network.loc[network.label.eq(0), "value"].max()),
        "min_label_1": float(network.loc[network.label.eq(1), "value"].min()),
    }
    with h5py.File(SOURCE / "rna_origin.h5ad") as rna, h5py.File(SOURCE / "atac_origin.h5ad") as atac:
        manifest["paired_rna_atac_cells"] = len(set(rna["obs/_index"][:]) & set(atac["obs/_index"][:]))
    manifest["source_file_bytes"] = {
        name: (SOURCE / name).stat().st_size for name in
        ("rna_origin.h5ad", "atac_origin.h5ad", "combined_chip_seq.parquet",
         "hic_data_new.pkl", "benchmark_tf_gene_network.pkl")
    }
    manifest["raw_chip_hic_inference_used"] = False
    manifest["status"] = "completed_small_panel_pilot_not_full_37076_pair_benchmark"
    manifest["method_notes"] = {
        "Pando": "40 target fits requested; KTN1 fit emitted a warning. Absent pair predictions score zero.",
        "FigR": "Official DORC cutoff yielded 5 DORC genes; only resulting TF-target predictions receive nonzero scores.",
        "CellOracle": "Runner warned that 48 supplied genes is below its intended roughly 1000-3000 gene scale.",
        "AbductGRN+MultiomeRescue": "Uses existing hg38 promoter motif prior and discovery-cell ATAC; fixed weights from project development runs.",
    }
    manifest["reference_provenance_limit"] = (
        "No generator script for benchmark_tf_gene_network.pkl was supplied. "
        "The label is perfectly separated by value. Raw ChIP-seq and Hi-C files "
        "were inventoried but not loaded into predictors or independently used as truth.")
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(pd.DataFrame(results).to_string(index=False), flush=True)


def main():
    chosen, x, tfs, targets = prepare()
    cfg = replace(Config(), seed=SEED, max_real_tfs=len(tfs),
                  max_real_targets=len(targets), parent_expansion="screened",
                  edge_score_mode="gain_rank", max_gene_competitors=8)
    print("Running AbductGRN", flush=True)
    run_dataset(OUT / "input", OUT / "abductgrn", cfg, tf_names=set(tfs))
    print("Running tree baselines", flush=True)
    fit_trees(chosen, x, tfs, targets)
    score()


if __name__ == "__main__":
    main()
