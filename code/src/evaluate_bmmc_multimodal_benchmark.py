"""Evaluate matched BMMC networks against held-out donor promoter ATAC associations.

The endpoint is descriptive cross-modal correlation, not a binding or causal
edge-truth benchmark. Pando region coefficients are collapsed by maximum
absolute coefficient to a TF-target score, with sum-absolute sensitivity.
"""

import csv
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.stats import spearmanr

from prepare_bmmc_case import decode, gene_tss, selected_rows
from run_bmmc_differential_case import CELL_TYPES, OUT, SOURCE, TARGETS, TFS


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def main():
    tss = gene_tss(set(TARGETS))
    pair_list = [(tf, gene) for tf in TFS for gene in TARGETS]
    case = {(r["cell_type"], r["regulator"], r["target"]): r
            for r in read_csv(OUT / "differential_edges.csv")}
    summary = {"endpoint": "mean absolute per-donor Spearman(TF RNA, target promoter ATAC) in held-out donors 18303 and 19593",
               "promoter_window_bp": 2000,
               "warning": "Promoter accessibility is not TF occupancy, directed binding, perturbation effect, or a complete negative-labelled edge truth.",
               "pando_collapse": "max absolute region-level coefficient; sum absolute coefficient sensitivity",
               "figr_collapse": "absolute official FigR Score; absent DORC targets score zero",
               "celloracle_collapse": "absolute coefficient from official CellOracle 0.20.0 bagging-ridge; absent promoter-prior edges score zero; fixed 36-gene panel",
               "contexts": {}}
    output_rows = []
    with h5py.File(SOURCE) as h:
        obs_ids = decode(h["obs"]["_index"][:])
        obs_index = {cell: index for index, cell in enumerate(obs_ids)}
        features = decode(h["var"]["_index"][:])
        types = h["var"]["feature_types"][:]
        gex = np.flatnonzero(types == 1)
        atac = np.flatnonzero(types == 0)
        gex_names = {features[index]: int(index) for index in gex}
        peak_map = {}
        for gene in TARGETS:
            if gene not in tss:
                peak_map[gene] = []
                continue
            chrom, center = tss[gene]
            hits = []
            for index in atac:
                peak = features[index]
                if not peak.startswith(chrom + "-"):
                    continue
                try:
                    _, a, b = peak.rsplit("-", 2)
                    if int(a) <= center + 2000 and int(b) >= center - 2000:
                        hits.append(int(index))
                except ValueError:
                    pass
            peak_map[gene] = hits
        for group in CELL_TYPES:
            folder = OUT / group.replace(" ", "_").replace("+", "plus")
            with (folder / "heldout_cells.tsv").open(newline="", encoding="utf-8") as stream:
                heldout = list(csv.DictReader(stream, delimiter="\t"))
            indices = np.array([obs_index[row["cell_id"]] for row in heldout], dtype=int)
            donors = np.array([int(row["donor"]) for row in heldout])
            raw = selected_rows(h["layers"]["counts"], indices)
            rna_total = np.asarray(raw[:, gex].sum(axis=1)).ravel()
            atac_total = np.asarray(raw[:, atac].sum(axis=1)).ravel()
            tf_rna = {}
            for tf in TFS:
                count = np.asarray(raw[:, gex_names[tf]].todense()).ravel()
                tf_rna[tf] = np.log1p(count * 1e4 / np.maximum(rna_total, 1))
            promoter = {}
            for gene, peaks in peak_map.items():
                if peaks:
                    count = np.asarray(raw[:, peaks].sum(axis=1)).ravel()
                    promoter[gene] = np.log1p(count * 1e4 / np.maximum(atac_total, 1))
            pando_rows = read_csv(folder / "pando_input" / "pando_coefficients.csv")
            pando_max, pando_sum = {}, {}
            for row in pando_rows:
                pair = row["tf"], row["target"]
                if pair not in pair_list:
                    continue
                value = abs(float(row["estimate"]))
                pando_max[pair] = max(pando_max.get(pair, 0), value)
                pando_sum[pair] = pando_sum.get(pair, 0) + value
            figr_path = folder / "figr_input" / "figr_grn.csv"
            figr_rows = read_csv(figr_path) if figr_path.exists() else []
            figr_score = {(row["Motif"], row["DORC"]): abs(float(row["Score"]))
                          for row in figr_rows if row["Motif"] in TFS and row["DORC"] in TARGETS}
            oracle_rows = read_csv(folder / "celloracle_grn.csv")
            oracle_score = {(row["source"], row["target"]): abs(float(row["coef_mean"]))
                            for row in oracle_rows if row["source"] in TFS and row["target"] in TARGETS}
            tree = read_csv(folder / "tree_baseline_edges.csv")
            tree_scores = {(row["method"], row["regulator"], row["target"]): float(row["score"])
                           for row in tree}
            endpoint = []
            for tf, gene in pair_list:
                donor_rho = []
                if gene in promoter:
                    for donor in sorted(set(donors)):
                        selected = donors == donor
                        rho = spearmanr(tf_rna[tf][selected], promoter[gene][selected]).statistic
                        donor_rho.append(float(rho) if np.isfinite(rho) else np.nan)
                else:
                    donor_rho = [np.nan, np.nan]
                value = float(np.mean(np.abs(donor_rho))) if np.isfinite(donor_rho).all() else np.nan
                endpoint.append(value)
                output_rows.append({"cell_type": group, "regulator": tf, "target": gene,
                                    "promoter_peaks": len(peak_map[gene]),
                                    "donor_18303_rho": donor_rho[0],
                                    "donor_19593_rho": donor_rho[1],
                                    "mean_abs_rho": value,
                                    "abductgrn_score": float(case[group, tf, gene]["score"]),
                                    "genie3_score": tree_scores.get(("GENIE3",tf,gene),0),
                                    "grnboost2_score": tree_scores.get(("GRNBoost2",tf,gene),0),
                                    "pando_max_abs_coef": pando_max.get((tf,gene),0),
                                    "pando_sum_abs_coef": pando_sum.get((tf,gene),0),
                                    "figr_abs_score": figr_score.get((tf,gene),0),
                                    "celloracle_abs_coef": oracle_score.get((tf,gene),0)})
            relevant = output_rows[-len(pair_list):]
            target = np.array(endpoint)
            valid = np.isfinite(target)
            context = {"heldout_cells": len(indices), "targets_with_promoter_peaks": len(promoter),
                       "valid_pairs": int(valid.sum()), "pando_nonzero_pairs": sum(value>0 for value in pando_max.values()),
                       "figr_dorc_targets": len({target for _,target in figr_score}),
                       "figr_nonzero_pairs": sum(value>0 for value in figr_score.values())}
            context["celloracle_nonzero_pairs"] = sum(value>0 for value in oracle_score.values())
            for method, column in (("AbductGRN","abductgrn_score"), ("GENIE3","genie3_score"),
                                   ("GRNBoost2","grnboost2_score"), ("Pando_max","pando_max_abs_coef"),
                                   ("Pando_sum","pando_sum_abs_coef"), ("FigR","figr_abs_score"),
                                   ("CellOracle","celloracle_abs_coef")):
                score = np.array([row[column] for row in relevant], dtype=float)
                rank = np.argsort(-score[valid], kind="stable")
                rho = spearmanr(score[valid], target[valid]).statistic
                context[method] = {"score_endpoint_spearman": float(rho) if np.isfinite(rho) else None,
                                   "top20_mean_abs_rho": float(target[valid][rank[:20]].mean())}
            summary["contexts"][group] = context
            print(group, json.dumps(context), flush=True)
    with (OUT / "heldout_promoter_benchmark_pairs.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(output_rows[0]))
        writer.writeheader()
        writer.writerows(output_rows)
    (OUT / "heldout_promoter_benchmark_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
