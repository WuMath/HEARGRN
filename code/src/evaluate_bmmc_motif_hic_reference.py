"""Benchmark fixed BMMC TF-target scores against positive-unlabeled structural references.

Absent motif/contact support is an unlabelled pair, not a verified negative.
F1, precision, recall, and AUROC below measure agreement with an operational
reference on the covered panel only; AP and precision@K should be compared
with the reference prevalence.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

ROOT = Path("result/bmmc_differential_case")
CELL_TYPES = ("CD4+ T activated", "CD4+ T naive", "CD14+ Mono", "Naive CD20+ B")
METHODS = {"AbductGRN": "abductgrn_score", "GENIE3": "genie3_score",
           "GRNBoost2": "grnboost2_score", "Pando": "pando_max_abs_coef",
           "FigR": "figr_abs_score", "CellOracle": "celloracle_abs_coef"}

def expected_topk(y, scores, fraction=.2):
    """Expected TP under uniform random tie resolution at the rank boundary."""
    k = max(1, int(np.ceil(len(y) * fraction)))
    used = 0
    tp = 0.0
    for value in np.unique(scores)[::-1]:
        block = scores == value
        n = int(block.sum())
        take = min(k-used, n)
        tp += take * float(y[block].mean())
        used += take
        if used == k:
            break
    precision = tp/k
    recall = tp/int(y.sum())
    f1 = 2*tp/(k+int(y.sum()))
    return k, precision, recall, f1

def labels_from_intervals(contacts, motif_hits, id_col, active=None):
    merged = contacts.merge(motif_hits[[id_col,"tf"]], on=id_col, how="inner")
    if active is not None:
        merged = merged.merge(active[["baitID","oeID","nCD4","Mon"]],
                              on=["baitID","oeID"], how="inner")
        merged = merged[((merged.cell_type == "CD4+ T naive") & merged.nCD4) |
                        ((merged.cell_type == "CD14+ Mono") & merged.Mon)]
    result = merged.groupby(["cell_type","tf","target"], as_index=False).agg(
        support_count=(id_col,"nunique"), max_hic_score=("hic_score","max"))
    return result

def main():
    scores = pd.read_csv(ROOT / "heldout_promoter_benchmark_pairs.csv")
    contact = pd.read_csv(ROOT / "hic_panel_interactions_lifted.tsv", sep="\t")
    peak = pd.read_csv(ROOT / "hic_heldout_peak_contacts.tsv", sep="\t")
    activity = pd.read_csv(ROOT / "hic_pir_activity.tsv", sep="\t")
    motif_tfs = set(pd.read_csv(ROOT / "hocomoco12_panel_motifs.tsv", sep="\t").tf)
    # A target must have at least one external significant promoter contact.
    # All nine motif-covered TFs are then retained, including unlabelled pairs.
    space = scores[scores.regulator.isin(motif_tfs)].copy()
    assert not space.duplicated(["cell_type","regulator","target"]).any()
    all_rows = []
    all_support_rows = []
    metrics = []
    for p_label in ("p1e4","p1e5"):
        for kind, intervals, id_col, hit_file in (
            ("contact_motif",contact,"fragment_id",f"hic_fragment_motif_hits_{p_label}.tsv"),
            ("contact_ATAC_motif",peak,"peak_id",f"hic_heldout_peak_motif_hits_{p_label}.tsv"),
            ("active_contact_ATAC_motif",peak,"peak_id",f"hic_heldout_peak_motif_hits_{p_label}.tsv")):
            hits = pd.read_csv(ROOT / hit_file, sep="\t")
            active = activity if kind.startswith("active_") else None
            eligible_intervals = intervals
            if active is not None:
                eligible_intervals = intervals.merge(active[["baitID","oeID","nCD4","Mon"]],
                                                    on=["baitID","oeID"], how="inner")
                eligible_intervals = eligible_intervals[
                    ((eligible_intervals.cell_type == "CD4+ T naive") & eligible_intervals.nCD4) |
                    ((eligible_intervals.cell_type == "CD14+ Mono") & eligible_intervals.Mon)]
            covered_targets = set(map(tuple, eligible_intervals[["cell_type","target"]]
                                             .drop_duplicates().itertuples(index=False,name=None)))
            candidate = space[[tuple(x) in covered_targets for x in
                               space[["cell_type","target"]].itertuples(index=False,name=None)]]
            labels = labels_from_intervals(intervals,hits,id_col,active=active)
            reference = f"{kind}_{p_label}"
            supporting = intervals.merge(hits[[id_col,"tf","motif_id"]], on=id_col, how="inner")
            if active is not None:
                supporting = supporting.merge(active[["baitID","oeID","nCD4","Mon"]],
                                              on=["baitID","oeID"], how="inner")
                supporting = supporting[((supporting.cell_type == "CD4+ T naive") & supporting.nCD4) |
                                        ((supporting.cell_type == "CD14+ Mono") & supporting.Mon)]
            supporting["reference"] = reference
            all_support_rows.append(supporting)
            panel = candidate.merge(labels, left_on=["cell_type","regulator","target"],
                                right_on=["cell_type","tf","target"], how="left")
            panel["reference_positive"] = panel.support_count.notna().astype(int)
            panel["support_count"] = panel.support_count.fillna(0).astype(int)
            panel["reference"] = reference
            all_rows.append(panel.drop(columns=["tf"]))
            contexts = ("CD4+ T naive","CD14+ Mono") if active is not None else CELL_TYPES
            for context in contexts:
                subset = panel[panel.cell_type == context]
                y = subset.reference_positive.to_numpy(dtype=int)
                if y.min() == y.max():
                    continue
                for method, column in METHODS.items():
                    score = subset[column].to_numpy(dtype=float)
                    k, prec, rec, f1 = expected_topk(y,score)
                    metrics.append({"reference":reference,"cell_type":context,"method":method,
                                    "n_pairs":len(y),"positives":int(y.sum()),
                                    "prevalence":float(y.mean()),"nonzero_predictions":int((score>0).sum()),
                                    "ap":float(average_precision_score(y,score)),
                                    "auroc":float(roc_auc_score(y,score)),
                                    "top_k":k,"precision_at_k":prec,"recall_at_k":rec,"f1_at_k":f1,
                                    "precision_enrichment":prec/float(y.mean())})
    pd.concat(all_rows,ignore_index=True).to_csv(ROOT / "motif_hic_reference_pairs.csv",index=False)
    pd.concat(all_support_rows,ignore_index=True).to_csv(ROOT / "motif_hic_supporting_intervals.csv",index=False)
    pd.DataFrame(metrics).to_csv(ROOT / "motif_hic_reference_metrics.csv",index=False)
    summary = {"reference": "Javierre 2016 primary-blood pCHi-C CHiCAGO>=5, promoter-other pairs >=10kb, GRCh37->GRCh38 liftOver; HOCOMOCO12 first CORE motif per TF (9/12 TFs).",
               "thresholds": "Motif p<=1e-4 and stricter p<=1e-5 are both reported as exploratory sensitivity; BMMC ATAC peaks must be accessible in >=2 cells in each held-out donor.",
               "warning": "All structural references are positive-unlabeled and may share motif/ATAC information with Pando, FigR, or CellOracle; F1/precision/recall are operational reference agreement, not causal GRN accuracy.",
               "input_tfs":sorted(motif_tfs),"excluded_no_hocomoco_motif":sorted(set(scores.regulator)-motif_tfs),
               "metrics_file":"motif_hic_reference_metrics.csv","pairs_file":"motif_hic_reference_pairs.csv",
               "support_file":"motif_hic_supporting_intervals.csv"}
    (ROOT / "motif_hic_reference_manifest.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    result = pd.DataFrame(metrics)
    print(result[(result.reference=="contact_ATAC_motif_p1e4")][["cell_type","method","n_pairs","positives","ap","precision_at_k","recall_at_k","f1_at_k"]].to_string(index=False))
    print("saved",len(result),"metric rows")

if __name__ == "__main__":
    main()
