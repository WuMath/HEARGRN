"""Summarize follow-up experiments without treating partial references as full truth."""

import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import t as student_t


ROOT = Path("result")


def mean_sd(values):
    values = np.asarray(values, dtype=float)
    return {"mean": float(values.mean()), "sd": float(values.std(ddof=1)),
            "n": len(values), "min": float(values.min()), "max": float(values.max())}


def paired_difference(values):
    data = np.asarray(values, dtype=float)
    result = mean_sd(data)
    half = student_t.ppf(.975, len(data) - 1) * data.std(ddof=1) / np.sqrt(len(data))
    result["mean_95pct_t_interval"] = [float(data.mean() - half), float(data.mean() + half)]
    return result


def summarize_simulation():
    records = json.loads((ROOT / "followup_gsd_hsc/summaries.json").read_text())
    result = {}
    for family in ("GSD", "HSC"):
        subset = [r for r in records if r["dataset"].startswith(family + "-")]
        result[family] = {
            "abductgrn_AP": mean_sd([r["average_precision"] for r in subset]),
            "static_AP": mean_sd([r["static_all_screened_evidence"]["average_precision"] for r in subset]),
            "paired_AP_difference": mean_sd([r["average_precision"] -
                                              r["static_all_screened_evidence"]["average_precision"]
                                              for r in subset]),
            "active_to_static_evidence_CPU_ratio": mean_sd([
                r["static_all_screened_evidence"]["active_cpu_ratio"] for r in subset]),
            "active_to_static_fit_ratio": mean_sd([
                r["measured_active_evidence"]["fit_count"] /
                r["static_all_screened_evidence"]["fit_count"] for r in subset]),
            "candidate_recall": mean_sd([r["candidate_recall"] for r in subset]),
            "predictive_BY_discoveries": mean_sd([
                r["predictive_calibration"]["by_discoveries"] for r in subset]),
        }
        if "active_total_cpu_ratio" in subset[0]["static_all_screened_evidence"]:
            result[family]["active_to_static_total_CPU_ratio"] = mean_sd([
                r["static_all_screened_evidence"]["active_total_cpu_ratio"] for r in subset])
        for method in ("genie3", "grnboost2"):
            values = []
            paired = []
            for r in subset:
                path = (ROOT / "followup_tree_baselines" /
                        f"Curated_{family}_{r['dataset']}" / "summary.json")
                if path.exists():
                    item = json.loads(path.read_text())
                    if method in item:
                        values.append(item[method]["average_precision"])
                        paired.append(r["average_precision"] - item[method]["average_precision"])
            if values:
                result[family][f"{method}_AP"] = mean_sd(values)
                result[family][f"paired_AP_minus_{method}"] = paired_difference(paired)
    for family, source in (("mCAD", "followup_mcad_vsc"),
                           ("VSC", "followup_mcad_vsc"),
                           ("dyn-BF", "followup_synthetic"),
                           ("dyn-TF", "followup_synthetic")):
        extra = json.loads((ROOT / source / "summaries.json").read_text())
        subset = [r for r in extra if r["dataset"].startswith(family + "-")]
        result[family] = {
            "abductgrn_AP": mean_sd([r["average_precision"] for r in subset]),
            "static_AP": mean_sd([r["static_all_screened_evidence"]["average_precision"] for r in subset]),
            "candidate_recall": mean_sd([r["candidate_recall"] for r in subset]),
            "prevalence": mean_sd([r["prevalence"] for r in subset]),
            "tf_policy": subset[0]["tf_policy"],
        }
    return result


def main():
    simulation = summarize_simulation()
    real = json.loads((ROOT / "followup_real_beeline/batch_summary.json").read_text())
    real_cases = []
    for row in real:
        chip = row["chip_evaluation"]
        methods = chip.get("methods", {})
        model = methods.get("abductgrn", {}).get("topk", [])
        baseline = methods.get("absolute_spearman_all_cells_difficulty_comparator", {}).get("topk", [])
        real_cases.append({"case": row["case"],
                           "known_reference_pairs": chip.get("known_reference_pairs", 0),
                           "top20_known_hits_model": model[1]["known_hits_tie_expected"] if len(model) > 1 else None,
                           "top20_known_hits_spearman": baseline[1]["known_hits_tie_expected"] if len(baseline) > 1 else None,
                           "reference_mismatch_note": row["reference_mismatch_note"]})
    perturb = json.loads((ROOT / "followup_dixit/perturb_evaluation.json").read_text())
    bmmc = json.loads((ROOT / "followup_bmmc/crossmodal_evaluation.json").read_text())
    null = json.loads((ROOT / "followup/null_audit.json").read_text())
    coverage = json.loads((ROOT / "followup_real_beeline/coverage_audit.json").read_text())
    version = json.loads((ROOT / "beeline_version_audit.json").read_text())
    report = {"simulation": simulation, "real_chip": real_cases,
              "dixit_perturbation": perturb, "bmmc_crossmodal": bmmc,
              "predictive_null_audit": null, "real_reference_coverage": coverage,
              "beeline_version_audit": {k: version[k] for k in
                                        ("compared", "matching_expressions", "truth_compared", "matching_truth")},
              "limits": ["BY applies to a fixed predictive-loss family under approximately valid independent-unit p-values, not to GRN truth",
                         "single-cell dependence and guide dependence remain unresolved",
                         "ChIP reference is partial and some selected spaces have zero known positives",
                         "two held-out BMMC donors do not establish cross-donor generalization",
                         "CPU ratios are measured and include numerical fit time; machine scheduling may affect them"]}
    path = ROOT / "followup_summary.json"
    path.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps({"simulation": simulation, "real_chip": real_cases}, ensure_ascii=False))


if __name__ == "__main__":
    main()
