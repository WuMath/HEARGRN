"""Set a tractable benchmark panel from fitting-donor features only.

Per context: 20 highest-detection motif TFs and 100 strongest DE targets.
The structural reference is joined only after the panel is written.
"""

import json
from pathlib import Path

import pandas as pd

ROOT = Path("result/bmmc_data_driven_panel")
CONTEXTS = ("CD4+ T activated", "CD4+ T naive", "CD14+ Mono", "Naive CD20+ B")


def main():
    tf = pd.read_csv(ROOT / "tf_selection.csv")
    de = pd.read_csv(ROOT / "de_targets.csv")
    # Equal lineage quotas prevent the abundant monocyte markers from filling
    # the entire common target panel.
    common_targets = []
    for context in CONTEXTS:
        ranked = (de[de.cell_type == context]
                  .sort_values(["median_log2_cpm_difference", "q_value", "target"],
                               ascending=[False, True, True]).target.tolist())
        common_targets.extend(ranked[:25])
    common_targets = list(dict.fromkeys(common_targets))
    if len(common_targets) < 100:
        fallback = (de.sort_values(["median_log2_cpm_difference", "q_value", "target"],
                                   ascending=[False, True, True]).target.tolist())
        common_targets = list(dict.fromkeys(common_targets + fallback))[:100]
    rows = []
    selections = {}
    for context in CONTEXTS:
        tfs = (tf[(tf.cell_type == context) & tf.selected]
               .sort_values(["mean_detection_fraction", "tf"], ascending=[False, True])
               .head(20).tf.tolist())
        targets = common_targets
        if len(tfs) != 20 or len(targets) != 100:
            raise ValueError(f"Insufficient TFs or DE targets for {context}")
        selections[context] = {"tfs": tfs, "targets": targets}
        for tf_name in tfs:
            for target in targets:
                if tf_name != target:
                    rows.append({"cell_type": context, "regulator": tf_name, "target": target})
    panel = pd.DataFrame(rows)
    panel.to_csv(ROOT / "benchmark_panel_pairs.csv", index=False)
    (ROOT / "benchmark_panel.json").write_text(
        json.dumps({"selection": selections, "rule": "top 20 motif-expressed TFs per context by fitting-donor mean detection; common 100 DE targets from up to 25 highest-effect targets per context, filling any overlap shortfall from the pooled highest-effect DE list; no structural labels or method scores read",
                    "pairs": len(panel)}, indent=2), encoding="utf-8")
    print({c: len(panel[panel.cell_type == c]) for c in CONTEXTS})


if __name__ == "__main__":
    main()
