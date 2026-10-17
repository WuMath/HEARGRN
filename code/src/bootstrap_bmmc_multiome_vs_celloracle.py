"""Target-gene cluster bootstrap for the held-out structural-reference score gap."""

from __future__ import annotations

import numpy as np
import pandas as pd

from evaluate_abduct_full_variant import REF, ROOT


OUT = ROOT / "abduct_score_tuning" / "abductgrn_multiome_rescue_m1_a05_b01" / "target_bootstrap_vs_celloracle.csv"
CONTEXTS = ("CD14+ Mono", "CD4+ T activated", "CD4+ T naive", "Naive CD20+ B")


def tie_aware_f1(labels: np.ndarray, scores: np.ndarray) -> float:
    n = len(labels)
    k = max(1, int(np.ceil(.2 * n)))
    cutoff = np.partition(scores, n - k)[n - k]
    above = scores > cutoff
    tied = scores == cutoff
    tp = labels[above].sum() + (k - above.sum()) * labels[tied].mean()
    return float(2 * tp / (k + labels.sum()))


def main() -> None:
    reference = pd.read_csv(REF, sep="\t")
    stored = pd.read_csv(ROOT / "full_scored_pairs.csv")
    rng = np.random.default_rng(20261007)
    output = []
    for context in CONTEXTS:
        group = reference[reference.cell_type.eq(context)].copy()
        oracle = stored[stored.cell_type.eq(context) & stored.method.eq("CellOracle")]
        folder = ROOT / context.replace(" ", "_").replace("+", "plus")
        ours = pd.read_csv(folder / "abductgrn_multiome_rescue_m1_a05_b01" /
                           "predicted_edges.csv", usecols=["regulator", "target", "score"])
        group = group.merge(oracle[["regulator", "target", "score"]],
                            on=["regulator", "target"], how="left", validate="one_to_one")
        group = group.rename(columns={"score": "celloracle_score"})
        group = group.merge(ours, on=["regulator", "target"],
                            how="left", validate="one_to_one")
        y = group.reference_status.eq("structural_positive").to_numpy(dtype=int)
        a = group.score.fillna(0).to_numpy(dtype=float)
        b = group.celloracle_score.fillna(0).to_numpy(dtype=float)
        targets = group.target.to_numpy()
        unique = np.unique(targets)
        index = {t: np.flatnonzero(targets == t) for t in unique}
        differences = []
        for _ in range(400):
            sampled = rng.choice(unique, size=len(unique), replace=True)
            take = np.concatenate([index[t] for t in sampled])
            differences.append(tie_aware_f1(y[take], a[take]) -
                               tie_aware_f1(y[take], b[take]))
        diffs = np.asarray(differences)
        output.append({"cell_type": context,
                       "observed_f1_lift": tie_aware_f1(y, a) - tie_aware_f1(y, b),
                       "bootstrap_q025": np.quantile(diffs, .025),
                       "bootstrap_median": np.median(diffs),
                       "bootstrap_q975": np.quantile(diffs, .975),
                       "fraction_positive": np.mean(diffs > 0),
                       "bootstrap_units": len(unique),
                       "replicates": len(diffs)})
        print(context, "done", flush=True)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(output).to_csv(OUT, index=False)
    print(pd.DataFrame(output).to_string(index=False))


if __name__ == "__main__":
    main()
