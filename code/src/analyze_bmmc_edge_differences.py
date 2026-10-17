"""Check whether score-specific edges are also RNA-association-specific in held-out donors."""

import csv
from collections import defaultdict
from pathlib import Path

import numpy as np


ROOT = Path("result/bmmc_differential_case")


def read(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def main():
    all_rows = read(ROOT / "differential_edges.csv")
    selected = read(ROOT / "exploratory_specific_edges.csv")
    grouped = defaultdict(list)
    for row in all_rows:
        grouped[row["regulator"], row["target"]].append(row)
    result = []
    for row in selected:
        contrasts = []
        for field in ("heldout_donor1_rho", "heldout_donor2_rho"):
            mine = float(row[field])
            other = [abs(float(r[field])) for r in grouped[row["regulator"], row["target"]]
                     if r["cell_type"] != row["cell_type"] and np.isfinite(float(r[field]))]
            contrasts.append(abs(mine)-max(other) if np.isfinite(mine) and other else np.nan)
        result.append({"cell_type":row["cell_type"], "regulator":row["regulator"],
                       "target":row["target"], "score":row["score"],
                       "donor_18303_abs_rho_margin":contrasts[0],
                       "donor_19593_abs_rho_margin":contrasts[1],
                       "both_donors_largest_abs_rho":int(np.isfinite(contrasts).all() and min(contrasts)>0)})
    with (ROOT / "heldout_context_contrasts.csv").open("w",newline="",encoding="utf-8") as stream:
        writer = csv.DictWriter(stream,fieldnames=list(result[0]))
        writer.writeheader()
        writer.writerows(result)
    print("Both donors strongest absolute association:")
    for row in result:
        if row["both_donors_largest_abs_rho"]:
            print(row)


if __name__ == "__main__":
    main()
