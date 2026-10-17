"""Convert official SERGIO 100-gene DS1 simulated RNA and generating GRN.

The regulator catalog is the set of regulator IDs in the generating network.
This reveals regulator identities (as is usual with a supplied TF list), not
the individual target edges; it is supplied to all compared methods equally.
"""

from heargrn.paths import data_path, cellline_path

import csv
from pathlib import Path

import pandas as pd


SOURCE = data_path('sergio_100g_ds1')
OUT = Path("result/sergio_100g_truth")
REPEATS = range(3)


def main():
    truth = pd.read_csv(SOURCE / "gt_GRN.csv", header=None, names=["Gene1", "Gene2"])
    tf_names = {f"G{int(value)}" for value in truth.Gene1}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "regulators.txt").write_text("\n".join(sorted(tf_names)) + "\n", encoding="utf-8")
    for repeat in REPEATS:
        folder = OUT / f"SERGIO-100G-{repeat}"
        folder.mkdir(exist_ok=True)
        expression = pd.read_csv(SOURCE / f"simulated_noNoise_{repeat}.csv", index_col=0)
        assert expression.shape == (100, 2700)
        expression.index = [f"G{int(i)}" for i in expression.index]
        expression.columns = [f"C{i}" for i in range(expression.shape[1])]
        expression.to_csv(folder / "ExpressionData.csv", index_label="Gene")
        with (folder / "refNetwork.csv").open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(["Gene1", "Gene2"])
            for row in truth.itertuples(index=False):
                writer.writerow([f"G{int(row.Gene1)}", f"G{int(row.Gene2)}"])
        print(folder, flush=True)


if __name__ == "__main__":
    main()
