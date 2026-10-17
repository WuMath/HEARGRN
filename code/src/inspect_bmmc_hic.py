"""Inspect public Javierre 2016 pCHi-C coverage of the fixed BMMC panel."""

from heargrn.paths import data_path, cellline_path
import csv
import gzip
from collections import Counter
from pathlib import Path

from run_bmmc_differential_case import TARGETS

SOURCE = data_path('PCHiC_peak_matrix_cutoff5.txt.gz')
OUT = Path("result/bmmc_differential_case/hic_panel_interactions.tsv")
MATCH = {"CD4+ T activated": "aCD4", "CD4+ T naive": "nCD4",
         "CD14+ Mono": "Mon", "Naive CD20+ B": "nB"}

def main():
    OUT.parent.mkdir(parents=True, exist_ok=True)
    counts = Counter()
    with gzip.open(SOURCE, "rt", newline="") as inp, OUT.open("w", newline="") as out:
        reader = csv.DictReader(inp, delimiter="\t")
        fields = ["cell_type", "hic_type", "target", "baitChr", "baitStart", "baitEnd",
                  "baitID", "oeChr", "oeStart", "oeEnd", "oeID", "oeName", "dist", "hic_score"]
        writer = csv.DictWriter(out, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        for row in reader:
            targets = set(row["baitName"].split(";")) & set(TARGETS)
            if not targets or row["oeName"] != "." or row["dist"] == "NA" or abs(float(row["dist"])) < 10000:
                continue
            for context, hic_type in MATCH.items():
                score = float(row[hic_type])
                if score < 5:
                    continue
                for target in targets:
                    writer.writerow({"cell_type": context, "hic_type": hic_type, "target": target,
                                     **{k: row[k] for k in ("baitChr", "baitStart", "baitEnd", "baitID",
                                                                  "oeChr", "oeStart", "oeEnd", "oeID", "oeName", "dist")},
                                     "hic_score": score})
                    counts[(context, target)] += 1
    print("rows", sum(counts.values()))
    for context in MATCH:
        print(context, sum(counts[(context, t)] for t in TARGETS),
              "targets", sum(counts[(context, t)] > 0 for t in TARGETS),
              "by target", {t: counts[(context, t)] for t in TARGETS if counts[(context, t)]})

if __name__ == "__main__":
    main()
