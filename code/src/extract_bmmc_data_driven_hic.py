"""Extract cell-type-matched distal pCHi-C contacts for selected BMMC targets.

This stage does not label TF-target edges: contact is a target-side coverage
condition. A TF motif/ChIP peak must separately overlap the contacted region.
"""

from heargrn.paths import data_path, cellline_path

import csv
import gzip
import json
from collections import Counter
from pathlib import Path


SOURCE = data_path('PCHiC_peak_matrix_cutoff5.txt.gz')
ROOT = Path("result/bmmc_data_driven_panel")
CONTEXTS = {"CD4+ T activated": "aCD4", "CD4+ T naive": "nCD4",
            "CD14+ Mono": "Mon", "Naive CD20+ B": "nB"}


def main():
    targets = set()
    with (ROOT / "selected_targets.csv").open(newline="", encoding="utf-8") as stream:
        targets = {row["target"] for row in csv.DictReader(stream)}
    out = ROOT / "hic_target_contacts_hg19.tsv"
    counts = Counter()
    covered = {context: set() for context in CONTEXTS}
    fields = ("cell_type", "hic_type", "target", "baitChr", "baitStart", "baitEnd",
              "baitID", "oeChr", "oeStart", "oeEnd", "oeID", "dist", "hic_score")
    with gzip.open(SOURCE, "rt", newline="") as inp, out.open("w", newline="", encoding="utf-8") as output:
        reader = csv.DictReader(inp, delimiter="\t")
        writer = csv.DictWriter(output, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for row in reader:
            hit_targets = set(row["baitName"].split(";")) & targets
            if not hit_targets or row["oeName"] != "." or row["dist"] == "NA":
                continue
            if abs(float(row["dist"])) < 10000:
                continue
            for context, hic_type in CONTEXTS.items():
                score = float(row[hic_type])
                if score < 5:
                    continue
                for target in sorted(hit_targets):
                    writer.writerow({"cell_type": context, "hic_type": hic_type, "target": target,
                                     "hic_score": score,
                                     **{k: row[k] for k in ("baitChr", "baitStart", "baitEnd", "baitID",
                                                               "oeChr", "oeStart", "oeEnd", "oeID", "dist")}})
                    counts[context] += 1
                    covered[context].add(target)
    summary = {"source": str(SOURCE), "selected_targets": len(targets),
               "criteria": "Javierre pCHi-C cell-type mapping; CHiCAGO>=5; non-promoter other end; |distance|>=10kb",
               "counts": {context: {"contacts": counts[context],
                                    "covered_targets": len(covered[context])}
                          for context in CONTEXTS},
               "note": "Target contact coverage only; no TF binding or edge labels yet."}
    (ROOT / "hic_contact_manifest.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
