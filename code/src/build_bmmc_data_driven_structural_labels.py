"""Join TF motifs to accessible distal pCHi-C peaks for a PU edge reference.

Positive means structural support; all other covered pairs remain unlabelled.
This is not a complete causal TF-gene truth set.
"""

import csv
import json
from collections import defaultdict
from pathlib import Path

ROOT = Path("result/bmmc_data_driven_panel")
CONTEXTS = ("CD4+ T activated", "CD4+ T naive", "CD14+ Mono", "Naive CD20+ B")


def read(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream, delimiter="\t" if path.suffix == ".tsv" else ","))


def main():
    tf_rows = read(ROOT / "tf_selection.csv")
    tfs = {c: sorted({r["tf"] for r in tf_rows if r["cell_type"] == c and r["selected"] == "True"})
           for c in CONTEXTS}
    contacts = read(ROOT / "hic_heldout_peak_contacts.tsv")
    hits = read(ROOT / "hic_heldout_peak_motif_hits_p1e5.tsv")
    tf_by_peak = defaultdict(set)
    for row in hits:
        tf_by_peak[row["peak_id"]].add(row["tf"])
    targets = defaultdict(set)
    positive_peaks = defaultdict(set)
    eligible_tf = {c: set(tfs[c]) for c in CONTEXTS}
    for row in contacts:
        context, target = row["cell_type"], row["target"]
        targets[context].add(target)
        for tf in tf_by_peak.get(row["peak_id"], set()) & eligible_tf[context]:
            if tf != target:
                positive_peaks[(context, tf, target)].add(row["peak_id"])
    out = ROOT / "structural_reference_pairs.tsv"
    counts = {}
    with out.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["cell_type", "regulator", "target", "reference_status", "supporting_peaks"])
        for context in CONTEXTS:
            n, positives = 0, 0
            for tf in tfs[context]:
                for target in sorted(targets[context]):
                    if tf == target:
                        continue
                    support = len(positive_peaks.get((context, tf, target), ()))
                    writer.writerow([context, tf, target,
                                     "structural_positive" if support else "unlabelled", support])
                    n += 1
                    positives += bool(support)
            counts[context] = {"eligible_tfs": len(tfs[context]), "covered_targets": len(targets[context]),
                               "covered_pairs": n, "structural_positives": positives}
    summary = {"reference": "Javierre matched pCHi-C CHiCAGO>=5, >=10kb distal, lifted hg19 to hg38; heldout donor ATAC peak >=2 cells per donor; HOCOMOCO12 CORE motif p<=1e-5",
               "counts": counts,
               "warning": "Positive-unlabelled structural support, not verified negatives or causal TF-gene truth. HOCOMOCO motif availability also determined TF selection; motif-informed baseline comparisons are not independent."}
    (ROOT / "structural_reference_manifest.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
