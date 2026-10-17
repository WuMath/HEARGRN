"""Lift independent Javierre pCHi-C PIRs and select HOCOMOCO motifs.

This prepares a structural reference, not experimentally verified TF->gene truth.
"""

from heargrn.paths import data_path, cellline_path
import csv
import json
import re
from collections import Counter
from pathlib import Path

from pyliftover import LiftOver

ROOT = Path("result/bmmc_differential_case")
DATA = data_path('')
TFS = ("BACH2", "BCL11B", "JUN", "FOS", "IKZF1", "RUNX1", "LEF1",
       "MEF2C", "EBF1", "PAX5", "SPI1", "CEBPA")

def motif_matrices():
    wanted = set(TFS)
    result = {}
    name = None
    matrix = []
    in_matrix = False
    def flush():
        if name is not None and matrix:
            tf = name.split(".")[0]
            # Use only the first HOCOMOCO CORE motif per TF, fixed before evaluation.
            if tf in wanted and ".H12CORE.0." in name:
                result[tf] = (name, matrix)
    for line in (DATA / "H12CORE_meme_format.meme").open(encoding="utf-8"):
        s = line.strip()
        if s.startswith("MOTIF "):
            flush()
            name = s.split()[1]
            matrix = []
            in_matrix = False
        elif s.startswith("letter-probability matrix:"):
            in_matrix = True
        elif in_matrix and re.match(r"^[0-9]", s):
            vals = [float(x) for x in s.split()]
            if len(vals) == 4:
                matrix.append(vals)
        elif in_matrix and not s:
            in_matrix = False
    flush()
    return result

def convert_interval(lo, chrom, start, end):
    # Source is GRCh37 1-based closed. pyliftover uses 0-based positions.
    first = lo.convert_coordinate("chr" + chrom, start - 1)
    last = lo.convert_coordinate("chr" + chrom, end - 1)
    if len(first) != 1 or len(last) != 1:
        return None
    a, b = first[0], last[0]
    if a[0] != b[0] or a[2] != b[2] or a[3] != b[3]:
        return None
    x, y = sorted((int(a[1]) + 1, int(b[1]) + 1))
    if y - x + 1 != end - start + 1:
        return None
    return a[0], x, y

def main():
    ROOT.mkdir(parents=True, exist_ok=True)
    motifs = motif_matrices()
    motif_file = ROOT / "hocomoco12_panel_motifs.tsv"
    with motif_file.open("w", newline="", encoding="utf-8") as stream:
        out = csv.writer(stream, delimiter="\t")
        out.writerow(["tf", "motif_id", "position", "A", "C", "G", "T"])
        for tf, (name, matrix) in motifs.items():
            for j, row in enumerate(matrix, 1):
                out.writerow([tf, name, j, *row])
    lo = LiftOver(str(DATA / "hg19ToHg38.over.chain.gz"))
    source = ROOT / "hic_panel_interactions.tsv"
    contacts = ROOT / "hic_panel_interactions_lifted.tsv"
    fragments = {}
    seen = set()
    counts = Counter()
    with source.open(newline="") as inp, contacts.open("w", newline="", encoding="utf-8") as output:
        reader = csv.DictReader(inp, delimiter="\t")
        fields = list(reader.fieldnames) + ["hg38_chr", "hg38_start", "hg38_end", "fragment_id"]
        writer = csv.DictWriter(output, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        for row in reader:
            frag_key = (row["oeChr"], int(row["oeStart"]), int(row["oeEnd"]))
            if frag_key not in fragments:
                fragments[frag_key] = convert_interval(lo, *frag_key)
            mapped = fragments[frag_key]
            if mapped is None:
                counts["failed_liftover"] += 1
                continue
            chrom, start, end = mapped
            fid = f"{chrom}:{start}-{end}"
            row.update(hg38_chr=chrom, hg38_start=start, hg38_end=end, fragment_id=fid)
            key = (row["cell_type"], row["target"], row["baitID"], row["oeID"])
            if key in seen:
                continue
            seen.add(key)
            writer.writerow(row)
            counts["lifted_contacts"] += 1
    lifted = sorted({v for v in fragments.values() if v is not None})
    with (ROOT / "hic_unique_fragments_hg38.tsv").open("w", newline="", encoding="utf-8") as output:
        out = csv.writer(output, delimiter="\t")
        out.writerow(["fragment_id", "chr", "start", "end"])
        for chrom, start, end in lifted:
            out.writerow([f"{chrom}:{start}-{end}", chrom, start, end])
    print(json.dumps({"motif_tfs": list(motifs), "missing_tfs": sorted(set(TFS)-set(motifs)),
                      "unique_fragments": len(lifted), **counts}, indent=2))

if __name__ == "__main__":
    main()
