"""Export the first HOCOMOCO12 CORE matrix for each selected BMMC TF."""

from heargrn.paths import data_path, cellline_path
import csv
import re
from pathlib import Path

ROOT = Path("result/bmmc_data_driven_panel")
SOURCE = data_path('H12CORE_meme_format.meme')


def main():
    with (ROOT / "selected_tfs.csv").open(newline="", encoding="utf-8") as stream:
        wanted = {row["TF"] for row in csv.DictReader(stream)}
    output = ROOT / "hocomoco12_selected_motifs.tsv"
    found = set()
    name = None
    active = False
    position = 0
    with SOURCE.open(encoding="utf-8") as stream, output.open("w", newline="", encoding="utf-8") as dest:
        writer = csv.writer(dest, delimiter="\t")
        writer.writerow(["tf", "motif_id", "position", "A", "C", "G", "T"])
        for line in stream:
            stripped = line.strip()
            if stripped.startswith("MOTIF "):
                name = stripped.split()[1]
                tf = name.split(".")[0]
                active = tf in wanted and ".H12CORE.0." in name
                position = 0
            elif stripped.startswith("letter-probability matrix:"):
                position = 0
            elif active and re.match(r"^[0-9]", stripped):
                values = [float(x) for x in stripped.split()]
                if len(values) == 4:
                    position += 1
                    writer.writerow([tf, name, position, *values])
                    found.add(tf)
    if found != wanted:
        raise ValueError(f"Missing matrices: {sorted(wanted - found)}")
    print(f"Wrote {len(found)} TF matrices to {output}")


if __name__ == "__main__":
    main()
