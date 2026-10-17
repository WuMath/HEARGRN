"""Record TF RNA detection in the two BMMC evaluation donors."""
import csv
from pathlib import Path

import h5py
import numpy as np

from prepare_bmmc_case import decode, selected_rows
from run_bmmc_differential_case import CELL_TYPES, OUT, SOURCE, TFS

def main():
    with h5py.File(SOURCE) as h:
        obs = decode(h["obs"]["_index"][:])
        lookup = {v:i for i,v in enumerate(obs)}
        features = decode(h["var"]["_index"][:])
        gex = np.flatnonzero(h["var"]["feature_types"][:] == 1)
        index = {features[j]:int(j) for j in gex}
        rows = []
        for context in CELL_TYPES:
            folder = OUT / context.replace(" ","_").replace("+","plus")
            with (folder / "heldout_cells.tsv").open(newline="") as stream:
                cells = list(csv.DictReader(stream, delimiter="\t"))
            for donor in sorted({x["donor"] for x in cells}):
                selected = [x for x in cells if x["donor"] == donor]
                indices = np.array([lookup[x["cell_id"]] for x in selected], dtype=int)
                raw = selected_rows(h["layers"]["counts"],indices)
                for tf in TFS:
                    count = np.asarray(raw[:,index[tf]].todense()).ravel()
                    rows.append({"cell_type":context,"donor":donor,"tf":tf,
                                 "n_cells":len(selected),"detected_cells":int((count>0).sum()),
                                 "detection_fraction":float((count>0).mean())})
    with (OUT / "heldout_tf_detection.csv").open("w",newline="",encoding="utf-8") as stream:
        writer = csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    for context in CELL_TYPES:
        print(context, [(tf,round(min(x["detection_fraction"] for x in rows if x["cell_type"]==context and x["tf"]==tf),3)) for tf in TFS])

if __name__ == "__main__":
    main()
