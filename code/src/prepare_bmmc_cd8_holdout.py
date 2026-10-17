"""Create a new CD8 T BMMC context, reserved from prior parameter development."""
import csv
import json
from pathlib import Path

import h5py
import numpy as np

from prepare_bmmc_case import decode, selected_rows
from run_bmmc_differential_case import SOURCE, TFS, TARGETS, write_expression

OUT = Path("result/bmmc_cd8_holdout")
CONTEXT = "CD8+ T"
SEED = 20261007
HELDOUT_DONORS = {18303, 19593}
N_PER_DONOR = 80

def main():
    genes = TFS + TARGETS
    rng = np.random.default_rng(SEED)
    with h5py.File(SOURCE) as h:
        obs = h["obs"]
        labels = decode(obs["__categories"]["cell_type"][:])
        types = obs["cell_type"][:]
        donor = obs["DonorID"][:]
        cells = decode(obs["_index"][:])
        pool = np.flatnonzero(types == labels.index(CONTEXT))
        train, test = [], []
        for d in sorted(set(donor[pool])):
            chosen = rng.permutation(pool[donor[pool] == d])[:N_PER_DONOR]
            (test if int(d) in HELDOUT_DONORS else train).extend(chosen.tolist())
        train, test = np.array(sorted(train)), np.array(sorted(test))
        assert not set(donor[train]) & set(donor[test])
        features = decode(h["var"]["_index"][:])
        gex = np.flatnonzero(h["var"]["feature_types"][:] == 1)
        names = [features[j] for j in gex]
        columns = [int(gex[names.index(gene)]) for gene in genes]
        raw = selected_rows(h["layers"]["counts"],np.r_[train,test])
        library = np.asarray(raw[:,gex].sum(axis=1)).ravel()
        normalized = np.log1p(raw[:,columns].toarray() * (1e4/np.maximum(library,1))[:,None])
        folder = OUT / "input"
        write_expression(folder / "ExpressionData.csv",genes,normalized[:len(train)],
                         [cells[i] for i in train])
        OUT.mkdir(parents=True,exist_ok=True)
        with (OUT / "heldout_cells.tsv").open("w",newline="",encoding="utf-8") as stream:
            writer = csv.writer(stream,delimiter="\t")
            writer.writerow(["cell_id","donor"])
            writer.writerows((cells[i],int(donor[i])) for i in test)
        manifest = {"source":str(SOURCE),"context":CONTEXT,"seed":SEED,
                    "train_donors":sorted(map(int,set(donor[train]))),
                    "heldout_donors":sorted(map(int,set(donor[test]))),
                    "training_cells":len(train),"heldout_cells":len(test),
                    "tfs":TFS,"targets":TARGETS,
                    "evaluation_status":"reserved; no CD8 structural labels read during parameter selection"}
        (OUT / "manifest.json").write_text(json.dumps(manifest,indent=2),encoding="utf-8")
        print(manifest["context"],"training",len(train),"heldout",len(test))

if __name__ == "__main__":
    main()
