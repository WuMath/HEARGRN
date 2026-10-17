
from heargrn.paths import data_path, cellline_path
from pathlib import Path
import h5py
import numpy as np
from prepare_bmmc_case import selected_rows, decode
from heargrn.pipeline import jaspar_tf_names

source = data_path('GSE194122_openproblems_neurips2021_multiome_BMMC_processed.h5ad')
types = ["CD4+ T activated", "CD4+ T naive", "CD14+ Mono", "Naive CD20+ B"]
held = {18303, 19593}
rng = np.random.default_rng(20261006)
with h5py.File(source) as h:
    obs = h["obs"]
    labels = decode(obs["__categories"]["cell_type"][:])
    cell_type = obs["cell_type"][:]
    donors = obs["DonorID"][:]
    genes = decode(h["var"]["_index"][:])
    gex = np.flatnonzero(h["var"]["feature_types"][:] == 1)
    samples = {}
    for name in types:
        pool = np.flatnonzero(cell_type == labels.index(name))
        fit = np.concatenate([rng.permutation(pool[donors[pool] == d])[:80]
                              for d in sorted(set(donors[pool])) if int(d) not in held])
        test = np.concatenate([rng.permutation(pool[donors[pool] == d])[:80]
                               for d in sorted(set(donors[pool])) if int(d) in held])
        samples[name] = (fit, test)
        print(name, len(fit), len(test), {int(d):int((donors[pool]==d).sum()) for d in sorted(set(donors[pool]))})
    rows = np.concatenate([samples[name][0] for name in types])
    matrix = selected_rows(h["layers"]["counts"], rows)[:,gex].toarray().astype(np.float32)
    matrix = np.log1p(matrix * (1e4 / np.maximum(matrix.sum(axis=1),1))[:,None])
    variance = matrix.var(axis=0)
    names = [genes[j] for j in gex]
    tf = jaspar_tf_names(data_path('JASPAR2026_CORE_vertebrates_non-redundant_pfms.meme'))
    chosen_tf = sorted((j for j,n in enumerate(names) if n.upper() in tf),key=lambda j:-variance[j])[:40]
    non = sorted((j for j,n in enumerate(names) if n.upper() not in tf and not n.startswith(("MT-","RPL","RPS"))),key=lambda j:-variance[j])[:50]
    print("TF",[(names[j],round(float(variance[j]),3)) for j in chosen_tf])
    print("target",[(names[j],round(float(variance[j]),3)) for j in non])
