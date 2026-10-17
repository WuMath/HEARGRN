"""Create disjoint K562 control input and perturbation-response evaluation table.

Only control cells and perturbation *names* select features. Treated-cell
expression is opened after feature selection and never enters GRN inference.
"""

from heargrn.paths import data_path, cellline_path

import csv
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.sparse import csc_matrix
from scipy.stats import ttest_ind

from heargrn.pipeline import by_adjust


SOURCE = data_path('scperturb_v1.4/DixitRegev2016_K562_TFs_13_days.h5ad')
TF_LIST = data_path('official_beeline_v4/extracted/human-tfs.csv')
OUT = Path("result/followup_dixit")


def decode(values) -> list[str]:
    return [value.decode() if isinstance(value, bytes) else str(value) for value in values]


def categorical(obs, name: str) -> np.ndarray:
    group = obs[name]
    categories = np.asarray(decode(group["categories"][:]), dtype=object)
    codes = group["codes"][:]
    result = np.full(len(codes), "", dtype=object)
    valid = codes >= 0
    result[valid] = categories[codes[valid]]
    return result


def log_normalized(matrix, row_ids, col_ids, library_sizes):
    block = matrix[row_ids][:, col_ids].toarray().astype(float)
    return np.log1p(block * (1e4 / np.maximum(library_sizes[row_ids], 1))[:, None])


def main() -> None:
    with TF_LIST.open(newline="", encoding="utf-8-sig") as stream:
        annotated = {row["TF"] for row in csv.DictReader(stream)}
    with h5py.File(SOURCE) as h5:
        group = h5["X"]
        shape = tuple(int(x) for x in group.attrs["shape"])
        matrix = csc_matrix((group["data"][:], group["indices"][:], group["indptr"][:]), shape=shape)
        genes = decode(h5["var"]["_index"][:])
        perturbation = categorical(h5["obs"], "perturbation")
        targets = categorical(h5["obs"], "target")
        cell_ids = decode(h5["obs"]["_index"][:])
    if len(genes) != len(set(genes)):
        raise ValueError("duplicate gene symbols in source")
    loc = {gene: i for i, gene in enumerate(genes)}
    control = np.flatnonzero(perturbation == "control")
    rng = np.random.default_rng(20261006)
    shuffled = rng.permutation(control)
    fit_controls = np.sort(shuffled[:int(len(control) * 0.7)])
    ref_controls = np.sort(shuffled[int(len(control) * 0.7):])
    if len(set(fit_controls) & set(ref_controls)):
        raise AssertionError("control leakage")
    library_sizes = np.asarray(matrix.sum(axis=1)).ravel().astype(float)
    perturbed_tfs = sorted((set(targets) & annotated & set(genes)) - {"", "nan"})
    eligible = [loc[gene] for gene in perturbed_tfs]
    tf_fit = log_normalized(matrix, fit_controls, eligible, library_sizes)
    tf_variance = tf_fit.var(axis=0, ddof=1)
    selected_tfs = sorted(perturbed_tfs, key=lambda gene: (-tf_variance[perturbed_tfs.index(gene)], gene))[:8]
    candidate_targets = [j for j, gene in enumerate(genes)
                         if gene not in annotated and not gene.upper().startswith("ERCC-")]
    # Sparse E[X^2] - E[X]^2 after log transform, computed only on GRN controls.
    target_variances = []
    for start in range(0, len(candidate_targets), 1024):
        block_ids = candidate_targets[start:start + 1024]
        block = log_normalized(matrix, fit_controls, block_ids, library_sizes)
        target_variances.extend(block.var(axis=0, ddof=1).tolist())
    sorted_targets = sorted(zip(candidate_targets, target_variances),
                            key=lambda item: (-item[1], genes[item[0]]))[:30]
    selected_targets = [genes[j] for j, _ in sorted_targets]
    chosen = selected_tfs + selected_targets
    chosen_ids = [loc[gene] for gene in chosen]
    input_x = log_normalized(matrix, fit_controls, chosen_ids, library_sizes)
    OUT.mkdir(parents=True, exist_ok=True)
    folder = OUT / "K562_control_input"
    folder.mkdir(exist_ok=True)
    with (folder / "ExpressionData.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow([""] + [cell_ids[i] for i in fit_controls])
        for j, gene in enumerate(chosen):
            writer.writerow([gene] + input_x[:, j].tolist())
    with (OUT / "selected_tfs.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["TF"])
        writer.writerows([[gene] for gene in selected_tfs])
    control_ref = log_normalized(matrix, ref_controls, [loc[g] for g in selected_targets],
                                 library_sizes)
    rows = []
    for tf in selected_tfs:
        treated = np.flatnonzero((targets == tf) & (perturbation != "control"))
        if len(treated) < 30:
            continue
        treated_x = log_normalized(matrix, treated, [loc[g] for g in selected_targets],
                                   library_sizes)
        stats = ttest_ind(treated_x, control_ref, axis=0, equal_var=False)
        delta = treated_x.mean(axis=0) - control_ref.mean(axis=0)
        for j, target in enumerate(selected_targets):
            rows.append({"regulator": tf, "target": target,
                         "log1p_normalized_mean_delta": float(delta[j]),
                         "absolute_delta": abs(float(delta[j])),
                         "welch_p": float(stats.pvalue[j]),
                         "treated_cells": len(treated), "heldout_control_cells": len(ref_controls)})
    q = by_adjust(np.asarray([row["welch_p"] for row in rows]))
    for row, value in zip(rows, q):
        row["q_by"] = float(value)
        row["response_label"] = int(value <= 0.05 and row["absolute_delta"] >= 0.25)
    with (OUT / "perturb_response_reference.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    manifest = {"source": str(SOURCE), "tf_annotation": str(TF_LIST),
                "control_input_cells": len(fit_controls),
                "heldout_control_cells": len(ref_controls),
                "selected_tfs": selected_tfs, "selected_targets": selected_targets,
                "tested_pairs": len(rows), "response_labels": sum(r["response_label"] for r in rows),
                "selection": "TFs are perturbed annotated TFs ranked by control-input variance; targets are non-TFs ranked by control-input variance",
                "reference": "treated TF-target cells vs disjoint held-out controls; response includes indirect effects",
                "limits": "cell-level Welch test can understate uncertainty if guides/batches create dependence; exploratory"}
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(json.dumps({k: manifest[k] for k in ("control_input_cells", "heldout_control_cells",
                                             "selected_tfs", "tested_pairs", "response_labels")}))


if __name__ == "__main__":
    main()
