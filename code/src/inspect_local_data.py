"""Read-only inventory for the local AbductGRN data directory."""

from __future__ import annotations

from heargrn.paths import data_path, cellline_path

import csv
import json
from collections import Counter
from pathlib import Path

import h5py


ROOT = data_path('')
BEELINE = ROOT / "BEELINE-data" / "inputs"


def csv_shape(path: Path) -> tuple[int, int]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.reader(handle)
        first = next(reader)
        rows = sum(1 for _ in reader)
    return rows, len(first) - 1


def ref_stats(path: Path) -> dict:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle))
    pairs = [(r["Gene1"], r["Gene2"]) for r in rows]
    signs = {}
    for row in rows:
        signs.setdefault((row["Gene1"], row["Gene2"]), set()).add(row.get("Type", ""))
    return {
        "edges": len(rows),
        "unique_edges": len(set(pairs)),
        "unique_nonself_edges": sum(a != b for a, b in set(pairs)),
        "conflicting_sign_pairs": sum(len(v) > 1 for v in signs.values()),
        "self_edges": sum(a == b for a, b in set(pairs)),
        "regulators": len({r["Gene1"] for r in rows}),
        "targets": len({r["Gene2"] for r in rows}),
        "types": dict(Counter(r.get("Type", "") for r in rows)),
    }


def main() -> None:
    records = []
    for family in ("Curated", "Synthetic"):
        for network_dir in sorted((BEELINE / family).iterdir()):
            if not network_dir.is_dir():
                continue
            for replicate in sorted(network_dir.iterdir()):
                if not replicate.is_dir():
                    continue
                expr = replicate / "ExpressionData.csv"
                ref = replicate / "refNetwork.csv"
                genes, cells = csv_shape(expr)
                records.append({
                    "family": family,
                    "network": network_dir.name,
                    "replicate": replicate.name,
                    "genes": genes,
                    "cells": cells,
                    **ref_stats(ref),
                })
    groups = {}
    for (family, network) in sorted({(r["family"], r["network"]) for r in records}):
        sub = [r for r in records if (r["family"], r["network"]) == (family, network)]
        groups[f"{family}/{network}"] = {
            "replicates": len(sub),
            "genes": sorted({r["genes"] for r in sub}),
            "cells": sorted({r["cells"] for r in sub}),
            "reference_edges": sorted({r["edges"] for r in sub}),
            "unique_reference_edges": sorted({r["unique_edges"] for r in sub}),
            "unique_nonself_reference_edges": sorted({r["unique_nonself_edges"] for r in sub}),
            "replicates_with_duplicate_reference_rows": sum(r["edges"] > r["unique_edges"] for r in sub),
            "replicates_with_conflicting_signs": sum(r["conflicting_sign_pairs"] > 0 for r in sub),
            "reference_regulators": sorted({r["regulators"] for r in sub}),
        }
    real = {}
    for dataset in sorted((BEELINE / "scRNA-Seq").iterdir()):
        if dataset.is_dir():
            genes, cells = csv_shape(dataset / "ExpressionData.csv")
            real[dataset.name] = {
                "genes": genes,
                "cells": cells,
                "local_ref_network": (dataset / "refNetwork.csv").exists(),
            }
    h5path = ROOT / "GSE194122_openproblems_neurips2021_multiome_BMMC_processed.h5ad"
    with h5py.File(h5path) as h5:
        feature_categories = [x.decode() for x in h5["var"]["__categories"]["feature_types"][:]]
        feature_counts = Counter(feature_categories[int(x)] for x in h5["var"]["feature_types"][:])
        donor_field = h5["obs"]["DonorID"]
        donor_n = len(set(donor_field["codes"][:] if isinstance(donor_field, h5py.Group) else donor_field[:]))
        bmmc = {
            "shape": list(map(int, h5["X"].attrs["shape"])),
            "feature_types": dict(feature_counts),
            "donors": donor_n,
            "cell_types": len(h5["obs"]["__categories"]["cell_type"]),
            "genome": h5["uns"]["genome"][()].decode(),
            "layers": list(h5["layers"].keys()),
        }
    out = {
        "beeline_simulated_total": len(records),
        "groups": groups,
        "real": real,
        "bmmc": bmmc,
        "examples": [r for r in records if r["replicate"] in ("GSD-2000-1", "HSC-2000-1", "dyn-BF-100-1", "dyn-TF-100-1")],
    }
    print(json.dumps(out, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
