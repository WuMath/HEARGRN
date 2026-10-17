"""Time one full-predictor spline fit and a small-predictor fit on hESC discovery cells."""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

from heargrn.pipeline import Config, fit_additive
from audit_case_candidate_scope import OUT, groups_for
from case_study_non_bmmc import SEED, split_indices


def main() -> None:
    groups = groups_for("human")
    name = "0-24 h"
    frame = groups[name]
    audit = pd.read_csv(OUT / "human_candidate_genes.csv")
    tf = audit.loc[audit.context.eq(name) & audit.role.eq("expressed_TF"), "gene"].tolist()
    target = audit.loc[audit.context.eq(name) & audit.role.eq("differential_non_TF_target"), "gene"].iloc[0]
    discovery, _ = split_indices(frame.shape[1], 0.6, SEED)
    x = frame.loc[tf].iloc[:, discovery].to_numpy(dtype=float).T
    y = frame.loc[target].iloc[discovery].to_numpy(dtype=float)
    timings = {}
    for k in (24, len(tf)):
        cfg = Config(fit_iterations=20, basis_dim=4)
        start = time.perf_counter()
        fit = fit_additive(x, y, list(range(k)), cfg)
        timings[str(k)] = {"seconds": time.perf_counter() - start,
                           "selected": sum(fit.selected().values())}
    output = {"context": name, "discovery_cells": len(discovery), "tf_count": len(tf),
              "target": target, "fit_iterations": 20, "timings": timings}
    (OUT / "profile_human_one_response.json").write_text(json.dumps(output, indent=2), encoding="utf-8")
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
