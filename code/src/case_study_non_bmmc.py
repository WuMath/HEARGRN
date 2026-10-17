"""Reproducible descriptive GRN cases on BEELINE real expression data.

No reference network is used for selection, fitting, or edge ranking. The
lineage-specific mouse fits use only cells unique to one BEELINE trajectory.
"""
from __future__ import annotations

from heargrn.paths import data_path, cellline_path

import argparse
import csv
import json
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd
import umap
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

from heargrn.pipeline import Config, run_dataset, split_indices


ROOT = data_path('BEELINE-data/inputs/scRNA-Seq')
TFS = data_path('official_beeline_v4/extracted')
OUT = Path("result/independent_case_studies_2026-10-07_150target")
SEED = 20261006
TARGET_COUNT = 150
EDGE_CMAP = LinearSegmentedColormap.from_list(
    "light_regulon", ["#e9f0f4", "#bfd9e5", "#f0b9c8", "#c45d86"])


def read_matrix(name: str) -> pd.DataFrame:
    df = pd.read_csv(ROOT / name / "ExpressionData.csv", index_col=0)
    df.index = df.index.astype(str).str.upper()
    if df.index.has_duplicates or df.columns.has_duplicates:
        raise ValueError(f"duplicate names in {name}")
    if not np.isfinite(df.to_numpy()).all():
        raise ValueError(f"nonfinite data in {name}")
    return df


def tf_set(species: str) -> set[str]:
    return set(pd.read_csv(TFS / f"{species}-tfs.csv")["TF"].str.upper())


def selected_panel(groups: dict[str, pd.DataFrame], species: str,
                   preferred: list[str], n_tf: int = 10) -> tuple[list[str], list[str], dict]:
    """Choose a fixed panel using each group's own discovery cells only."""
    names = list(groups)
    genes = groups[names[0]].index
    if any(not genes.equals(groups[n].index) for n in names[1:]):
        raise ValueError("groups must have identical gene order")
    tf = tf_set(species)
    train = {}
    for name, df in groups.items():
        d, _ = split_indices(df.shape[1], .6, SEED)
        train[name] = df.iloc[:, d].to_numpy(dtype=float)
    # Variance must be present in at least two groups to compare edge scores.
    variances = np.stack([np.var(train[n], axis=1, ddof=1) for n in names])
    eligible = (variances > .02).sum(axis=0) >= 2
    tf_pool = [g for j, g in enumerate(genes) if g in tf and eligible[j]]
    pooled_var = np.mean(variances, axis=0)
    index = {g: j for j, g in enumerate(genes)}
    chosen_tf = [g for g in preferred if g in tf_pool]
    chosen_tf = chosen_tf[:n_tf]
    if len(chosen_tf) < n_tf:
        extras = sorted((g for g in tf_pool if g not in chosen_tf),
                        key=lambda g: (-pooled_var[index[g]], g))
        chosen_tf.extend(extras[:n_tf-len(chosen_tf)])
    # Discovery-only between-context variation, excluding TFs and spike-ins.
    means = np.stack([np.mean(train[n], axis=1) for n in names])
    between = np.var(means, axis=0, ddof=1)
    targets = [g for j, g in enumerate(genes) if g not in tf and eligible[j]
               and not g.startswith(("ERCC", "MT-"))]
    chosen_targets = sorted(targets, key=lambda g: (-between[index[g]], g))[:TARGET_COUNT]
    return chosen_tf, chosen_targets, {
        "rule": "TFs: prespecified biological list, filled by mean within-group discovery variance; targets: discovery-only between-group mean variance; each fit repeats D/I split",
        "discovery_cells": {n: train[n].shape[1] for n in names},
        "tf": chosen_tf, "targets": chosen_targets,
    }


def plot_umap(df: pd.DataFrame, labels: list[str], title: str,
              path: Path, order: list[str], colors: dict[str, str],
              show_title: bool = True) -> None:
    a = np.log1p(df.to_numpy(dtype=np.float32).T)
    variance = a.var(axis=0)
    keep = np.argsort(variance)[-min(1500, len(variance)):]
    z = StandardScaler().fit_transform(a[:, keep])
    z = PCA(n_components=min(30, z.shape[0]-1, z.shape[1]), random_state=SEED).fit_transform(z)
    xy = umap.UMAP(n_neighbors=25, min_dist=.3, random_state=SEED).fit_transform(z)
    fig, ax = plt.subplots(figsize=(7.2, 5.8), layout="constrained")
    labels = np.asarray(labels)
    for name in order:
        mask = labels == name
        ax.scatter(xy[mask, 0], xy[mask, 1], s=8, alpha=.72,
                   color=colors[name], label=f"{name} (n={mask.sum()})", rasterized=True)
    ax.set(xlabel="UMAP1", ylabel="UMAP2")
    if show_title:
        ax.set_title(title)
    ax.legend(frameon=False, fontsize=8, markerscale=1.8)
    fig.savefig(path)
    fig.savefig(path.with_suffix(".png"), dpi=180)
    plt.close(fig)


def fit_group(name: str, df: pd.DataFrame, tfs: list[str], targets: list[str],
              rerun: bool) -> pd.DataFrame:
    case = OUT / name
    case.mkdir(parents=True, exist_ok=True)
    edge_path = case / "predicted_edges.csv"
    if rerun or not edge_path.exists():
        inp = case / "input"
        inp.mkdir(exist_ok=True)
        df.loc[tfs + targets].to_csv(inp / "ExpressionData.csv")
        cfg = Config(max_real_tfs=len(tfs), max_real_targets=len(targets),
                     calibration_fraction=0, compare_static=False,
                     parent_expansion="screened")
        run_dataset(inp, case, cfg, tf_names=set(tfs))
    out = pd.read_csv(edge_path)
    if len(out) != len(tfs)*len(targets):
        raise ValueError(f"{name}: incomplete edge table")
    return out


def summarize_edges(all_edges: dict[str, pd.DataFrame], path: Path,
                    title: str) -> dict:
    names = list(all_edges)
    pairs = [(r, t) for r, t in all_edges[names[0]][["regulator", "target"]].itertuples(index=False, name=None)]
    maps = {n: d.set_index(["regulator", "target"]) for n, d in all_edges.items()}
    rows = []
    for pair in pairs:
        raw = np.array([float(maps[n].loc[pair, "score"]) for n in names])
        states = [str(maps[n].loc[pair, "state"]) for n in names]
        best = int(np.argmax(raw))
        other = np.max(np.delete(raw, best))
        rows.append({"regulator": pair[0], "target": pair[1],
                     "top_context": names[best], "top_score": raw[best],
                     "margin": raw[best]-other,
                     **{f"score_{n}": raw[j] for j, n in enumerate(names)},
                     **{f"state_{n}": states[j] for j, n in enumerate(names)}})
    rows = sorted(rows, key=lambda r: (-r["margin"], -r["top_score"],r["regulator"],r["target"]))
    pd.DataFrame(rows).to_csv(path.with_suffix(".csv"), index=False)
    # Display a balanced number of the largest positive score margins.
    show = []
    for n in names:
        show.extend([r for r in rows if r["top_context"] == n and r["margin"] > 0][:8])
    show.sort(key=lambda r: (names.index(r["top_context"]), -r["margin"]))
    if not show:
        return {"supported": {n: int((d.state == "Supported").sum()) for n,d in all_edges.items()},
                "top_edges": []}
    matrix = np.array([[r[f"score_{n}"] for n in names] for r in show])
    vmax = max(.01, np.quantile(matrix, .98))
    fig, ax = plt.subplots(figsize=(6.3, max(5.0, .25*len(show)+1.4)), layout="constrained")
    im = ax.imshow(matrix, cmap=EDGE_CMAP, vmin=0, vmax=vmax, aspect="auto")
    ax.set_xticks(range(len(names)), names, rotation=25, ha="right")
    ax.set_yticks(range(len(show)), [f'{r["regulator"]} → {r["target"]}' for r in show], fontsize=7)
    for j, r in enumerate(show):
        ax.text(names.index(r["top_context"]), j, "•", color="#223f64", ha="center",va="center", fontsize=9)
    ax.set_title(title)
    fig.colorbar(im, ax=ax, label="HEARGRN edge score", shrink=.65)
    fig.savefig(path)
    fig.savefig(path.with_suffix(".png"), dpi=180)
    plt.close(fig)
    return {"supported": {n: int((d.state == "Supported").sum()) for n,d in all_edges.items()},
            "top_edges": show[:12]}


def main(rerun: bool) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    mouse = {n: read_matrix(n) for n in ("mHSC-E", "mHSC-GM", "mHSC-L")}
    names = list(mouse)
    all_sets = {n: set(df.columns) for n, df in mouse.items()}
    all_ids = set.union(*all_sets.values())
    unique = {n: [c for c in mouse[n].columns if sum(c in s for s in all_sets.values()) == 1] for n in names}
    shared = sorted(c for c in all_ids if sum(c in s for s in all_sets.values()) > 1)
    # Check shared-cell values: combining matrices is only valid if they match.
    max_shared_difference = 0.0
    for j, a in enumerate(names):
        for b in names[j+1:]:
            if not mouse[a].index.equals(mouse[b].index):
                raise ValueError("mHSC gene order differs")
            both = sorted(all_sets[a] & all_sets[b])
            if both:
                diff = np.max(np.abs(mouse[a][both].to_numpy() - mouse[b][both].to_numpy()))
                max_shared_difference = max(max_shared_difference, float(diff))
    if max_shared_difference > 1e-8:
        raise ValueError(f"Shared mHSC cells have different expression: {max_shared_difference}")
    lineage = {n: mouse[n][unique[n]] for n in names}
    m_tf,m_targets,m_selection = selected_panel(lineage,"mouse",
        ["GATA1","KLF1","TAL1","SPI1","CEBPA","IRF8","IKZF1","GATA2","RUNX1","FOS","JUN","MEIS1"], n_tf=9)
    m_edges = {n: fit_group(n, df, m_tf, m_targets, rerun) for n,df in lineage.items()}
    mouse_all = pd.concat([lineage[n] for n in names]+[mouse[names[0]][[c for c in shared if c in mouse[names[0]].columns]]],axis=1)
    # Add shared IDs absent from the first trajectory exactly once.
    missing = [c for c in shared if c not in mouse_all.columns]
    for n in names[1:]:
        add = [c for c in missing if c in mouse[n].columns]
        mouse_all = pd.concat([mouse_all,mouse[n][add]],axis=1)
        missing = [c for c in missing if c not in add]
    mouse_labels = [n.replace("mHSC-", "") for n in names for _ in unique[n]] + ["Shared"]*len(shared)
    plot_umap(mouse_all, mouse_labels, "Mouse HSPC trajectories (GSE81682)", OUT/"mouse_hspc_umap.pdf",
              ["Shared","E","GM","L"],{"Shared":"#a7a9ac","E":"#cf4f71","GM":"#e6a030","L":"#4c78a8"})
    m_summary = summarize_edges(m_edges,OUT/"mouse_edge_score_heatmap.pdf","Lineage-unique HSPC cells")

    human = read_matrix("hESC")
    hours = []
    for c in human.columns:
        match = re.search(r"_(\d\d)h", c, re.IGNORECASE)
        if not match:
            raise ValueError(f"unknown hESC time: {c}")
        hours.append(int(match.group(1)))
    hgroups = {"0-24 h": human.loc[:,[c for c,h in zip(human.columns,hours) if h in (0,12,24)]],
               "36 h": human.loc[:,[c for c,h in zip(human.columns,hours) if h==36]],
               "72-96 h": human.loc[:,[c for c,h in zip(human.columns,hours) if h in (72,96)]]}
    h_tf,h_targets,h_selection = selected_panel(hgroups,"human",
        ["POU5F1","SOX2","NANOG","KLF4","EOMES","GATA4","GATA6","SOX17","FOXA2","T","MIXL1","SMAD2"])
    h_edges = {n: fit_group("hESC_"+n.replace(" ","_").replace("-","_"),df,h_tf,h_targets,rerun)
               for n,df in hgroups.items()}
    plot_umap(human,[f"{h} h" for h in hours],"hESC to definitive endoderm (GSE75748)",OUT/"hesc_umap.pdf",
              [f"{h} h" for h in (0,12,24,36,72,96)],
              {f"{h} h":c for h,c in zip((0,12,24,36,72,96),("#3765a4","#52a5b5","#59b989","#d2ac46","#d87155","#a34473"))})
    h_summary = summarize_edges(h_edges,OUT/"hesc_edge_score_heatmap.pdf","hESC differentiation time windows")
    manifest = {"source":{"mouse":"BEELINE mHSC-E/GM/L; GEO GSE81682","human":"BEELINE hESC; GEO GSE75748"},
                "analysis":"descriptive RNA-only; no truth or causal validation",
                "mouse":{"unique_cells":{n:len(unique[n]) for n in names},"shared_cells":len(shared),
                         "combined_unique_cells":len(all_ids),"max_shared_expression_difference":max_shared_difference,
                         "panel":m_selection,"results":m_summary},
                "human":{"time_cells":{str(h):hours.count(h) for h in sorted(set(hours))},
                         "group_cells":{n:df.shape[1] for n,df in hgroups.items()},
                         "panel":h_selection,"results":h_summary}}
    (OUT/"manifest.json").write_text(json.dumps(manifest,indent=2),encoding="utf-8")
    print(json.dumps({"mouse_cells":manifest["mouse"]["unique_cells"],
                      "human_cells":manifest["human"]["group_cells"],
                      "mouse_supported":m_summary["supported"],"human_supported":h_summary["supported"]},indent=2))


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--rerun", action="store_true")
    main(parser.parse_args().rerun)
