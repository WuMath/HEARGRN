"""Case-study expression and scored-edge specificity matrices.

The expression display shows discovery-specific TFs selected as network
regulators and representative supported targets from the score display. Network
cells without both required RNA queries stay missing.
"""
from __future__ import annotations

from heargrn.paths import data_path, cellline_path

import csv
import json
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, Normalize
from matplotlib.patches import Patch
import numpy as np
from mouse_figure3_palette import (
    BUBBLE_COLORS, EXPRESSION_COLORS, SCORE_COLORS, STATUS_COLORS,
    TF_LABEL_COLOR,
)

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "code" / "result" / "independent_case_full_candidates_2026-10-08"
STUDY = "mouse"
AUDIT = ROOT / "code" / "result" / "independent_case_scope_audit_2026-10-08" / f"{STUDY}_candidate_genes.csv"
SOURCE = data_path('BEELINE-data/inputs/scRNA-Seq')
MOTIFS = data_path('JASPAR2026_CORE_vertebrates_non-redundant_pfms.meme')
OUT = BASE / "expression_specificity"
PAPER_OUT = ROOT / "code" / "paper_result"
TAG = "full_input_screen64_budget1000"
CONTEXTS = [("mHSC-E", "mHSC_E"), ("mHSC-GM", "mHSC_GM"), ("mHSC-L", "mHSC_L")]
SHORT_LABELS = {"mHSC-E": "E", "mHSC-GM": "GM", "mHSC-L": "L"}
EXPRESSION_CMAP = LinearSegmentedColormap.from_list("expression", EXPRESSION_COLORS)
SCORE_CMAP = LinearSegmentedColormap.from_list("edge", SCORE_COLORS)
BUBBLE_CMAP = LinearSegmentedColormap.from_list("target_share", BUBBLE_COLORS)
STATUS_CMAP = ListedColormap(STATUS_COLORS)


def records(path):
    with path.open(newline="", encoding="utf-8") as stream:
        yield from csv.DictReader(stream)


def select():
    by_context = defaultdict(dict)
    selected = defaultdict(list)
    motif_tfs = set()
    with MOTIFS.open(encoding="utf-8", errors="replace") as stream:
        for line in stream:
            if line.startswith("MOTIF "):
                parts = line.split()
                if len(parts) >= 3:
                    motif_tfs.add(parts[2].upper())
    for row in records(AUDIT):
        if row["role"] not in ("expressed_TF", "differential_non_TF_target"):
            continue
        c, gene = row["context"], row["gene"]
        by_context[c][gene] = row
        difference = float(row["mean_log1p_difference_vs_other_contexts"])
        if (float(row["bh_q"]) < .05
                and (abs(difference) if STUDY == "human" else difference) >= .25
                and (row["role"] != "expressed_TF" or gene in motif_tfs)):
            selected[row["role"]].append(row)
    ordered = {}
    for role in ("expressed_TF", "differential_non_TF_target"):
        # A gene qualifying in two contexts appears once, under its larger delta.
        best = {}
        for row in selected[role]:
            gene = row["gene"]
            magnitude = lambda r: abs(float(r["mean_log1p_difference_vs_other_contexts"])) if STUDY == "human" else float(r["mean_log1p_difference_vs_other_contexts"])
            if gene not in best or magnitude(row) > magnitude(best[gene]):
                best[gene] = row
        ordered[role] = sorted(best.values(), key=lambda r:r["gene"])
    return ordered, motif_tfs, by_context


def network_specific_tfs(motif_tfs, specific_tfs):
    """Use full-network target-count share to define context-specific regulators."""
    count_path = BASE / STUDY / TAG / "tf_target_counts.csv"
    counts = defaultdict(dict)
    for row in records(count_path):
        counts[row["regulator"]][row["context"]] = int(row["supported_targets"])
    selected = []
    for context, _ in CONTEXTS:
        eligible = []
        for tf, by_c in counts.items():
            count = by_c.get(context, 0)
            total = sum(by_c.values())
            if tf in motif_tfs and tf in specific_tfs and count > 0 and total > 0 and count/total >= .5:
                eligible.append((tf, count, count/total))
        eligible.sort(key=lambda x:(-x[1],x[0]))
        selected.extend({"context":context,"gene":tf,"supported_targets":n,
                         "target_share":share} for tf,n,share in eligible[:3])
    return selected


def network_targets(tf_columns):
    """Unique target rows among Supported edges from selected regulators."""
    by_context = defaultdict(set)
    for col in tf_columns:
        by_context[col["context"]].add(col["gene"])
    targets = set()
    for context, slug in CONTEXTS:
        for row in records(BASE / STUDY / slug / TAG / "predicted_edges.csv"):
            if row["regulator"] in by_context[context] and row["state"] == "Supported":
                targets.add(row["target"])
    return [{"gene":gene} for gene in sorted(targets)]


def expression(genes):
    means = {gene: {} for gene in genes}
    for context, slug in CONTEXTS:
        ids = json.loads((BASE / STUDY / slug / TAG / "splits.json")
                         .read_text(encoding="utf-8"))["inference_cell_ids"]
        path = SOURCE / ("hESC" if STUDY == "human" else context) / "ExpressionData.csv"
        with path.open(newline="", encoding="utf-8") as stream:
            reader = csv.reader(stream)
            head = next(reader)
            pos = {cell: i for i, cell in enumerate(head)}
            indexes = [pos[cell] for cell in ids]
            found = set()
            for row in reader:
                gene = row[0].upper()
                if gene not in genes:
                    continue
                if gene in found:
                    raise ValueError(f"Duplicate expression row: {gene}")
                found.add(gene)
                x = np.fromiter((float(row[i]) for i in indexes), dtype=float)
                if not np.isfinite(x).all() or (x < 0).any():
                    raise ValueError(f"Invalid expression: {context} {gene}")
                means[gene][context] = float(np.log1p(x).mean())
            if found != genes:
                raise ValueError(f"Missing genes in {context}: {len(genes-found)}")
    return means


def expression_matrix(ordered, means):
    contexts = [c for c, _ in CONTEXTS]
    rows = ordered["expressed_TF"] + ordered["differential_non_TF_target"]
    values = np.array([[means[r["gene"]][c] for c in contexts] for r in rows])
    avg = values.mean(axis=1, keepdims=True)
    sd = values.std(axis=1, keepdims=True)
    z = np.divide(values-avg, sd, out=np.zeros_like(values), where=sd>0)
    # Keep exactly the same gene identities as the score heatmap, but order
    # expression rows by their highest-expression context for a diagonal view.
    row_order = sorted(range(len(rows)), key=lambda i: (
        int(np.argmax(z[i])), -float(np.max(z[i])), rows[i]["gene"]))
    rows = [rows[i] for i in row_order]
    values, z = values[row_order], z[row_order]
    # Keep the biological trajectory order fixed across both heatmaps.
    col_order = sorted(range(len(contexts)), key=lambda j: [c for c, _ in CONTEXTS].index(contexts[j]))
    contexts = [contexts[j] for j in col_order]
    values = values[:, col_order]
    z = z[:, col_order]
    with (OUT / f"{STUDY}_all_specific_expression.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["row", "gene", "role", "specific_context", "discovery_delta", "discovery_q",
                         *[f"mean_log1p_{c}" for c in contexts], *[f"row_z_{c}" for c in contexts]])
        for i, (r, raw, scaled) in enumerate(zip(rows, values, z), 1):
            writer.writerow([i, r["gene"], r["role"], r["context"],
                             r["mean_log1p_difference_vs_other_contexts"], r["bh_q"],
                             *[f"{v:.7g}" for v in raw], *[f"{v:.7g}" for v in scaled]])
    return rows, z, contexts


def score_matrix(targets, tf_columns, by_context):
    target_ix = {r["gene"]: i for i, r in enumerate(targets)}
    col_ix = {(r["context"], r["gene"]): j for j, r in enumerate(tf_columns)}
    nrows, ncols = len(targets), len(tf_columns)
    status = np.zeros((nrows, ncols), dtype=np.uint8)  # 0 outside panel, 1 incomplete, 2 complete
    score = np.full((nrows, ncols), np.nan)
    state = np.full((nrows, ncols), "OutsideInput", dtype="U16")
    for context, slug in CONTEXTS:
        tfs = {r["gene"] for r in tf_columns if r["context"] == context}
        input_targets = {g for g, r in by_context[context].items()
                         if r["role"] == "differential_non_TF_target"}
        for (c, tf), j in col_ix.items():
            if c != context:
                continue
            for g in input_targets & target_ix.keys():
                i = target_ix[g]
                status[i, j] = 1
                state[i, j] = "Incomplete"
        path = BASE / STUDY / slug / TAG / "predicted_edges.csv"
        for r in records(path):
            tf, target = r["regulator"], r["target"]
            if tf not in tfs or target not in target_ix:
                continue
            i, j = target_ix[target], col_ix[(context, tf)]
            if r["pred_gain"] and r["stability"]:
                status[i, j] = 2
                score[i, j] = float(r["score"])
                state[i, j] = r["state"]
    # Keep TFs from the same context adjacent. Within each context, rank
    # columns by completed edge scores. Missing evidence is not a zero score.
    col_means = [float(np.nanmean(score[:, j])) for j in range(ncols)]
    context_rank = {context: i for i, (context, _) in enumerate(CONTEXTS)}
    col_order = sorted(range(ncols), key=lambda j: (
        context_rank[tf_columns[j]["context"]], -col_means[j], tf_columns[j]["gene"]))
    tf_columns = [tf_columns[j] for j in col_order]
    status, score, state = status[:, col_order], score[:, col_order], state[:, col_order]
    # Position each unique target near the TF column with its strongest
    # observed edge score. This is a display ordering, not edge selection.
    row_order = sorted(range(nrows), key=lambda i: (
        int(np.nanargmax(score[i])), -float(np.nanmax(score[i])), targets[i]["gene"]))
    targets = [targets[i] for i in row_order]
    status, score, state = status[row_order], score[row_order], state[row_order]
    with (OUT / f"{STUDY}_specific_tf_target_strength.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["row", "target", "target_specific_context", "column", "tf",
                         "tf_specific_context", "coverage", "edge_state", "edge_score"])
        for i, target in enumerate(targets, 1):
            specific_contexts = ",".join(c for c,_ in CONTEXTS
                if (target["gene"] in by_context[c]
                    and by_context[c][target["gene"]]["role"] == "differential_non_TF_target"
                    and float(by_context[c][target["gene"]]["bh_q"]) < .05
                    and abs(float(by_context[c][target["gene"]]["mean_log1p_difference_vs_other_contexts"])) >= .25))
            for j, tf in enumerate(tf_columns, 1):
                writer.writerow([i, target["gene"], specific_contexts, j, tf["gene"],
                                 tf["context"], ("OutsideInput", "Incomplete", "Complete")[status[i-1,j-1]],
                                 state[i-1,j-1], f"{score[i-1,j-1]:.7g}" if np.isfinite(score[i-1,j-1]) else ""])
    return targets, tf_columns, status, score, state


def plot_aligned_bubbles(tf_columns):
    """Full-network target counts for the selected scored TF columns."""
    counts = defaultdict(dict)
    for row in records(BASE / STUDY / TAG / "tf_target_counts.csv"):
        counts[row["regulator"]][row["context"]] = int(row["supported_targets"])
    fig, ax = plt.subplots(figsize=(5.7, 4.5))
    for y, tf in enumerate(tf_columns):
        regulator = tf["gene"]
        total = sum(counts[regulator].values())
        for x, (context, _) in enumerate(CONTEXTS):
            if context not in counts[regulator]:
                ax.scatter(x, y, s=30, c="#cbd3d8", marker="x", linewidths=.9)
                continue
            n = counts[regulator][context]
            if n == 0:
                ax.scatter(x, y, s=30, facecolors="none", edgecolors="#8294a0", linewidths=.7)
                continue
            share = n / total
            ax.scatter(x, y, s=50+6*n, c=[share], cmap=BUBBLE_CMAP, vmin=0, vmax=1,
                       edgecolors="#586a78", linewidths=.5)
    ax.set_xlim(-.5, 2.5)
    ax.set_ylim(len(tf_columns)-.5, -.5)
    ax.set_xticks(range(3), [SHORT_LABELS[c] for c, _ in CONTEXTS], fontsize=9)
    ax.set_yticks(range(len(tf_columns)), [r["gene"] for r in tf_columns], fontsize=9)
    ax.tick_params(length=0)
    ax.grid(axis="x", color="#e0e8ec")
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_visible(False)
    fig.subplots_adjust(left=.20, right=.83, top=.93, bottom=.15)
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=Normalize(0,1), cmap=BUBBLE_CMAP),
                      ax=ax, fraction=.065, pad=.04)
    cb.set_label("Share of TF targets", fontsize=8)
    ax.legend(handles=[ax.scatter([], [], s=50+6*n, c=BUBBLE_COLORS[1], edgecolors="#586a78",
                                  label=f"{n} targets") for n in (10,30,60)],
              loc="upper center", bbox_to_anchor=(.5,-.075), ncol=3,
              frameon=False, fontsize=7)
    fig.savefig(OUT / f"{STUDY}_aligned_tf_bubbles.pdf", bbox_inches="tight")
    fig.savefig(OUT / f"{STUDY}_aligned_tf_bubbles.png", dpi=180, bbox_inches="tight")
    panel = "fig3b_tf_targets" if STUDY == "mouse" else "fig4b_tf_targets"
    fig.savefig(PAPER_OUT / f"{panel}.pdf", bbox_inches="tight")
    plt.close(fig)


def plot_expression(rows, z, contexts):
    fig, ax = plt.subplots(figsize=(5.4, max(5.2, .13*len(rows)+1.5)))
    ax.imshow(z, aspect="auto", interpolation="nearest", cmap=EXPRESSION_CMAP,
              vmin=-1.45, vmax=1.45, rasterized=True)
    ax.set_xticks(range(3), [SHORT_LABELS[c] for c in contexts], fontsize=10)
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(rows)), [r["gene"] for r in rows], fontsize=8.5)
    ax.tick_params(length=0)
    for tick, row in zip(ax.get_yticklabels(), rows):
        if row["role"] == "expressed_TF":
            tick.set_color(TF_LABEL_COLOR)
            tick.set_fontweight("bold")
    for spine in ax.spines.values():
        spine.set_visible(False)
    fig.subplots_adjust(left=.32, right=.78, top=.96, bottom=.03)
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=Normalize(-1.45,1.45), cmap=EXPRESSION_CMAP),
                      ax=ax, fraction=.075, pad=.1)
    cb.set_label("Mean log(1+x), row z score")
    fig.savefig(OUT / f"{STUDY}_all_specific_expression.pdf", bbox_inches="tight")
    fig.savefig(OUT / f"{STUDY}_all_specific_expression.png", dpi=200, bbox_inches="tight")
    panel = "fig3d_gene_expression" if STUDY == "mouse" else "fig4d_gene_expression"
    fig.savefig(PAPER_OUT / f"{panel}.pdf", bbox_inches="tight")
    plt.close(fig)


def plot_strength(targets, tfs, status, score, *, full=False):
    fig, ax = plt.subplots(figsize=(20 if full else 6.4, 12 if full else 5.8))
    ax.imshow(status, aspect="auto", interpolation="nearest", cmap=STATUS_CMAP,
              vmin=0, vmax=2, rasterized=True)
    scored = np.ma.masked_invalid(score)
    ax.imshow(scored, aspect="auto", interpolation="nearest", cmap=SCORE_CMAP,
              vmin=0, vmax=.65, rasterized=True)
    if full:
        ax.set_yticks([])
    else:
        ax.set_yticks(range(len(targets)), [r["gene"] for r in targets], fontsize=9)
    ax.set_xticks(range(len(tfs)),
                  [f'{r["gene"]} ({SHORT_LABELS[r["context"]]})' for r in tfs], rotation=90,
                  fontsize=5 if full else 8)
    ax.xaxis.tick_top()
    ax.tick_params(length=0, pad=1)
    # Each target gene is represented by a single row, even when scored in
    # more than one context.
    for spine in ax.spines.values():
        spine.set_visible(False)
    fig.subplots_adjust(left=.09 if full else .16, right=.89,
                        top=.83 if full else .78, bottom=.08)
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=Normalize(0,.65), cmap=SCORE_CMAP),
                      ax=ax, fraction=.025, pad=.02)
    cb.set_label("HEARGRN edge score (complete queries)")
    ax.legend(handles=[Patch(facecolor=STATUS_COLORS[0], label="Outside input"),
                       Patch(facecolor=STATUS_COLORS[1], label="Evidence incomplete")],
              loc="upper center", bbox_to_anchor=(.5,-.025), ncol=2, frameon=False, fontsize=8)
    name = f"{STUDY}_specific_tf_target_strength_full" if full else f"{STUDY}_specific_tf_target_strength"
    fig.savefig(OUT / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(OUT / f"{name}.png", dpi=140, bbox_inches="tight")
    panel = (f"{STUDY}_specific_tf_target_strength_full" if full else
             ("fig3c_tf_target_scores" if STUDY == "mouse" else "fig4c_tf_target_scores"))
    fig.savefig(PAPER_OUT / f"{panel}.pdf", bbox_inches="tight")
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    PAPER_OUT.mkdir(parents=True, exist_ok=True)
    ordered, motif_tfs, by_context = select()
    tf_columns = network_specific_tfs(motif_tfs, {r["gene"] for r in ordered["expressed_TF"]})
    targets = network_targets(tf_columns)
    targets, tf_columns, status, score, state = score_matrix(targets, tf_columns, by_context)
    plot_aligned_bubbles(tf_columns)
    plot_strength(targets, tf_columns, status, score, full=True)
    # For the manuscript, display each network-specific TF's strongest three
    # Supported targets. The untruncated matrix remains available.
    selected_rows = set()
    for j, tf in enumerate(tf_columns):
        candidate = [(i,score[i,j]) for i in range(len(targets))
                     if state[i,j]=="Supported"]
        selected_rows.update(i for i,_ in sorted(candidate,key=lambda x:(-x[1],targets[x[0]]["gene"]))[:3])
    keep_rows = sorted(selected_rows, key=lambda i:(
        int(np.nanargmax(score[i])), -float(np.nanmax(score[i])), targets[i]["gene"]))
    keep_cols = np.flatnonzero((state[keep_rows]=="Supported").any(axis=0))
    display_targets = {targets[i]["gene"] for i in keep_rows}
    display_tfs = {col["gene"] for col in tf_columns}
    tf_by_gene = {r["gene"]: r for r in ordered["expressed_TF"]}
    target_by_gene = {r["gene"]: r for r in ordered["differential_non_TF_target"]}
    filtered_ordered = {
        "expressed_TF": [tf_by_gene[col["gene"]] for col in tf_columns],
        "differential_non_TF_target": [target_by_gene[targets[i]["gene"]] for i in keep_rows],
    }
    if len(filtered_ordered["expressed_TF"]) != len(display_tfs):
        raise ValueError("Some scored display TFs lack discovery differential expression")
    if len(filtered_ordered["differential_non_TF_target"]) != len(display_targets):
        raise ValueError("Some scored display targets lack discovery differential expression")
    genes = {r["gene"] for role in filtered_ordered.values() for r in role}
    rows, z, expression_contexts = expression_matrix(filtered_ordered, expression(genes))
    plot_expression(rows, z, expression_contexts)
    plot_strength([targets[i] for i in keep_rows], [tf_columns[j] for j in keep_cols],
                  status[np.ix_(keep_rows, keep_cols)], score[np.ix_(keep_rows, keep_cols)])
    manifest = {
        "selection": "Discovery Welch BH q<0.05 and absolute mean log1p difference >=0.25; TF must exactly match JASPAR motif name; no top-N truncation" if STUDY == "human" else "Discovery Welch BH q<0.05 and mean log1p difference >=0.25; TF must exactly match JASPAR motif name; no top-N truncation",
        "expression_rows": len(rows), "unique_specific_tfs": len(filtered_ordered["expressed_TF"]),
        "all_discovery_specific_motif_tfs": len(ordered["expressed_TF"]),
        "unique_specific_targets": len(filtered_ordered["differential_non_TF_target"]),
        "all_discovery_specific_targets": len(ordered["differential_non_TF_target"]),
        "expression_display_filter": "Discovery-specific motif-matched TFs retained if selected as network-specific regulators in score heatmap; discovery-specific non-TF targets retained if among up to three highest-scoring Supported targets for each such TF",
        "expression_column_order": expression_contexts,
        "expression_column_mean_row_z": [float(z[:, j].mean()) for j in range(z.shape[1])],
        "expression_row_order": "By highest row z-score context, then descending highest row z-score; TF row labels dark blue and bold",
        "network_target_rows": len(targets), "context_specific_tf_columns": len(tf_columns),
        "strength_column_mean_complete_score": [float(np.nanmean(score[:, j])) for j in range(score.shape[1])],
        "strength_column_order": "Context order, then descending mean completed edge score within each context; display only",
        "network_tf_selection": [{"context":r["context"],"gene":r["gene"],
                                  "supported_targets":r["supported_targets"],
                                  "target_share":r["target_share"]} for r in tf_columns],
        "strength_shape": list(status.shape),
        "paper_strength_shape": [len(keep_rows), len(keep_cols)],
        "paper_selection": "Up to three highest-scoring Supported target genes per network-specific TF; full matrix untruncated in CSV/PDF",
        "strength_row_order": "By strongest completed edge score column, then descending strongest score within column; display only",
        "strength_status_cells": {name:int((status==n).sum()) for n,name in enumerate(("outside_input","evidence_incomplete","evidence_complete"))},
        "supported_scored_cells": int(((status==2)&(state=="Supported")).sum()),
        "interpretation": "Score is internal exploratory edge strength, not causal effect. Unqueried pairs are NA, not zero.",
    }
    (OUT / f"{STUDY}_full_matrix_manifest.json").write_text(json.dumps(manifest,indent=2),encoding="utf-8")
    print(json.dumps(manifest,indent=2))


if __name__ == "__main__":
    main()
