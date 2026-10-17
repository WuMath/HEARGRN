"""Summarize completed full-input, budgeted case GRN runs without loading all pairs."""
from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

from audit_case_candidate_scope import OUT as AUDIT_ROOT
from run_case_full_candidates import ROOT


TAG = "full_input_screen64_budget1000"
PALETTE = LinearSegmentedColormap.from_list("edge", ["#e9f0f4", "#b9d7e5", "#f2c3cb", "#c45d86"])


def slug(value: str) -> str:
    return value.replace(" ", "_").replace("-", "_")


def summarize(study: str) -> dict:
    contexts = json.loads((AUDIT_ROOT / f"{study}_summary.json").read_text(encoding="utf-8"))["source_contexts"]
    output = ROOT / study / TAG
    output.mkdir(parents=True, exist_ok=True)
    tf_counts = []
    top_by_context = {}
    statuses = {}
    candidate_sets = {}
    for context in contexts:
        folder = ROOT / study / slug(context) / TAG
        status = json.loads((folder / "run_status.json").read_text(encoding="utf-8"))
        if status["status"] != "complete":
            raise RuntimeError(f"{study}/{context} not complete")
        statuses[context] = status
        candidates = pd.read_csv(AUDIT_ROOT / f"{study}_candidate_genes.csv")
        candidates = candidates.loc[candidates.context.eq(context)]
        candidate_sets[context] = (
            set(candidates.loc[candidates.role.eq("expressed_TF"), "gene"]),
            set(candidates.loc[candidates.role.eq("differential_non_TF_target"), "gene"]),
        )
        counts = Counter()
        supported_rows = []
        path = folder / "predicted_edges.csv"
        total = 0
        supported = 0
        tested_pairs = 0
        for chunk in pd.read_csv(path, chunksize=100000):
            total += len(chunk)
            tested_pairs += int((chunk.pred_gain.notna() & chunk.stability.notna()).sum())
            positive = chunk.loc[chunk.state.eq("Supported")]
            supported += len(positive)
            counts.update(positive.regulator)
            supported_rows.extend(positive[["regulator", "target", "score", "pred_gain",
                                            "stability", "cond_assoc"]].to_dict("records"))
        if total != status["candidate_pairs"] or supported != status["supported_edges"]:
            raise AssertionError(f"Incomplete or inconsistent output for {study}/{context}")
        status["tested_gene_pairs"] = tested_pairs
        top_by_context[context] = sorted(supported_rows,
                                         key=lambda r:(-r["score"],r["regulator"],r["target"]))[:50]
        for regulator in sorted(candidate_sets[context][0]):
            tf_counts.append({"study":study,"context":context,"regulator":regulator,
                              "supported_targets":counts[regulator],
                              "candidate_targets":status["targets"]})
    pd.DataFrame(tf_counts).to_csv(output / "tf_target_counts.csv",index=False)
    count_frame=pd.DataFrame(tf_counts)
    top_tfs=(count_frame.groupby("regulator").supported_targets.max()
             .sort_values(ascending=False).head(20).index.tolist())
    fig,ax=plt.subplots(figsize=(7.8,8.2),layout="constrained")
    for y,regulator in enumerate(top_tfs):
        sub=count_frame.loc[count_frame.regulator.eq(regulator)]
        total=sub.supported_targets.sum()
        for x,context in enumerate(contexts):
            match=sub.loc[sub.context.eq(context)]
            if match.empty:
                ax.scatter(x,y,s=36,c="#cfd7dc",marker="x",linewidths=.9)
                continue
            count=int(match.iloc[0].supported_targets)
            share=count/total if total else 0
            if count == 0:
                ax.scatter(x,y,s=22,facecolors="none",edgecolors="#b5c2c9",linewidths=.6)
                continue
            ax.scatter(x,y,s=35+4*count,c=[share],cmap="PuRd",vmin=0,vmax=1,
                       edgecolors="#586a78",linewidths=.6)
    ax.set_xticks(range(len(contexts)),contexts,fontsize=11)
    ax.set_yticks(range(len(top_tfs)),top_tfs,fontsize=10)
    ax.set_ylim(len(top_tfs)-.5,-.5)
    ax.set_xlim(-.5,len(contexts)-.5)
    ax.grid(axis="x",color="#e0e8ec")
    ax.set_axisbelow(True)
    fig.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(0,1),cmap="PuRd"),ax=ax,
                 label="Share of TF targets across contexts",shrink=.8)
    ax.legend(handles=[ax.scatter([],[],s=35+4*n,facecolors="#c5759f",edgecolors="#586a78",
                                  label=f"{n} targets") for n in (5,20,50)],
              loc="upper center",bbox_to_anchor=(.5,-.08),ncol=3,fontsize=8,frameon=False)
    fig.savefig(output / "tf_target_bubbles.pdf")
    fig.savefig(output / "tf_target_bubbles.png",dpi=200)
    plt.close(fig)
    pd.DataFrame([{"context":context,**row} for context,rows in top_by_context.items() for row in rows])\
        .to_csv(output / "top_supported_edges.csv",index=False)

    # Read the union of each context's ten highest scoring Supported edges.
    top_n = 10
    selected = {(r["regulator"],r["target"]) for rows in top_by_context.values() for r in rows[:top_n]}
    cross = {}
    for context in contexts:
        tf, targets = candidate_sets[context]
        expected = {pair for pair in selected if pair[0] in tf and pair[1] in targets}
        seen = set()
        path = ROOT / study / slug(context) / TAG / "predicted_edges.csv"
        for chunk in pd.read_csv(path, usecols=["regulator","target","score","state","pred_gain","stability"],chunksize=100000):
            matching = chunk.loc[[pair in expected for pair in zip(chunk.regulator,chunk.target)]]
            for row in matching.itertuples(index=False):
                key = (row.regulator,row.target)
                cross[(context,key)] = {"score":float(row.score),"state":row.state,
                                        "evidence_complete":bool(pd.notna(row.pred_gain) and pd.notna(row.stability))}
                seen.add(key)
        if seen != expected:
            raise AssertionError(f"Missing expected pair scores for {study}/{context}")
    rows=[]
    for k,g in sorted(selected):
        for context in contexts:
            item=cross.get((context,(k,g)))
            rows.append({"study":study,"regulator":k,"target":g,"context":context,
                         "input_pair":int(item is not None),
                         "evidence_complete":int(item["evidence_complete"]) if item else 0,
                         "score":item["score"] if item else np.nan,
                         "state":item["state"] if item else "OutsideInput"})
    cross_table=pd.DataFrame(rows)
    cross_table.to_csv(output / "cross_context_top_edge_scores.csv",index=False)
    # Preserve context order while showing any shared edge only once.
    shown=[]
    seen_pairs=set()
    for context in contexts:
        for row in top_by_context[context][:top_n]:
            pair=(row["regulator"],row["target"])
            if pair not in seen_pairs:
                shown.append(pair)
                seen_pairs.add(pair)
    selected_contexts={context:{(r["regulator"],r["target"]) for r in top_by_context[context][:top_n]}
                       for context in contexts}
    matrix=np.full((len(shown),len(contexts)),np.nan)
    coverage=np.zeros((len(shown),len(contexts)),dtype=int)
    for i,(k,g) in enumerate(shown):
        for j,context in enumerate(contexts):
            item=cross.get((context,(k,g)))
            if item is not None:
                coverage[i,j]=1
                if item["evidence_complete"]:matrix[i,j]=item["score"]
    masked=np.ma.masked_invalid(matrix)
    cmap=PALETTE.copy()
    cmap.set_bad((0,0,0,0))
    fig,ax=plt.subplots(figsize=(8.2,max(5.5,.29*len(shown)+1.8)),layout="constrained")
    vmax=max(.01,float(np.nanquantile(matrix,.98)))
    ax.imshow(coverage,cmap=ListedColormap(["#cfd7dc","#f5eddf"]),vmin=0,vmax=1,aspect="auto")
    im=ax.imshow(masked,cmap=cmap,vmin=0,vmax=vmax,aspect="auto")
    ax.set_xticks(range(len(contexts)),contexts,rotation=30,ha="right")
    ax.set_yticks(range(len(shown)),[f"{k} → {g}" for k,g in shown],fontsize=8)
    for i,pair in enumerate(shown):
        for context in contexts:
            if pair in selected_contexts[context]:
                ax.text(contexts.index(context),i,"•",color="#253d61",ha="center",va="center",fontsize=10)
    fig.colorbar(im,ax=ax,label="Evidence score (complete queries only)",shrink=.75)
    ax.legend(handles=[Patch(facecolor="#cfd7dc",label="Outside input"),
                       Patch(facecolor="#f5eddf",label="Input, evidence incomplete")],
              loc="upper center",bbox_to_anchor=(.5,-.15),ncol=2,fontsize=7,frameon=False)
    fig.savefig(output / "top_edge_heatmap.pdf")
    fig.savefig(output / "top_edge_heatmap.png",dpi=200)
    plt.close(fig)
    summary={"study":study,"configuration_tag":TAG,
             "contexts":{context:{"tfs":status["tfs"],"targets":status["targets"],
                                  "candidate_pairs":status["candidate_pairs"],
                                  "candidate_edges":status["candidate_edges"],
                                  "tested_gene_pairs":status["tested_gene_pairs"],
                                  "supported_edges":status["supported_edges"],
                                  "evidence_queries":status["evidence_queries"],
                                  "wall_seconds":status["wall_seconds"]}
                         for context,status in statuses.items()},
             "interpretation":"Exploratory RNA-only predictions; zero score on unqueried pairs is not evidence of absent regulation. No independent edge truth or causal validation."}
    (output / "summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    return summary


def main() -> None:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study",choices=("mouse","human","both"),default="both")
    choice=parser.parse_args().study
    studies=("mouse","human") if choice=="both" else (choice,)
    all_studies={study:summarize(study) for study in studies}
    if choice=="both":
        (ROOT / f"{TAG}_summary.json").write_text(json.dumps(all_studies,indent=2),encoding="utf-8")
    print(json.dumps(all_studies,indent=2))


if __name__=="__main__":main()
