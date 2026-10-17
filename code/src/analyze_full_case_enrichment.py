"""Exploratory GO:BP/KEGG of full-input case GRN Supported targets."""
from __future__ import annotations

import argparse
import gzip
import json
import time
import urllib.request
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib as mpl
import numpy as np
import pandas as pd

from audit_case_candidate_scope import OUT as AUDIT_ROOT
from run_case_full_candidates import ROOT
from mouse_figure3_palette import SCORE_COLORS, ENRICHMENT_OUTLINE


TAG = "full_input_screen64_budget1000"
DEST = ROOT / TAG / "enrichment"
PAPER_OUT = Path(__file__).resolve().parents[1] / "paper_result"
API = "https://biit.cs.ut.ee/gprofiler/api/gost/profile/"


def slug(value: str) -> str:
    return value.replace(" ", "_").replace("-", "_")


def query(study: str, context: str, genes: list[str], background: list[str]) -> dict:
    cache = DEST / "raw" / f"{study}_{slug(context)}.json.gz"
    cache.parent.mkdir(parents=True, exist_ok=True)
    manifest = DEST / f"{study}_manifest.json"
    previous = (json.loads(manifest.read_text(encoding="utf-8"))
                if manifest.exists() else {}).get("contexts", {}).get(context, {})
    same_query = (previous.get("query_genes") == sorted(set(genes))
                  and previous.get("background_genes") == sorted(set(background)))
    if cache.exists() and same_query:
        with gzip.open(cache,"rt",encoding="utf-8") as file:
            return json.load(file)
    try:
        import truststore
        truststore.inject_into_ssl()
    except ImportError:
        pass
    payload={"organism":"mmusculus" if study=="mouse" else "hsapiens",
             "query":sorted(set(genes)),"background":sorted(set(background)),
             "domain_scope":"custom","sources":["GO:BP","KEGG"],
             "significance_threshold_method":"fdr","user_threshold":.05,
             "all_results":True,"no_evidences":True}
    request=urllib.request.Request(API,data=json.dumps(payload).encode(),
        headers={"Content-Type":"application/json","User-Agent":"AbductGRN-full-case/1.0"})
    error=None
    for attempt in range(6):
        try:
            with urllib.request.urlopen(request,timeout=90) as response:
                data=json.load(response)
            with gzip.open(cache,"wt",encoding="utf-8") as file:
                json.dump(data,file)
            return data
        except Exception as exc:
            error=exc
            if attempt<5:time.sleep(min(30,5*(attempt+1)))
    raise RuntimeError(f"Enrichment API failed for {study}/{context}: {error}")


def analyze(study: str) -> dict:
    contexts=json.loads((AUDIT_ROOT/f"{study}_summary.json").read_text(encoding="utf-8"))["source_contexts"]
    candidates=pd.read_csv(AUDIT_ROOT/f"{study}_candidate_genes.csv")
    rows=[]
    summary={"study":study,"query_definition":"Distinct target genes of Supported full-input GRN edges",
             "background_definition":"All modeled differential-expression candidate targets in the same context",
             "fdr_scope":"g:Profiler per context query; cross-context discovery remains exploratory",
             "contexts":{},"data_version":None}
    for context in contexts:
        folder=ROOT/study/slug(context)/TAG
        status=json.loads((folder/"run_status.json").read_text(encoding="utf-8"))
        if status["status"]!="complete":raise RuntimeError(f"{study}/{context} incomplete")
        background=sorted(candidates.loc[candidates.context.eq(context)&
                                         candidates.role.eq("differential_non_TF_target"),"gene"].unique())
        selected=set()
        for chunk in pd.read_csv(folder/"predicted_edges.csv",usecols=["target","state"],chunksize=100000):
            selected.update(chunk.loc[chunk.state.eq("Supported"),"target"])
        if not selected.issubset(background):raise AssertionError("Query outside modeled targets")
        response=query(study,context,sorted(selected),background)
        terms=[r for r in response.get("result",[]) if r.get("source") in {"GO:BP","KEGG"}]
        summary["data_version"]=response.get("meta",{}).get("version",summary["data_version"])
        summary["contexts"][context]={"query_size":len(selected),"background_size":len(background),
            "query_genes":sorted(selected),"background_genes":background,
            "GO_BP_significant":sum(r.get("significant",False) and r["source"]=="GO:BP" for r in terms),
            "KEGG_significant":sum(r.get("significant",False) and r["source"]=="KEGG" for r in terms)}
        for r in terms:
            rows.append({"study":study,"context":context,"source":r["source"],
                         "term_id":r.get("native"),"term_name":r.get("name"),
                         "adjusted_p":r.get("p_value"),"significant":r.get("significant"),
                         "overlap":r.get("intersection_size"),
                         "query_size_mapped":r.get("query_size"),
                         "term_size_in_background":r.get("term_size"),
                         "effective_background":r.get("effective_domain_size")})
    table=pd.DataFrame(rows).sort_values(["context","source","adjusted_p"])
    table.to_csv(DEST/f"{study}_all_terms.csv",index=False)
    table.loc[table.significant].to_csv(DEST/f"{study}_significant_terms.csv",index=False)
    (DEST/f"{study}_manifest.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    plot(study,contexts,table)
    return summary


def plot(study: str,contexts: list[str],table: pd.DataFrame) -> None:
    data=table.loc[table.overlap.ge(2)&table.adjusted_p.notna()
                   &~table.term_name.str.contains("root term",case=False,na=False)].copy()
    data["strength"]=-np.log10(data.adjusted_p.clip(lower=np.finfo(float).tiny))
    case_cmap=mpl.colors.LinearSegmentedColormap.from_list(
        "case_enrichment",SCORE_COLORS)
    for source,cmap,suffix in (("GO:BP","YlGn","go_bp"),("KEGG","YlOrRd","kegg")):
        if study in {"mouse","human"}:cmap=case_cmap
        fig,ax=plt.subplots(figsize=(6.6,4.0),layout="constrained")
        frame=data.loc[data.source.eq(source)]
        # Select leading terms within each context, so a context with a valid
        # query is not hidden by stronger terms from the other contexts.
        # The FDR and significance flag still come from the original query.
        selected=[]
        for context in contexts:
            context_rows=(frame.loc[frame.context.eq(context)]
                          .sort_values(["adjusted_p","overlap","term_id"],
                                       ascending=[True,False,True])
                          .head(3))
            for term in context_rows.term_id:
                if term not in selected:
                    selected.append(term)
        terms=selected[::-1]
        names=(frame.drop_duplicates("term_id")
               .set_index("term_id").term_name.to_dict())
        vmax=max(1.0,float(frame.loc[frame.term_id.isin(terms),"strength"].max()))
        norm=mpl.colors.Normalize(0,vmax)
        for y,term in enumerate(terms):
            for x,context in enumerate(contexts):
                match=frame.loc[frame.term_id.eq(term)&frame.context.eq(context)]
                if match.empty:continue
                r=match.iloc[0]
                ax.scatter(x,y,s=28+12*float(r.overlap),c=[r.strength],cmap=cmap,norm=norm,
                           edgecolors=ENRICHMENT_OUTLINE if bool(r.significant) and study in {"mouse","human"} else ("#203b45" if bool(r.significant) else "#87989b"),
                           linewidths=1.4 if bool(r.significant) else .5,zorder=3)
        ax.set_yticks(range(len(terms)),[names[t][:32] for t in terms],fontsize=10)
        ax.set_xticks(range(len(contexts)),contexts,fontsize=10,rotation=30,ha="right")
        ax.set_xlim(-.45,len(contexts)-.55)
        ax.set_ylim(-.5,len(terms)-.5)
        ax.grid(color="#e6edf0",linewidth=.7)
        ax.set_axisbelow(True)
        bar=fig.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cmap),ax=ax,shrink=.8,pad=.02)
        bar.set_label(r"$-\log_{10}$(FDR-adjusted $P$)",fontsize=10)
        for n in (2,5,10):ax.scatter([],[],s=28+12*n,c="#d5dadd",edgecolors="#87989b",label=str(n))
        ax.legend(title="Overlap genes",loc="upper center",bbox_to_anchor=(.5,-.15),
                  frameon=False,fontsize=8,ncol=3,title_fontsize=8)
        fig.savefig(DEST/f"{study}_{suffix}.pdf",bbox_inches="tight")
        fig.savefig(DEST/f"{study}_{suffix}.png",dpi=200,bbox_inches="tight")
        PAPER_OUT.mkdir(parents=True,exist_ok=True)
        panel = f"fig{3 if study == 'mouse' else 4}{'e' if suffix == 'go_bp' else 'f'}_{suffix}"
        fig.savefig(PAPER_OUT/f"{panel}.pdf",bbox_inches="tight")
        plt.close(fig)


def main(choice: str = "both") -> None:
    DEST.mkdir(parents=True,exist_ok=True)
    studies=("mouse","human") if choice=="both" else (choice,)
    result={study:analyze(study) for study in studies}
    if choice=="both":
        (DEST/"summary.json").write_text(json.dumps(result,indent=2),encoding="utf-8")
    print({study:{c:(r["query_size"],r["GO_BP_significant"],r["KEGG_significant"])
                  for c,r in info["contexts"].items()} for study,info in result.items()})


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--study",choices=("mouse","human","both"),default="both",
                        help="Run fresh enrichment analysis for only this study")
    parser.add_argument("--plot-existing",choices=("mouse","human"),
                        help="Redraw figures from saved enrichment results without rerunning analysis")
    args=parser.parse_args()
    if args.plot_existing:
        if args.study != "both":
            parser.error("Use either --study for analysis or --plot-existing for redraw")
        study=args.plot_existing
        contexts=list(json.loads((DEST/f"{study}_manifest.json").read_text(encoding="utf-8"))["contexts"])
        plot(study,contexts,pd.read_csv(DEST/f"{study}_all_terms.csv"))
    else:
        main(args.study)
