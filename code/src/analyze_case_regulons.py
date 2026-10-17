"""TF target-count and GO/KEGG analysis for non-BMMC case networks.

Run after case_study_non_bmmc.py. The modeled non-TF targets are the
statistical background for each study's enrichment analysis.
"""
from __future__ import annotations

import gzip
import json
import math
import time
import urllib.request
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd


ROOT = Path("result/independent_case_studies_2026-10-07_150target")
API = "https://biit.cs.ut.ee/gprofiler/api/gost/profile/"
GROUPS = {
    "mouse": {"mHSC-E": "mHSC-E", "mHSC-GM": "mHSC-GM", "mHSC-L": "mHSC-L"},
    "human": {"0-24 h": "hESC_0_24_h", "36 h": "hESC_36_h", "72-96 h": "hESC_72_96_h"},
}
COLORS = LinearSegmentedColormap.from_list("light_regulon", ["#e9f0f4", "#bfd9e5", "#f0b9c8", "#c45d86"])


def edges(folder: str) -> pd.DataFrame:
    return pd.read_csv(ROOT / folder / "predicted_edges.csv")


def target_counts(study: str, groups: dict[str, str]) -> tuple[pd.DataFrame, dict[str, set[tuple[str,str]]]]:
    tables = {name: edges(folder) for name, folder in groups.items()}
    tf = sorted(tables[next(iter(groups))].regulator.unique())
    targets = sorted(tables[next(iter(groups))].target.unique())
    assert all(set(d.regulator) == set(tf) and set(d.target) == set(targets) for d in tables.values())
    supported = {name: set(map(tuple, d.loc[d.state.eq("Supported"), ["regulator", "target"]].values))
                 for name, d in tables.items()}
    rows = []
    for regulator in tf:
        counts = np.array([sum(k == regulator for k,g in supported[name]) for name in groups], dtype=int)
        shares = counts / counts.sum() if counts.sum() else np.zeros(len(counts))
        positive = shares[shares > 0]
        entropy_specificity = float(1 + np.sum(positive*np.log(positive))/np.log(len(groups))) if len(positive) else 0.0
        for (name,_), count, share in zip(groups.items(), counts, shares):
            rows.append({"study":study,"context":name,"regulator":regulator,
                         "target_count":int(count),"target_share":float(share),
                         "entropy_specificity":entropy_specificity,
                         "candidate_target_universe":len(targets)})
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / f"{study}_tf_target_counts.csv", index=False)
    return out,supported


def bubble_chart(study: str, counts: pd.DataFrame, contexts: list[str]) -> None:
    tf = sorted(counts.regulator.unique(), key=lambda k:(-counts.loc[counts.regulator.eq(k),"target_count"].max(),k))
    fig,ax=plt.subplots(figsize=(7.2, max(4.5,.43*len(tf)+1.5)),layout="constrained")
    for j,regulator in enumerate(tf):
        for i,context in enumerate(contexts):
            row=counts.loc[counts.regulator.eq(regulator)&counts.context.eq(context)].iloc[0]
            n=int(row.target_count)
            if n:
                ax.scatter(i,j,s=25+5*n,c=[row.target_share],cmap="PuRd",vmin=0,vmax=1,
                           edgecolors="#586a78",linewidths=.45)
                ax.text(i,j,str(n),ha="center",va="center",fontsize=7,
                        color="white" if row.target_share>.55 else "#253746")
            else:
                ax.scatter(i,j,s=25,c="#e9f0f4",edgecolors="#586a78",linewidths=.45)
                ax.text(i,j,"0",ha="center",va="center",fontsize=7,color="#253746")
    ax.set_xticks(range(len(contexts)),contexts)
    ax.set_yticks(range(len(tf)),tf)
    ax.invert_yaxis()
    ax.set_xlim(-.65,len(contexts)-.35)
    ax.set_ylim(len(tf)-.5,-.5)
    ax.set_title(f"{study.upper()}: inferred TF target counts")
    ax.grid(axis="x",color="#dce5eb",zorder=0)
    ax.set_axisbelow(True)
    import matplotlib as mpl
    norm=mpl.colors.Normalize(0,1)
    sm=mpl.cm.ScalarMappable(norm=norm,cmap="PuRd")
    fig.colorbar(sm,ax=ax,label="Share of this TF's targets across contexts",shrink=.75)
    for n in (20,50,100,150):
        ax.scatter([],[],s=25+5*n,c="#d897ae",edgecolors="#586a78",label=str(n))
    ax.legend(title="Target count",loc="upper left",bbox_to_anchor=(1.02,.20),frameon=False,fontsize=8)
    fig.savefig(ROOT/f"{study}_tf_target_bubbles.pdf")
    fig.savefig(ROOT/f"{study}_tf_target_bubbles.png",dpi=180)
    plt.close(fig)


def combined_bubble_chart(counts_by_study: dict[str,pd.DataFrame]) -> None:
    """Compact two-study panel for the manuscript page."""
    import matplotlib as mpl
    fig,axes=plt.subplots(1,2,figsize=(10.5,5.4),layout="constrained",gridspec_kw={"wspace":.12})
    for ax,(study,groups) in zip(axes,GROUPS.items()):
        counts=counts_by_study[study]
        contexts=list(groups)
        tf=sorted(counts.regulator.unique(),key=lambda k:(-counts.loc[counts.regulator.eq(k),"target_count"].max(),k))
        for j,regulator in enumerate(tf):
            for i,context in enumerate(contexts):
                row=counts.loc[counts.regulator.eq(regulator)&counts.context.eq(context)].iloc[0]
                n=int(row.target_count)
                ax.scatter(i,j,s=25+5*n,c=[row.target_share] if n else [0],
                           cmap="PuRd",vmin=0,vmax=1,edgecolors="#586a78",linewidths=.5)
                ax.text(i,j,str(n),ha="center",va="center",fontsize=10,
                        color="white" if row.target_share>.55 and n else "#253746")
        ax.set_xticks(range(3),contexts,fontsize=11)
        ax.set_yticks(range(len(tf)),tf,fontsize=11)
        ax.set_xlim(-.55,2.55)
        ax.set_ylim(len(tf)-.5,-.5)
        ax.grid(axis="x",color="#dce5eb")
        ax.set_axisbelow(True)
        ax.set_title("Mouse HSPC" if study=="mouse" else "hESC differentiation",fontsize=12)
    sm=mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(0,1),cmap="PuRd")
    fig.colorbar(sm,ax=axes.ravel().tolist(),label="TF target share across contexts",shrink=.72,pad=.02)
    for n in (20,50,100,150):
        axes[1].scatter([],[],s=25+5*n,c="#d897ae",edgecolors="#586a78",label=str(n))
    axes[1].legend(title="Targets",loc="upper left",bbox_to_anchor=(1.02,.33),
                   frameon=False,fontsize=9)
    fig.savefig(ROOT/"tf_target_bubbles_combined.pdf")
    fig.savefig(ROOT/"tf_target_bubbles_combined.png",dpi=180)
    plt.close(fig)


def api_query(study: str, name: str, genes: list[str], background: list[str]) -> dict:
    dest=ROOT/"enrichment_raw"/f"{study}_{name}.json.gz"
    dest.parent.mkdir(exist_ok=True)
    if dest.exists():
        with gzip.open(dest,"rt",encoding="utf-8") as f:return json.load(f)
    try:
        import truststore
        truststore.inject_into_ssl()
    except ImportError:
        pass
    payload={"organism":"mmusculus" if study=="mouse" else "hsapiens",
             "query":sorted(set(genes)),"background":background,"domain_scope":"custom",
             "sources":["GO:BP","KEGG"],"significance_threshold_method":"fdr",
             "user_threshold":.05,"all_results":True,"no_evidences":True}
    request=urllib.request.Request(API,data=json.dumps(payload).encode(),
               headers={"Content-Type":"application/json","User-Agent":"AbductGRN-case-analysis/1.0"})
    error=None
    for attempt in range(3):
        try:
            with urllib.request.urlopen(request,timeout=75) as response:
                result=json.load(response)
            with gzip.open(dest,"wt",encoding="utf-8") as f:json.dump(result,f)
            return result
        except Exception as exc:
            error=exc
            if attempt<2:time.sleep(3*(attempt+1))
    raise RuntimeError(f"g:Profiler query failed for {study}/{name}: {error}")


def enrichment(study: str, groups: dict[str,str],supported: dict[str,set[tuple[str,str]]]) -> dict:
    first=edges(next(iter(groups.values())))
    background=sorted(first.target.unique())
    queries={}
    for name in groups:
        others=set.union(*(supported[o] for o in groups if o!=name))
        exclusive=supported[name]-others
        # The query is the target union of context-exclusive supported pairs.
        queries[name]=sorted({g for k,g in exclusive})
    rows=[]
    metadata={"organism":"mmusculus" if study=="mouse" else "hsapiens",
              "background":background,"background_size":len(background),
              "query_definition":"Targets of Supported TF-target pairs present only in this context among three fitted networks",
              "fdr_scope":"g:Profiler GO:BP and KEGG terms within each context query; six context queries are exploratory",
              "api":API,"queries":{},"data_version":None}
    for name,genes in queries.items():
        response=api_query(study,name.replace(" ","_").replace("-","_"),genes,background)
        meta=response.get("meta",{})
        metadata["data_version"]=meta.get("version",metadata["data_version"])
        results=response.get("result",[])
        metadata["queries"][name]={"genes":genes,"query_size":len(genes),
                                   "returned_terms":len(results),
                                   "significant_GO_BP":sum(r.get("significant",False) and r.get("source")=="GO:BP" for r in results),
                                   "significant_KEGG":sum(r.get("significant",False) and r.get("source")=="KEGG" for r in results)}
        for term in results:
            if term.get("source") not in {"GO:BP","KEGG"}:continue
            rows.append({"study":study,"context":name,"source":term.get("source"),
                         "term_id":term.get("native"),"term_name":term.get("name"),
                         "adjusted_p":term.get("p_value"),"significant":term.get("significant"),
                         "overlap":term.get("intersection_size"),"query_size_mapped":term.get("query_size"),
                         "term_size_in_background":term.get("term_size"),
                         "effective_background":term.get("effective_domain_size")})
    table=pd.DataFrame(rows)
    table.sort_values(["context","source","adjusted_p"],inplace=True)
    table.to_csv(ROOT/f"{study}_go_kegg_all_terms.csv",index=False)
    table.loc[table.significant].to_csv(ROOT/f"{study}_go_kegg_significant.csv",index=False)
    (ROOT/f"{study}_enrichment_manifest.json").write_text(json.dumps(metadata,indent=2),encoding="utf-8")
    return metadata


def marker_regulon_enrichment(study: str, groups: dict[str,str],
                              counts: pd.DataFrame,
                              supported: dict[str,set[tuple[str,str]]]) -> dict:
    """Exploratory GO/KEGG for the top TF program in each context."""
    background=sorted(edges(next(iter(groups.values()))).target.unique())
    manifest={"definition":"TF chosen per context by max target_count * target_share; query contains its Supported targets exclusive to this context",
              "background":background,"queries":{}}
    rows=[]
    for context in groups:
        ranked=counts.loc[counts.context.eq(context)].copy()
        ranked["marker_score"]=ranked.target_count*ranked.target_share
        ranked=ranked.sort_values(["marker_score","regulator"],ascending=[False,True])
        regulator=str(ranked.iloc[0].regulator)
        exclusive=supported[context]-set.union(*(supported[o] for o in groups if o!=context))
        query=sorted(g for k,g in exclusive if k==regulator)
        response=api_query(study,"marker_"+context.replace(" ","_").replace("-","_"),query,background)
        result=response.get("result",[])
        manifest["queries"][context]={"regulator":regulator,"genes":query,"size":len(query),
            "GO_BP_significant":sum(r.get("significant",False) and r.get("source")=="GO:BP" for r in result),
            "KEGG_significant":sum(r.get("significant",False) and r.get("source")=="KEGG" for r in result)}
        for term in result:
            if term.get("source") not in {"GO:BP","KEGG"}:continue
            rows.append({"study":study,"context":context,"regulator":regulator,
                        "source":term["source"],"term_id":term["native"],"term_name":term["name"],
                        "adjusted_p":term["p_value"],"significant":term["significant"],
                        "overlap":term["intersection_size"],"query_size_mapped":term["query_size"],
                        "effective_background":term["effective_domain_size"]})
    table=pd.DataFrame(rows).sort_values(["context","adjusted_p"])
    table.to_csv(ROOT/f"{study}_marker_regulon_go_kegg_all_terms.csv",index=False)
    table.loc[table.significant].to_csv(ROOT/f"{study}_marker_regulon_go_kegg_significant.csv",index=False)
    (ROOT/f"{study}_marker_regulon_enrichment_manifest.json").write_text(json.dumps(manifest,indent=2),encoding="utf-8")
    return manifest


def top_network_targets_enrichment(study: str, groups: dict[str,str]) -> dict:
    """Fixed-size, network-derived exploratory query for each context."""
    background=sorted(edges(next(iter(groups.values()))).target.unique())
    rows=[]
    selected=[]
    manifest={"definition":"Top 50 distinct targets ranked by their maximum Supported edge score within each context; gene-name ascending breaks ties",
              "background":background,"background_size":len(background),
              "fdr_scope":"GO:BP and KEGG within each context query; six queries are exploratory",
              "queries":{},"api":API,"data_version":None}
    for context,folder in groups.items():
        frame=edges(folder)
        ranked=(frame.loc[frame.state.eq("Supported")]
                .groupby("target",as_index=False).score.max()
                .sort_values(["score","target"],ascending=[False,True]).head(50))
        genes=ranked.target.tolist()
        assert len(genes)==50 and len(background)==150
        selected.extend({"study":study,"context":context,"rank":i,
                         "target":r.target,"max_supported_score":r.score}
                        for i,r in enumerate(ranked.itertuples(index=False),1))
        response=api_query(study,"network_top50_"+context.replace(" ","_").replace("-","_"),genes,background)
        results=[r for r in response.get("result",[]) if r.get("source") in {"GO:BP","KEGG"}]
        manifest["data_version"]=response.get("meta",{}).get("version",manifest["data_version"])
        manifest["queries"][context]={"genes":genes,"size":len(genes),
            "GO_BP_significant":sum(r.get("significant",False) and r["source"]=="GO:BP" for r in results),
            "KEGG_significant":sum(r.get("significant",False) and r["source"]=="KEGG" for r in results)}
        for r in results:
            rows.append({"study":study,"context":context,"source":r["source"],
                "term_id":r.get("native"),"term_name":r.get("name"),
                "adjusted_p":r.get("p_value"),"significant":r.get("significant"),
                "overlap":r.get("intersection_size"),"query_size_mapped":r.get("query_size"),
                "term_size_in_background":r.get("term_size"),
                "effective_background":r.get("effective_domain_size")})
    table=pd.DataFrame(rows).sort_values(["context","source","adjusted_p"])
    table.to_csv(ROOT/f"{study}_network_top50_go_kegg_all_terms.csv",index=False)
    table.loc[table.significant].to_csv(ROOT/f"{study}_network_top50_go_kegg_significant.csv",index=False)
    pd.DataFrame(selected).to_csv(ROOT/f"{study}_network_top50_targets.csv",index=False)
    (ROOT/f"{study}_network_top50_enrichment_manifest.json").write_text(json.dumps(manifest,indent=2),encoding="utf-8")
    return manifest


def plot_network_top50_enrichment(study: str, groups: dict[str,str]) -> None:
    """GO/KEGG bubble panels for the fixed top-50 network target queries."""
    import matplotlib as mpl
    import textwrap
    table=pd.read_csv(ROOT/f"{study}_network_top50_go_kegg_all_terms.csv")
    # Display filter excludes ontology roots and very broad background terms.
    # It changes neither the submitted query nor the stored full enrichment tests.
    table=table.loc[table.overlap.ge(2)&table.term_size_in_background.le(30)
                    &table.adjusted_p.notna()
                    &~table.term_name.str.contains("root term",case=False,na=False)].copy()
    table["strength"]=-np.log10(table.adjusted_p.clip(lower=np.finfo(float).tiny))
    fig,axes=plt.subplots(1,2,figsize=(12.8,5.7),layout="constrained",
                           gridspec_kw={"wspace":.18})
    for ax,source,cmap,title in zip(axes,("GO:BP","KEGG"),("YlGn","YlOrRd"),
                                    ("GO Biological Process","KEGG Pathway")):
        data=table.loc[table.source.eq(source)].copy()
        best=(data.groupby("term_id",as_index=False)
              .agg(best_q=("adjusted_p","min"),name=("term_name","first"),
                   max_overlap=("overlap","max"))
              .sort_values(["best_q","max_overlap","term_id"],ascending=[True,False,True])
              .head(8))
        terms=best.term_id.tolist()[::-1]
        labels={r.term_id:r["name"] for _,r in best.iterrows()}
        ymax=max(1.,float(data.loc[data.term_id.isin(terms),"strength"].max()))
        norm=mpl.colors.Normalize(0,ymax)
        for y,term in enumerate(terms):
            for x,context in enumerate(groups):
                match=data.loc[data.term_id.eq(term)&data.context.eq(context)]
                if match.empty:continue
                row=match.iloc[0]
                ax.scatter(x,y,s=28+18*float(row.overlap),c=[row.strength],
                           cmap=cmap,norm=norm,edgecolors="#263d45" if bool(row.significant) else "#89999c",
                           linewidths=1.3 if bool(row.significant) else .55,zorder=3)
        ax.set_yticks(range(len(terms)),["\n".join(textwrap.wrap(labels[t],29)) for t in terms],fontsize=12)
        ax.set_xticks(range(len(groups)),list(groups),fontsize=12,rotation=38,ha="right")
        ax.set_xlim(-.45,len(groups)-.55)
        ax.set_ylim(-.5,len(terms)-.5)
        ax.set_title(title,fontsize=15,fontweight="bold",pad=10)
        ax.grid(axis="both",color="#e6edf0",linewidth=.7)
        ax.set_axisbelow(True)
        ax.spines[["top","right"]].set_visible(False)
        bar=fig.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cmap),ax=ax,
                         label=r"$-\log_{10}$(FDR-adjusted $P$)",shrink=.66,pad=.02)
        bar.ax.tick_params(labelsize=11)
        bar.set_label(r"$-\log_{10}$(FDR-adjusted $P$)",fontsize=12)
    for n in (2,5,10):
        axes[1].scatter([],[],s=28+18*n,c="#d4dadb",edgecolors="#89999c",label=str(n))
    axes[1].legend(title="Overlap genes",loc="upper left",bbox_to_anchor=(1.19,1.0),
                   frameon=False,fontsize=11,title_fontsize=11)
    fig.suptitle(("Mouse HSPC lineages" if study=="mouse" else "Human ESC differentiation")
                 + "  |  no term reaches FDR < 0.05",fontsize=15,fontweight="bold")
    fig.savefig(ROOT/f"{study}_network_top50_go_kegg_bubble.pdf",bbox_inches="tight")
    fig.savefig(ROOT/f"{study}_network_top50_go_kegg_bubble.png",dpi=220,bbox_inches="tight")
    plt.close(fig)


def panel_enrichment() -> dict:
    """Characterize the selected targets separately from inferred regulons."""
    from case_study_non_bmmc import read_matrix, tf_set, split_indices, SEED
    mouse={n:read_matrix(n) for n in ("mHSC-E","mHSC-GM","mHSC-L")}
    sets={n:set(df.columns) for n,df in mouse.items()}
    mgroups={n:df[[c for c in df.columns if sum(c in ids for ids in sets.values())==1]]
             for n,df in mouse.items()}
    human=read_matrix("hESC")
    hours={c:int(c.split("_")[1][:2]) for c in human.columns}
    hgroups={"0-24 h":human[[c for c,h in hours.items() if h in (0,12,24)]],
             "36 h":human[[c for c,h in hours.items() if h==36]],
             "72-96 h":human[[c for c,h in hours.items() if h in (72,96)]]}
    manifest=json.loads((ROOT/"manifest.json").read_text(encoding="utf-8"))
    summary={}
    for study,groups,species in (("mouse",mgroups,"mouse"),("human",hgroups,"human")):
        names=list(groups)
        genes=groups[names[0]].index
        variances=[]
        for name,df in groups.items():
            d,_=split_indices(df.shape[1],.6,SEED)
            variances.append(np.var(df.iloc[:,d].to_numpy(dtype=float),axis=1,ddof=1))
        eligible=(np.stack(variances)>.02).sum(axis=0)>=2
        tf=tf_set(species)
        background=sorted(g for j,g in enumerate(genes) if eligible[j] and g not in tf
                          and not g.startswith(("ERCC","MT-")))
        query=manifest[study]["panel"]["targets"]
        response=api_query(study,"selected_panel",query,background)
        results=response.get("result",[])
        rows=[{"study":study,"source":r["source"],"term_id":r["native"],
               "term_name":r["name"],"adjusted_p":r["p_value"],
               "significant":r["significant"],"overlap":r["intersection_size"],
               "query_size_mapped":r["query_size"],"effective_background":r["effective_domain_size"]}
              for r in results if r["source"] in {"GO:BP","KEGG"}]
        table=pd.DataFrame(rows).sort_values("adjusted_p")
        table.to_csv(ROOT/f"{study}_selected_panel_go_kegg_all_terms.csv",index=False)
        table.loc[table.significant].to_csv(ROOT/f"{study}_selected_panel_go_kegg_significant.csv",index=False)
        summary[study]={"eligible_background_size":len(background),"selected_targets":query,
                        "GO_BP_significant":sum(r["significant"] and r["source"]=="GO:BP" for r in results),
                        "KEGG_significant":sum(r["significant"] and r["source"]=="KEGG" for r in results),
                        "interpretation":"Panel characterization only; not evidence that inferred edges are enriched"}
    (ROOT/"selected_panel_enrichment_manifest.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    return summary


def recolor_edge_heatmaps() -> None:
    # The main case script uses the same palette when regenerated.
    for study,stem,title in (("mouse","mouse_edge_score_heatmap","Lineage-unique HSPC cells"),
                             ("human","hesc_edge_score_heatmap","hESC differentiation time windows")):
        tab=pd.read_csv(ROOT/f"{stem}.csv")
        contexts=list(GROUPS[study])
        chosen=[]
        for c in contexts:
            chosen.extend(tab.loc[(tab.top_context==c)&(tab.margin>0)].head(8).to_dict("records"))
        matrix=np.array([[r[f"score_{c}"] for c in contexts] for r in chosen])
        vmax=max(.01,float(np.quantile(matrix,.98)))
        fig,ax=plt.subplots(figsize=(6.3,max(5.0,.25*len(chosen)+1.4)),layout="constrained")
        im=ax.imshow(matrix,cmap=COLORS,vmin=0,vmax=vmax,aspect="auto")
        ax.set_xticks(range(len(contexts)),contexts,rotation=25,ha="right")
        ax.set_yticks(range(len(chosen)),[f'{r["regulator"]} → {r["target"]}' for r in chosen],fontsize=7)
        for j,row in enumerate(chosen):
            ax.text(contexts.index(row["top_context"]),j,"•",color="#223f64",ha="center",va="center",fontsize=9)
        ax.set_title(title)
        fig.colorbar(im,ax=ax,label="HEARGRN edge score",shrink=.65)
        fig.savefig(ROOT/f"{stem}.pdf")
        fig.savefig(ROOT/f"{stem}.png",dpi=180)
        plt.close(fig)


def main() -> None:
    recolor_edge_heatmaps()
    report={}
    counts_by_study={}
    for study,groups in GROUPS.items():
        counts,supported=target_counts(study,groups)
        counts_by_study[study]=counts
        bubble_chart(study,counts,list(groups))
        report[study]=enrichment(study,groups,supported)
        report[study]["marker_regulons"]=marker_regulon_enrichment(study,groups,counts,supported)["queries"]
        report[study]["network_top50"]=top_network_targets_enrichment(study,groups)["queries"]
        plot_network_top50_enrichment(study,groups)
    combined_bubble_chart(counts_by_study)
    report["selected_panel"]=panel_enrichment()
    (ROOT/"regulon_go_kegg_report.json").write_text(json.dumps(report,indent=2),encoding="utf-8")
    for study,info in report.items():
        if "queries" in info:
            print(study,{c:(v["query_size"],v["significant_GO_BP"],v["significant_KEGG"])
                         for c,v in info["queries"].items()})
        else:print("selected_panel",{c:(v["GO_BP_significant"],v["KEGG_significant"]) for c,v in info.items()})


if __name__=="__main__":main()
