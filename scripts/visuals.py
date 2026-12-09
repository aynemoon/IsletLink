"""Generate summary panels and the standalone dashboard from aggregate tables."""
from pathlib import Path
from html import escape
import json
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
T=Path("results/tables");F=Path("results/figures")
from matplotlib.patches import FancyBboxPatch

def export(fig,name):
    for suffix in ("png","svg","pdf"): fig.savefig(F/f"{name}.{suffix}",bbox_inches="tight",dpi=160)
    plt.close(fig)

def visuals():
    candidates=pd.read_csv("configs/candidates.tsv",sep="\t").gene.to_list()
    exp=pd.concat([pd.read_csv(p,sep="\t") for p in sorted(T.glob("expression_*.tsv"))])
    exp=exp[exp.gene.isin(candidates)]
    fig,axes=plt.subplots(1,2,figsize=(9,4.2),layout="constrained")
    for ax,(cohort,d) in zip(axes,exp.groupby("cohort")):
        d=d[d.cell_type.isin(["alpha","beta","delta","gamma"])]
        for row in d.itertuples():
            dots=ax.scatter(candidates.index(row.gene),["alpha","beta","delta","gamma"].index(row.cell_type),s=12+250*row.mean_donor_detected,c=[row.mean_donor_log1p],cmap="viridis",vmin=0,vmax=3)
        ax.set(xticks=range(4),xticklabels=candidates,yticks=range(4),yticklabels=["alpha","beta","delta","gamma"],xlim=(-.5,3.5),ylim=(-.5,3.5),title=cohort)
    fig.colorbar(dots,ax=axes,label="Donor-balanced log1p expression")
    export(fig,"candidate_expression")
    p=pd.read_csv(T/"pathways.tsv",sep="\t").head(6).iloc[::-1]
    fig,ax=plt.subplots(figsize=(9,4.7))
    import textwrap
    labels=['\n'.join(textwrap.wrap(x.removeprefix('REACTOME_').replace('_',' ').lower(),40)) for x in p.term]
    ax.barh(labels,-np.log10(p.p),color="#438587")
    ax.set(title="Reactome overrepresentation in the published T2D gene set",xlabel="−log10(nominal p) · no pathway passed 5% FDR")
    export(fig,"pathway_enrichment")
    scores=pd.read_csv(T/"benchmark.tsv",sep="\t")
    rho=scores.query("comparison=='cross-cohort' and method=='scDRS_1000'").iloc[0].rho
    abstract,ax=plt.subplots(figsize=(10,3.4));ax.axis("off")
    for x,title,body,color in [(0.01,"Genotype agreement","89 people\n34,348 QC variants\nZero dosage discrepancies","#d8eeeb"),(.345,"Pancreatic expression","3,301 cells · two cohorts\nFour candidate genes highest\nin beta among shared types","#e8e9f4"),(.68,"GWAS programs",f"scDRS rank correlation {rho:.2f}\nNo cell type passed 5% FDR\nwith scDRS or seismic","#f3e8d9")]:
        ax.add_patch(FancyBboxPatch((x,.22),.30,.65,boxstyle="round,pad=0.008",facecolor=color,edgecolor="none",transform=ax.transAxes))
        ax.text(x+.016,.72,title,transform=ax.transAxes,fontsize=14,weight="bold")
        ax.text(x+.016,.59,body,transform=ax.transAxes,fontsize=11,va="top",linespacing=1.6)
    ax.text(.01,.05,"IsletLink    |    Evidence across independent data modalities",transform=ax.transAxes,color="#42555a")
    export(abstract,"graphical_abstract")
    fig,axes=plt.subplots(1,2,figsize=(10,4.7),layout="constrained")
    for ax,cohort in zip(axes,("Segerstolpe","Xin")):
        d=pd.read_csv(T/f"scores_{cohort}.tsv",sep="\t").sort_values("scDRS_1000")
        ax.hlines(d.cell_type,d.loo_low,d.loo_high,color="#287b76",lw=3)
        ax.scatter(d.scDRS_1000,d.cell_type,s=13,color="#152b37")
        ax.axvline(0,color="gray",lw=.6)
        ax.set(title=cohort,xlabel="Leave-one-donor-out range of mean scDRS")
    export(fig,"sensitivity")
    caps={
    "sensitivity":"Range of the mean score after removing one donor at a time.",
    "genetics_qq":"Observed versus expected association probabilities before and after PC1 adjustment.",
    "genetics_cellink_agreement":"PLINK and cellink additive linear model agreement on fully called variants.",
    "genetics_pca":"Population structure in the coursework sample, using marker-window pruning.",
    "genetics_marker_scan":"Case–control association by instructional marker order.",
    "umap_Segerstolpe":"Segerstolpe cell-type annotations on a cohort-specific UMAP.",
    "umap_Xin":"Xin endocrine cells after donor-overlap screening.",
    "score_umaps":"Cell-level T2D scDRS on the same within-cohort embeddings.",
    "disease_relevance":"Donor-balanced means and 95% donor-bootstrap intervals.",
    "method_agreement":"Spearman correlation across four shared endocrine types, by scoring method.",
    "donor_variation":"Each dot is the mean for one donor within one cell type.",
    "candidate_expression":"Dot area reflects detection frequency; color reflects mean donor-level log expression.",
    "pathway_enrichment":"Six most nominally enriched Reactome pathways. All adjusted q-values exceed 0.05."}
    def cards(keys):
        return ''.join(f'<figure><a href="results/figures/{k}.pdf"><img loading="lazy" src="results/figures/{k}.png" alt="{caps[k]}"></a><figcaption>{caps[k]}</figcaption></figure>' for k in keys)
    html=Path("templates/dashboard.html").read_text()
    finding="All four prespecified genes had their highest mean expression in beta cells among the four shared endocrine types in both cohorts. In contrast, the full T2D genetic program showed weak cross-cohort rank agreement (scDRS ρ = 0.40, exact p = 0.75). No cell type met the 5% FDR threshold using either scDRS or seismic."
    html=html.replace("FINDING",finding).replace("GENETIC_FIGS",cards([k for k in caps if k.startswith("genetics_")])).replace("CELL_FIGS",cards([k for k in caps if not k.startswith("genetics_")])).replace("GENES",exp.to_json(orient="records"))
    paths=sorted(T.glob("*"))+sorted(F.glob("*.svg"))+sorted(Path("results/networks").glob("*.tsv"))
    html=html.replace("DOWNLOADS","<ul>"+''.join(f'<li><a href="{p}">{escape(p.name)}</a></li>' for p in paths)+"</ul>")
    Path("index.html").write_text(html)

if __name__=="__main__": visuals()
