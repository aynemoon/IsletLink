"""Summarize QC, marker expression, pseudobulk contrasts and cohort-specific embeddings."""
import argparse
from itertools import combinations
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
from scipy.stats import false_discovery_control
from pancreas import CANDIDATES, MARKERS

T=Path("results/tables")
F=Path("results/figures")

def save(fig,name):
    for suffix in ("pdf","svg","png"):
        fig.savefig(F/f"{name}.{suffix}",dpi=155,bbox_inches="tight")
    plt.close(fig)

def analyze(cohort,cache):
    a=ad.read_h5ad(cache/f"{cohort}.h5ad")
    if not a.var_names.str.startswith("MT-").any():
        a.obs["mitochondrial_fraction"]=np.nan
    genes=list(dict.fromkeys(CANDIDATES+list(MARKERS.values())))
    genes=[g for g in genes if g in a.var_names]
    exp=a[:,genes].to_df()
    groups=[a.obs.cell_type,a.obs.donor]
    means=exp.groupby(groups,observed=True).mean().groupby(level=0).mean().stack().rename("mean_donor_log1p")
    prop=(exp>0).groupby(groups,observed=True).mean().groupby(level=0).mean().stack().rename("mean_donor_detected")
    summary=pd.concat([means,prop],axis=1).rename_axis(["cell_type","gene"]).reset_index()
    sizes=a.obs.groupby("cell_type",observed=True).agg(n_cells=("donor","size"),n_donors=("donor","nunique"),median_detected=("n_genes","median"),median_mito_fraction=("mitochondrial_fraction","median"))
    sizes.to_csv(T/f"qc_{cohort}.tsv",sep="\t")
    summary=summary.merge(sizes.reset_index(),on="cell_type")
    summary["cohort"]=cohort
    summary.to_csv(T/f"expression_{cohort}.tsv",sep="\t",index=False)
    detected=np.asarray((a.X>0).sum(axis=0)).ravel()
    pd.DataFrame(dict(gene=a.var_names,n_cells_detected=detected)).query("n_cells_detected>=10").to_csv(T/f"universe_{cohort}.tsv",sep="\t",index=False)
    sc.pp.neighbors(a,use_rep="X_pca",n_neighbors=15,random_state=17)
    sc.tl.umap(a,random_state=17)
    xy=a.obsm["X_umap"]
    np.save(cache/f"{cohort}_umap.npy",xy)
    fig,ax=plt.subplots(figsize=(7,4.5))
    for ct,ix in a.obs.groupby("cell_type",observed=True).indices.items():
        ax.scatter(*xy[ix].T,s=4,label=ct,rasterized=True)
    ax.legend(loc="center left",bbox_to_anchor=(1,0.5),frameon=False,markerscale=2)
    ax.set(title=cohort+" pancreatic cells",xlabel="UMAP 1",ylabel="UMAP 2")
    save(fig,f"umap_{cohort}")
    x=a.layers[a.uns["source_layer"]]
    records=[]; full_profiles=[]
    for (ct,donor),ix in a.obs.groupby(["cell_type","donor"],observed=True).indices.items():
        total=np.asarray(x[ix].sum(axis=0)).ravel().astype(float)
        full_profiles.append(total)
        cpm=np.log2(1+1e6*total/total.sum())
        for g in CANDIDATES:
            if g in a.var_names:
                records.append(dict(cell_type=ct,donor=donor,disease=a.obs.disease.iloc[ix[0]],n_cells=len(ix),gene=g,log2cpm=cpm[a.var_names.get_loc(g)]))
    np.savez_compressed(cache/f"{cohort}_pseudobulk.npz",X=np.stack(full_profiles),genes=a.var_names.to_numpy(str),
                        groups=np.array(list(a.obs.groupby(["cell_type","donor"],observed=True).indices),dtype=str))
    pb=pd.DataFrame(records)
    out=[]
    for (ct,gene),group in pb.query("n_cells>=10").groupby(["cell_type","gene"]):
        v=group.log2cpm.to_numpy()
        d=(group.disease=="T2D").to_numpy()
        if min(d.sum(),(~d).sum())<1: continue
        diff=v[d].mean()-v[~d].mean(); p=np.nan
        if cohort=="Segerstolpe" and min(d.sum(),(~d).sum())>=3:
            null=[]
            for idx in combinations(range(len(v)),d.sum()):
                mask=np.zeros(len(v),bool);mask[list(idx)]=True
                null.append(v[mask].mean()-v[~mask].mean())
            p=np.mean(np.abs(null)>=abs(diff)-1e-10)
        out.append(dict(cell_type=ct,gene=gene,t2d_donors=d.sum(),control_donors=(~d).sum(),difference_log2=diff,p=p))
    contrasts=pd.DataFrame(out)
    valid=contrasts.p.notna()
    contrasts["q"]=np.nan
    if valid.any(): contrasts.loc[valid,"q"]=false_discovery_control(contrasts.loc[valid,"p"])
    contrasts.to_csv(T/f"contrasts_{cohort}.tsv",sep="\t",index=False)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("cohort");p.add_argument("cache",type=Path)
    a=p.parse_args();analyze(a.cohort,a.cache)
