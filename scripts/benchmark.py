"""Compare four shared endocrine cell types and quantify donor-sampling uncertainty."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from isletlink.stats import rank_rho,exact_rank_test
from expression import save,T

COHORTS=("Segerstolpe","Xin")
def benchmark(cache):
    tables={}
    frames={}
    for cohort in COHORTS:
        s=pd.read_csv(T/f"scores_{cohort}.tsv",sep="\t").set_index("cell_type")
        se=pd.read_csv(T/f"seismic_{cohort}.tsv",sep="\t").set_index("cell_type")
        tables[cohort]=s.join(se.beta.rename("seismic_beta"))
        frames[cohort]=pd.read_csv(cache/f"{cohort}_donors.tsv",sep="\t")
    common=sorted(set.intersection(*(set(df.index) for df in tables.values())))
    methods=["scDRS_1000","scDRS_250","seismic_beta","unweighted","scanpy_17","scanpy_29","scanpy_47","hair_control"]
    records=[]
    for method in methods:
        v=[t.loc[common,method].values for t in tables.values()]
        records.append(dict(comparison="cross-cohort",method=method,reference=method,n=len(common),
                            rho=rank_rho(*v),exact_two_sided_p=exact_rank_test(*v)))
    for cohort,s in tables.items():
        for method in methods[1:]:
            records.append(dict(comparison=cohort,method=method,reference="scDRS_1000",n=len(s),
                                rho=rank_rho(s.scDRS_1000,s[method])))
    rng=np.random.default_rng(42)
    boot=[]
    for frame in frames.values():
        pivot=frame.pivot(index="donor",columns="cell_type",values="scDRS_1000")[common].to_numpy()
        with np.errstate(invalid="ignore"):
            boot.append(np.nanmean(pivot[rng.integers(len(pivot),size=(2000,len(pivot)))],axis=1))
    correlations=[rank_rho(x,y) for x,y in zip(*boot) if np.isfinite(x).all() and np.isfinite(y).all()]
    records[0].update(bootstrap_low=np.quantile(correlations,.025),bootstrap_high=np.quantile(correlations,.975),valid_resamples=len(correlations))
    results=pd.DataFrame(records)
    results.to_csv(T/"benchmark.tsv",sep="\t",index=False)
    fig,ax=plt.subplots(figsize=(7,3.8))
    cross=results.query("comparison=='cross-cohort'").iloc[::-1]
    ax.barh(cross.method,cross.rho,color=["#64748b" if x!="scDRS_1000" else "#007d78" for x in cross.method])
    ax.axvline(0,color="black",lw=.8);ax.set(xlim=(-1.05,1.05),xlabel="Cross-cohort Spearman correlation",title="Rank agreement across four endocrine cell types")
    save(fig,"method_agreement")
    fig,axes=plt.subplots(1,2,figsize=(10,4.7),layout="constrained")
    for ax,(cohort,s) in zip(axes,tables.items()):
        s=s.sort_values("scDRS_1000")
        ax.hlines(s.index,s.ci_low,s.ci_high,color="#71889a")
        ax.scatter(s.scDRS_1000,s.index,color="#007d78")
        ax.axvline(0,color="black",lw=.6);ax.set(title=cohort,xlabel="Mean scDRS score and donor bootstrap 95% interval")
    save(fig,"disease_relevance")
    fig,axes=plt.subplots(1,2,figsize=(9,4),layout="constrained")
    for ax,(cohort,f) in zip(axes,frames.items()):
        ds=[f.loc[f.cell_type==ct,"scDRS_1000"] for ct in common]
        ax.boxplot(ds,tick_labels=common,showfliers=False)
        for i,vals in enumerate(ds): ax.scatter(i+1+np.linspace(-.11,.11,len(vals)),vals,s=11,c="#007d78",alpha=.7)
        ax.set(title=cohort,ylabel="Donor mean scDRS")
    save(fig,"donor_variation")
    fig,axes=plt.subplots(1,2,figsize=(9,4),layout="constrained")
    for ax,cohort in zip(axes,COHORTS):
        import anndata as ad
        a=ad.read_h5ad(cache/f"{cohort}.h5ad",backed="r")
        xy=np.load(cache/f"{cohort}_umap.npy")
        scores=pd.read_pickle(cache/f"{cohort}_scores.pkl").scDRS_1000.reindex(a.obs_names)
        dots=ax.scatter(*xy.T,c=scores,s=5,vmin=-2,vmax=2,cmap="coolwarm",rasterized=True)
        ax.set(title=cohort,xlabel="UMAP 1",ylabel="UMAP 2");a.file.close()
    fig.colorbar(dots,ax=axes,label="Cell scDRS score (clipped at ±2)")
    save(fig,"score_umaps")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("cache",type=Path);benchmark(p.parse_args().cache)
