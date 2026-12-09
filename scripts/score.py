"""Score a pancreatic cohort using published MAGMA weights and matched controls."""
import argparse
from pathlib import Path
from zipfile import ZipFile
import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import false_discovery_control
from cellink.tl.external import run_scdrs, run_seismic_torch

T = Path("results/tables")
TRAIT = "PASS_Type_2_Diabetes"

def gwas(inputs,trait=TRAIT):
    with ZipFile(inputs/"gwas.zip") as archive:
        gs = pd.read_csv(archive.open("gs_file/magma_10kb_top1000_zscore.74_traits.rv1.gs"), sep="\t").set_index("TRAIT")
    return pd.Series({item.split(":")[0]: float(item.split(":")[1]) for item in gs.at[trait,"GENESET"].split(",")}).sort_values(ascending=False)

def score(cohort, cache, inputs):
    weights = gwas(inputs)
    a = ad.read_h5ad(cache / f"{cohort}.h5ad")
    a.layers.clear()
    a = a[a.obs["n_genes"] >= 250].copy()
    a = a[:,np.asarray((a.X>0).sum(axis=0)).ravel()>=50].copy()
    matched = weights.index.intersection(a.var_names)
    series = {}
    controls = None
    for size in (1000,250):
        w = weights.head(size)
        s = run_scdrs(a,gene_sets={"T2D":(list(w.index),list(w))}, n_ctrl=200,
                      encode_sex=False,encode_age=False,save_results=False)
        series[f"scDRS_{size}"] = s.norm_score
        if size == 1000:
            controls = s.filter(regex=r"^ctrl_norm_score").copy()
            if controls.shape[1]!=200:
                raise ValueError(f"Unexpected control columns {s.columns}")
    negative=gwas(inputs,"UKB_460K.pigment_HAIR")
    s=run_scdrs(a,gene_sets={"hair":(list(negative.index),list(negative))}, n_ctrl=200,
                encode_sex=False,encode_age=False,save_results=False)
    series["hair_control"]=s.norm_score
    series["unweighted"] = np.asarray(a[:,matched].X.mean(axis=1)).ravel()
    for seed in (17,29,47):
        sc.tl.score_genes(a,list(matched),score_name="baseline",random_state=seed)
        series[f"scanpy_{seed}"]=a.obs.baseline.copy()
    frame = pd.DataFrame(series,index=a.obs_names)
    frame["donor"] = a.obs.donor
    frame["cell_type"] = a.obs.cell_type
    frame["disease"] = a.obs.disease
    keys=["cell_type","donor","disease"]
    donors = frame.groupby(keys,observed=True).mean().reset_index()
    donors.to_csv(cache/f"{cohort}_donors.tsv",sep="\t",index=False)
    ctl_d = controls.groupby([frame.cell_type,frame.donor],observed=True).mean()
    rng = np.random.default_rng(42)
    rows=[]
    for ct,group in donors.groupby("cell_type",observed=True):
        null=ctl_d.loc[ct].mean().to_numpy()
        v=group.scDRS_1000.to_numpy()
        b=rng.choice(v,(2000,len(v)),replace=True).mean(axis=1)
        leave=(v.sum()-v)/(len(v)-1) if len(v)>1 else np.array([np.nan])
        rows.append(dict(cell_type=ct,n_donors=len(v),n_cells=int((frame.cell_type==ct).sum()),
            **group.drop(columns=keys).mean().to_dict(),ci_low=np.quantile(b,.025),ci_high=np.quantile(b,.975),
            donor_sd=v.std(ddof=1) if len(v)>1 else np.nan,loo_low=leave.min(),loo_high=leave.max(),
            control_mean=null.mean(),control_low=np.quantile(null,.025),control_high=np.quantile(null,.975),
            p_matched=(1+(null>=v.mean()).sum())/(1+len(null))))
    out=pd.DataFrame(rows)
    out["hair_genes"]=len(negative.index.intersection(a.var_names))
    out["q_matched"]=false_discovery_control(out.p_matched)
    out["matched_genes"]=len(matched)
    out["input_genes"]=len(weights)
    out["cohort"]=cohort
    out.to_csv(T/f"scores_{cohort}.tsv",sep="\t",index=False)
    frame.to_pickle(cache/f"{cohort}_scores.pkl")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("cohort");p.add_argument("cache",type=Path);p.add_argument("inputs",type=Path)
    args=p.parse_args()
    score(args.cohort,args.cache,args.inputs)
