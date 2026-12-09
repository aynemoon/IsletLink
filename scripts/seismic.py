"""Run CPU seismic on genes shared with the complete finite MAGMA table."""
import argparse
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
import torch
from cellink.tl.external._seismic_torch import SparseScore, RegressionNLL
from scipy.stats import false_discovery_control

def run(cohort,cache,inputs):
    zpath=inputs/"magma/t2d.tsv"
    z=pd.read_csv(zpath,sep="\t")
    a=ad.read_h5ad(cache/f"{cohort}.h5ad")
    a.layers.clear()
    a=a[a.obs.n_genes>=250].copy()
    keep=a.var_names.isin(z.GENE) & (np.asarray((a.X>0).sum(axis=0)).ravel()>=50)
    a=a[:,keep].copy()
    # Pre-filtering used the full expression matrix for complexity. The backend
    # computes specificity independently per gene before intersecting with MAGMA.
    a.uns["log1p"]={"base":None}
    types=sorted(a.obs.cell_type.unique())
    codes=pd.Categorical(a.obs.cell_type,categories=types).codes.copy()
    mask=torch.nn.functional.one_hot(torch.from_numpy(codes).long(),num_classes=len(types)).float()
    # SparseScore normalizes specificity across cell types independently for each gene.
    # Chunk only that step, then fit a single genome-wide regression per cell type.
    blocks=[]
    with torch.no_grad():
        for start in range(0,a.n_vars,512):
            x=a.X[:,start:start+512].tocsr()
            tensor=torch.sparse_csr_tensor(x.indptr.astype("int64"),x.indices.astype("int64"),x.data.astype("float32"),size=x.shape)
            blocks.append(SparseScore(tensor)(mask))
        scores=torch.cat(blocks,dim=0)
        zvals=torch.tensor(z.set_index("GENE").loc[a.var_names,"ZSTAT"].to_numpy(),dtype=torch.float32)
        _,pv,beta,se=RegressionNLL(zvals)(scores,return_all=True)
    pv=pv.numpy().ravel()
    result=pd.DataFrame(dict(cell_type=types,pvalue=pv,beta=beta.numpy().ravel(),se=se.numpy().ravel(),FDR=false_discovery_control(pv))).sort_values("pvalue")
    result["shared_genes"]=a.n_vars
    result.to_csv(f"results/tables/seismic_{cohort}.tsv",sep="\t",index=False)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("cohort");p.add_argument("cache",type=Path);p.add_argument("inputs",type=Path)
    a=p.parse_args();run(a.cohort,a.cache,a.inputs)
