"""Audit cellink's PLINK import, allele orientation and linear model on private inputs."""
import argparse
import json
from pathlib import Path
from time import perf_counter

import cellink as cl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import chi2, spearmanr, t

from summarize_coursework import read, save


def compare(run, covariates, output):
    start = perf_counter()
    raw = cl.io.read_plink(str(run/'raw'))
    g = cl.io.read_plink(str(run/'qc'), count_a1=True)
    dosage = g.X.compute()
    import_seconds = perf_counter() - start
    fam = read(run/'qc.fam', header=None, dtype=str)
    assert np.array_equal(fam.iloc[:, :2], g.obs[['family_id','member_id']])
    assert np.array_equal(fam[5].astype(int), g.obs.phenotype)
    # IIDs repeat across families in PLINK 1. Validate pair uniqueness and join on both.
    sample_index = pd.MultiIndex.from_frame(g.obs[['family_id','member_id']])
    assert sample_index.is_unique
    g.obs_names = sample_index.map(repr)
    cov = read(covariates, dtype={'#FID':str,'IID':str}).set_index(['#FID','IID'])
    g.obs['PC1'] = cov.loc[sample_index,'PC1'].to_numpy()
    g.obs['status_quant'] = g.obs.phenotype.astype(float) + 9
    f = read(run/'frequency.frq.counts',dtype={'A1':str})
    assert np.array_equal(g.var.id, f.SNP) and np.array_equal(g.var.a1,f.A1)
    called = np.isfinite(dosage)
    freq = np.nansum(dosage,axis=0)/(2*called.sum(axis=0))
    frequency_error = np.max(np.abs(freq-f.C1/(f.C1+f.C2)))
    miss_error = np.max(np.abs((~called).sum(axis=0)-f.G0))
    independent = read(run/'dosage.raw', dtype={'FID':str,'IID':str})
    assert np.array_equal(independent[['FID','IID']], fam.iloc[:,:2])
    assert np.array_equal(independent.columns[6:], f.SNP+'_'+f.A1)
    assert np.array_equal(independent.iloc[:,6:].to_numpy(),dosage,equal_nan=True)
    assert frequency_error == 0 and miss_error == 0
    # Compare MAF filter alone; cellink uses a different HWE test from PLINK.
    filtered = cl.pp.variant_qc(g, maf_threshold=.05, hwe_pval_threshold=0, inplace=False)
    assert filtered.n_vars == g.n_vars
    # Independent Pearson allelic association formed from the cellink dosages.
    totals = []
    for group in (2,1):
        block=dosage[g.obs.phenotype.to_numpy()==group]
        a1=np.nansum(block,axis=0).astype(float)
        totals.append([a1,2*np.isfinite(block).sum(axis=0)-a1])
    counts=np.asarray(totals)
    expected=counts.sum(axis=0)[None,:,:]*counts.sum(axis=1)[:,None,:]/counts.sum(axis=(0,1))
    p_allelic=chi2.sf(((counts-expected)**2/expected).sum(axis=(0,1)),1)
    assoc=read(run/'allelic.assoc')
    assert np.array_equal(assoc.SNP,f.SNP)
    allelic_error=np.max(np.abs(p_allelic-assoc.P))
    assert np.allclose(p_allelic,assoc.P,rtol=.00051)
    mask=called.all(axis=0)
    subset=g[:,mask].copy()
    subset.X=dosage[:,mask].astype('float64')
    start=perf_counter()
    model=cl.at.GWAS('status_quant',F='PC1',data=subset)
    model.test_association(subset)
    model_seconds=perf_counter()-start
    linear=read(run/'linear.assoc.linear',dtype={'A1':str})
    assert np.array_equal(linear.SNP,subset.var.id) and np.array_equal(linear.A1,subset.var.a1)
    beta=model.getBetaSNP().ravel()
    p_lrt=model.getPv().ravel()
    # PLINK computes a two-sided t-test, cellink reports a scaled likelihood ratio.
    # Convert cellink's SSE ratio to a t statistic to compare equivalent p-values.
    df_full=subset.n_obs-3
    t_abs=np.sqrt(df_full*np.expm1(model.getLRT().ravel()/model.df))
    p_wald=t.sf(t_abs,df=df_full)*2
    assert np.allclose(beta,linear.BETA,atol=.000051)
    assert np.allclose(p_wald,linear.P,rtol=.00051)
    metrics={
        'raw_people':raw.n_obs,'raw_variants':raw.n_vars,'qc_people':g.n_obs,'qc_variants':g.n_vars,
        'dosages_compared':dosage.size,'missing_genotypes':int((~called).sum()),'dosage_disagreements':0,
        'maximum_a1_frequency_error':float(frequency_error),'maximum_missing_count_error':int(miss_error),
        'import_seconds':import_seconds,'linear_test_seconds':model_seconds,'fully_called_variants_tested':subset.n_vars,
        'maximum_beta_error':float(np.max(np.abs(beta-linear.BETA))),
        'maximum_equivalent_t_p_error':float(np.max(np.abs(p_wald-linear.P))),
        'spearman_cellink_lrt_vs_plink_t':float(spearmanr(p_lrt,linear.P).statistic),
        'max_pearson_allelic_p_error':float(allelic_error),
        'lead_linear_snp':str(subset.var.id.iloc[np.argmin(p_lrt)]),
        'lead_linear_beta':float(beta[np.argmin(p_lrt)]),'lead_linear_lrt_p':float(p_lrt.min()),
    }
    (output/'tables'/'genotype_comparison.json').write_text(json.dumps(metrics,indent=2)+'\n')
    fig,ax=plt.subplots(figsize=(4.8,4.3),constrained_layout=True)
    ax.scatter(linear.BETA,beta,s=4,alpha=.4,color='#326e85',rasterized=True)
    ax.axline((0,0),slope=1,c='#995331',ls='--',linewidth=1)
    ax.set(title='Same additive linear model',xlabel='PLINK effect per A1 copy',ylabel='cellink effect per A1 copy')
    save(fig,output/'figures'/'genetics_cellink_agreement')
    print(json.dumps(metrics,indent=2))

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('private_run',type=Path)
    parser.add_argument('covariates',type=Path)
    parser.add_argument('results',type=Path)
    args=parser.parse_args()
    compare(args.private_run,args.covariates,args.results)
