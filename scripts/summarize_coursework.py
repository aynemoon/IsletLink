"""Export aggregate genetics results from private PLINK output. Coordinates stay private."""
import argparse
from pathlib import Path
import re
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

def read(path, **kw):
    return pd.read_csv(path, sep=r'\s+', **kw)

def save(fig, target):
    for suffix in ('png', 'pdf', 'svg'):
        fig.savefig(target.with_suffix('.' + suffix), dpi=180, bbox_inches='tight')
    plt.close(fig)

def summarize(run, out):
    tables, figures = out / 'tables', out / 'figures'
    for folder in (tables, figures):
        folder.mkdir(exist_ok=True, parents=True)
    qc = []
    for step in ('raw', 'individual', 'callrate', 'maf', 'qc'):
        qc.append((step, len(read(run / (step + '.fam'), header=None)), len(read(run / (step + '.bim'), header=None))))
    qc.append(('marker_count_pruned', qc[-1][1], len((run / 'prune.prune.in').read_text().splitlines())))
    pd.DataFrame(qc, columns=['step','individuals','variants']).to_csv(tables/'coursework_qc.csv',index=False)
    allelic = read(run/'allelic.assoc')
    logistic = read(run/'logistic.assoc.logistic')
    tests = []
    fig, axes = plt.subplots(1,2, figsize=(8,3.8), constrained_layout=True)
    for (name, data, prefix), ax in zip([('Allelic',allelic,'allelic'),('PC1-adjusted additive',logistic,'logistic')],axes,strict=True):
        p = np.sort(data.P.dropna())
        observed = -np.log10(p)
        expected = -np.log10((np.arange(len(p))+.5)/len(p))
        ax.scatter(expected,observed,s=4,color='#326e85',rasterized=True)
        ax.plot([0,5],[0,5],color='#593f45',lw=1)
        ax.set(title=name,xlabel='Expected −log₁₀(p)',ylabel='Observed −log₁₀(p)')
        inflation=float(re.search(r'lambda .*?= ([\d.]+)\.',(run/(prefix+'.log')).read_text()).group(1))
        adjusted=read(next(run.glob(prefix+'*.adjusted')))
        tests.append([name,len(p),sum(p<.05),sum(adjusted.BONF<.05),sum(adjusted.FDR_BH<.05),inflation])
    pd.DataFrame(tests,columns=['test','valid','nominal','bonferroni','bh','lambda_gc']).to_csv(tables/'coursework_tests.csv',index=False)
    save(fig,figures/'genetics_qq')
    key=['SNP','A1','OR','L95','U95','P']
    a=allelic[key].merge(logistic[key],on=['SNP','A1'],suffixes=('_allelic','_adjusted'))
    a.insert(0,'marker_index',np.arange(1,len(a)+1))
    a.to_csv(tables/'coursework_associations.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    read(run/'family.tdt').drop(columns=['BP','CHR']).to_csv(tables/'coursework_tdt.csv',index=False)
    fig, ax=plt.subplots(figsize=(8,3.4),constrained_layout=True)
    ax.scatter(a.marker_index,-np.log10(a.P_adjusted),c=np.where(logistic.CHR%2,'#326e85','#80a6ae'),s=3,rasterized=True)
    ax.axhline(-np.log10(.05/len(a)),c='#995331',ls='--',label='Bonferroni threshold')
    ax.set(xlabel='Variant order in teaching dataset',ylabel='−log₁₀(p)',title='PC1-adjusted additive association')
    ax.legend(frameon=False)
    save(fig,figures/'genetics_marker_scan')
    eigen=read(run/'pca.eigenvec',header=None)
    fam=read(run/'qc.fam',header=None)
    pairs=eigen.merge(fam[[0,1,5]].rename(columns={5:'phenotype'}),on=[0,1],validate='one_to_one')
    fig,axes=plt.subplots(1,2,figsize=(8,3.6),sharex=True,sharey=True,constrained_layout=True)
    xedges=np.linspace(eigen[2].min(),eigen[2].max(),9)
    yedges=np.linspace(eigen[3].min(),eigen[3].max(),9)
    for code,ax in zip((1,2),axes,strict=True):
        pts=pairs.loc[pairs.phenotype==code]
        ax.hist2d(pts[2],pts[3],bins=[xedges,yedges],cmap='Blues',vmin=0,vmax=len(pairs))
        ax.set(title=f'{"Controls" if code==1 else "Cases"} (n={len(pts)})',xlabel='PC1',ylabel='PC2')
    fig.suptitle('Marker-count sensitivity PCA • binned participant counts')
    # Share the color scale so counts are comparable across phenotype groups.
    maximum=max(im for ax in axes for im in ax.collections[0].get_array().ravel())
    for ax in axes:
        ax.collections[0].set_clim(0,maximum)
    fig.colorbar(axes[0].collections[0],ax=axes,label='Participants per bin')
    save(fig,figures/'genetics_pca')
    
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('private_run',type=Path)
    parser.add_argument('results',type=Path)
    args=parser.parse_args()
    summarize(args.private_run,args.results)
