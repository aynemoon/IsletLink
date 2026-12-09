"""Test overrepresentation of published T2D genes among genome-wide MAGMA-tested genes."""
import argparse
from pathlib import Path
from zipfile import ZipFile
import pandas as pd
from scipy.stats import hypergeom,false_discovery_control

def enrich(cache):
    with ZipFile(cache/"gwas.zip") as z:
        name,=[n for n in z.namelist() if n.endswith("magma_10kb_top1000_zscore.74_traits.rv1.gs")]
        series=pd.read_csv(z.open(name),sep="\t").set_index("TRAIT").GENESET
    hits={g.split(":")[0] for g in series["PASS_Type_2_Diabetes"].split(",")}
    universe=set(pd.read_csv(cache/"magma/t2d.tsv",sep="\t").GENE)
    hits &= universe
    rows=[]; membership=[]
    panel=set(pd.read_csv("configs/candidates.tsv",sep="\t").gene)
    for line in (cache/"references/gmt").read_text().splitlines():
        term,url,*symbols=line.split("\t")
        members=universe.intersection(symbols)
        if not 10<=len(members)<=500: continue
        overlap=hits & members
        p=hypergeom.sf(len(overlap)-1,len(universe),len(members),len(hits))
        rows.append(dict(term=term,source=url,background=len(universe),selected=len(hits),size=len(members),overlap=len(overlap),p=p))
        membership.extend(dict(term=term,gene=g,source=url) for g in sorted(panel & members))
    table=pd.DataFrame(rows)
    table["q"]=false_discovery_control(table.p)
    table.sort_values(["q","p","term"]).to_csv("results/tables/pathways.tsv",sep="\t",index=False)
    pd.DataFrame(membership).to_csv("results/tables/candidate_pathways.tsv",sep="\t",index=False)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("cache",type=Path);enrich(p.parse_args().cache)
