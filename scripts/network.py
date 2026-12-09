"""Generate an evidence graph for the prespecified four-gene panel."""
import json
from pathlib import Path
import pandas as pd
import networkx as nx

T=Path("results/tables");D=Path("results/networks")
REPO="https://github.com/aynemoon/IsletLink/blob/main/"
def build():
    nodes={};edges=[]
    def node(label,kind):
        key=kind+":"+label
        nodes[key]=dict(id=key,label=label,kind=kind)
        return key
    def edge(u,v,category,detail,source,**stats):
        edges.append(dict(u=u,v=v,category=category,detail=detail,source=source,**stats))
    panel=pd.read_csv(T/"reference_annotations.tsv",sep="\t")
    assoc=pd.read_csv(T/"coursework_associations.csv.gz").set_index("SNP")
    terms=pd.read_csv(T/"candidate_pathways.tsv",sep="\t").merge(pd.read_csv(T/"pathways.tsv",sep="\t")[["term","size"]])
    for r in panel.itertuples():
        g=node(r.gene,"gene");v=node(r.rsid,"variant")
        edge(v,g,"Reference annotation",f"GRCh38 {r.chromosome}:{r.position:,}. Transcript consequences: {r.transcript_terms}",r.source)
        edge(node("Published T2D genetics","study"),v,"External genetics","Published locus association. Linked KCNJ11 and ABCC8 signals can share a haplotype.",r.external_genetics)
        edge(v,g,"Functional literature","Locus-specific functional study. Follow the source for model system and assay.",r.functional_evidence)
        if r.rsid in assoc.index:
            a=assoc.loc[r.rsid]
            edge(node("Coursework case–control","study"),v,"Coursework association",f"PC1-adjusted OR {a.OR_adjusted:g}, p={a.P_adjusted:g}. Numeric A1. No case–control scan hit passed BH.",REPO+"results/tables/coursework_tests.csv",p=float(a.P_adjusted))
        if r.rsid=="rs7903146":
            td=pd.read_csv(T/"coursework_tdt.csv").set_index("SNP").loc[r.rsid]
            edge(node("Coursework families","study"),v,"Transmission test",f"OR {td.OR:g}, p={td.P:g}, T/U {td['T']:.0f}/{td.U:.0f}.",REPO+"results/tables/coursework_tdt.csv",p=float(td.P),q=min(1.,6*td.P))
        for t in terms[terms.gene==r.gene].sort_values(["size","term"]).head(2).itertuples():
            edge(g,node(t.term.removeprefix("REACTOME_").replace("_"," ").lower(),"pathway"),"Pathway membership","Member of a curated pathway. Up to two smallest tested pathways displayed per gene.",t.source)
    panel_genes=set(panel.gene)
    ranks=[]
    for cohort in ["Segerstolpe","Xin"]:
        fname="expression_"+cohort+".tsv"
        exp=pd.read_csv(T/fname,sep="\t").query("gene in @panel_genes")
        for r in exp.itertuples():
            edge(node(r.gene,"gene"),node(r.cell_type,"cell type"),"Expression · "+cohort,f"Mean of donor means {r.mean_donor_log1p:.3f} log1p units. Detection {r.mean_donor_detected:.1%} across {r.n_donors} donors.",REPO+"results/tables/"+fname)
        shared=exp[exp.cell_type.isin(["alpha","beta","delta","gamma"])]
        for gene,grp in shared.groupby("gene"):
            top=grp.sort_values("mean_donor_log1p",ascending=False).iloc[0]
            ranks.append(dict(gene=gene,cohort=cohort,top_shared_type=top.cell_type,mean_donor_log1p=top.mean_donor_log1p))
        for r in pd.read_csv(T/f"contrasts_{cohort}.tsv",sep="\t").dropna(subset="q").itertuples():
            edge(node(r.gene,"gene"),node(r.cell_type,"cell type"),"Disease contrast · "+cohort,f"T2D minus control {r.difference_log2:.3f} log2 units. Permutation p={r.p:.3g}, BH q={r.q:.3g}.",REPO+f"results/tables/contrasts_{cohort}.tsv",p=r.p,q=r.q)
    ranks=pd.DataFrame(ranks)
    ranks["shared_top_type"]=ranks.groupby("gene").top_shared_type.transform("nunique")==1
    ranks["coursework_tdt_support"]=ranks.gene.eq("TCF7L2")
    ranks.sort_values(["coursework_tdt_support","shared_top_type","gene"],ascending=[False,False,True]).to_csv(T/"candidate_evidence.tsv",sep="\t",index=False)
    D.mkdir(exist_ok=True)
    pd.DataFrame(nodes.values()).to_csv(D/"nodes.tsv",sep="\t",index=False)
    pd.DataFrame(edges).to_csv(D/"edges.tsv",sep="\t",index=False)
    G=nx.MultiDiGraph()
    for n in nodes.values(): G.add_node(n["id"],label=n["label"],kind=n["kind"])
    for e in edges: G.add_edge(e["u"],e["v"],**{k:v for k,v in e.items() if k not in ("u","v")})
    nx.write_graphml(G,D/"evidence.graphml")
    payload=json.dumps(dict(nodes=list(nodes.values()),edges=edges),allow_nan=False).replace("<","\\u003c")
    (D/"index.html").write_text(Path("templates/network.html").read_text().replace("PAYLOAD",payload))
if __name__=="__main__": build()
