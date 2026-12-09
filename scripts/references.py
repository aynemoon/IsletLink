"""Install checksum-pinned public GWAS inputs and Reactome gene sets into a cache."""
import argparse
from hashlib import file_digest
from pathlib import Path
from urllib.request import urlopen
from shutil import copyfileobj
from zipfile import ZipFile
import pandas as pd

FILES={
 "gwas.zip":("https://ndownloader.figshare.com/files/34300898","e63d6b74adf91576f7c363074ac9043e1e3cc657e005125986647f2287b0e251"),
 "annot.zip":("https://ndownloader.figshare.com/files/34300892","e44d5e89ac35bef428d4ed0b2d709e63bfa07b1a8a92656836dac5ababd60cc4"),
 "references/gmt":("https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2025.1.Hs/c2.cp.reactome.v2025.1.Hs.symbols.gmt","53b9b506bf3be87700cbb3cbbbb7a6faa847fbe62e65421541b14a2b763bab6b")
}
def prepare(cache):
    for name,(url,sha) in FILES.items():
        p=cache/name
        p.parent.mkdir(parents=True,exist_ok=True)
        if not p.exists():
            tmp=p.with_suffix(".partial")
            with urlopen(url,timeout=300) as r,tmp.open("wb") as out: copyfileobj(r,out)
            tmp.replace(p)
        with p.open("rb") as f:
            if file_digest(f,"sha256").hexdigest()!=sha: raise ValueError(f"Checksum mismatch: {name}")
    with ZipFile(cache/"annot.zip") as z:
        name,=[n for n in z.namelist() if n.endswith("_ZSTAT_for_scDRS.txt")]
        data=pd.read_csv(z.open(name),sep="\t",index_col=0)
    s=data.PASS_Type_2_Diabetes.dropna().rename("ZSTAT")
    s.index.name="GENE"
    if not s.index.is_unique:
        raise ValueError("Duplicate GWAS gene identifiers")
    (cache/"magma").mkdir(exist_ok=True)
    s.to_csv(cache/"magma/t2d.tsv",sep="\t")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("cache",type=Path);prepare(p.parse_args().cache)
