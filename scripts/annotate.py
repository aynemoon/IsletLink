"""Verify four prespecified variant-to-gene links against live or cached Ensembl VEP."""
import argparse
import json
from pathlib import Path
from urllib.request import urlopen
import pandas as pd

def annotate(cache):
    cache.mkdir(parents=True, exist_ok=True)
    records = []
    for row in pd.read_csv("configs/candidates.tsv", sep="\t").itertuples():
        url = f"https://rest.ensembl.org/vep/human/id/{row.rsid}?content-type=application/json"
        path = cache / f"{row.rsid}.json"
        if not path.exists():
            with urlopen(url, timeout=60) as response:
                path.write_bytes(response.read())
        record, = json.loads(path.read_text())
        if record["id"] != row.rsid or record["assembly_name"] != "GRCh38":
            raise ValueError(f"Unexpected reference mapping for {row.rsid}")
        tx = [t for t in record["transcript_consequences"] if t.get("gene_symbol")==row.gene]
        if not tx:
            raise ValueError(f"No overlapping transcript for {row.gene}")
        records.append(dict(rsid=row.rsid, gene=row.gene, assembly=record["assembly_name"],
                            chromosome=record["seq_region_name"], position=record["start"],
                            transcript_terms="|".join(sorted({c for t in tx for c in t["consequence_terms"]})),
                            source=url, external_genetics=row.external_genetics,
                            functional_evidence=row.functional_evidence))
    pd.DataFrame(records).to_csv("results/tables/reference_annotations.tsv",sep="\t",index=False)

if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache",type=Path,default=Path("../inputs/vep"))
    annotate(parser.parse_args().cache)
