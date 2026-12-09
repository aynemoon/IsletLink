"""Look up coursework markers having an allelic p-value below 1e-5 by rsID alone."""
import argparse
import json
from pathlib import Path
from urllib.request import urlopen

import pandas as pd


def annotate(table, cache, out):
    cache.mkdir(parents=True, exist_ok=True)
    records = []
    data = pd.read_csv(table)
    for row in data.loc[data['P_allelic'] < 1e-5].sort_values('P_allelic').itertuples():
        rsid = row.SNP
        if not (rsid.startswith('rs') and rsid[2:].isdigit()):
            raise ValueError(f'Cannot query non-rsID {rsid}')
        url = f'https://rest.ensembl.org/vep/human/id/{rsid}?content-type=application/json'
        path = cache / f'{rsid}.json'
        if not path.exists():
            with urlopen(url, timeout=60) as response:
                path.write_bytes(response.read())
        record, = [r for r in json.loads(path.read_text()) if r["seq_region_name"] in {str(i) for i in range(1,23)} | {"X","Y","MT"}]
        if record['id'] != rsid or record['assembly_name'] != 'GRCh38':
            raise ValueError(f'Unexpected mapping for {rsid}')
        overlaps = {}
        for tx in record.get('transcript_consequences', []):
            if tx.get('gene_symbol'):
                overlaps.setdefault(tx['gene_symbol'],set()).update(tx['consequence_terms'])
        records.append(dict(rsid=rsid, allelic_p=row.P_allelic, chromosome=record['seq_region_name'],
                            grch38_position=record['start'],most_severe_consequence=record['most_severe_consequence'],
                            transcript_annotations=' | '.join(k+': '+','.join(sorted(v)) for k,v in sorted(overlaps.items())),
                            source=url))
    pd.DataFrame(records).to_csv(out,sep='\t',index=False)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('table',type=Path)
    parser.add_argument('cache',type=Path)
    parser.add_argument('out',type=Path)
    args = parser.parse_args()
    annotate(args.table,args.cache,args.out)
