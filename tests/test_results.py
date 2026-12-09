import csv
import gzip
import json
import unittest
from pathlib import Path
from xml.etree import ElementTree as ET

ROOT=Path(__file__).resolve().parents[1]
TABLES=ROOT/"results/tables"

def read(name,sep="\t"):
    with (TABLES/name).open() as f:
        return list(csv.DictReader(f,delimiter=sep))

class AggregateIntegration(unittest.TestCase):
    def test_plink_filters(self):
        rows=read("coursework_qc.csv",",")
        self.assertEqual(int(rows[0]["variants"]),50971)
        self.assertEqual(int(rows[-2]["variants"]),34348)
        self.assertEqual({r["individuals"] for r in rows},{"89"})

    def test_genotype_agreement(self):
        s=json.loads((TABLES/"genotype_comparison.json").read_text())
        self.assertEqual(s["dosages_compared"],s["qc_people"]*s["qc_variants"])
        self.assertEqual(s["dosage_disagreements"],0)
        self.assertGreater(s["spearman_cellink_lrt_vs_plink_t"],.99999)

    def test_allele_and_transmissions(self):
        with gzip.open(TABLES/"coursework_associations.csv.gz","rt") as f:
            rows=list(csv.DictReader(f))
        self.assertEqual(len(rows),34348)
        lead=next(x for x in rows if x["SNP"]=="rs7903146")
        self.assertAlmostEqual(float(lead["P_adjusted"]),4.337e-6,places=11)
        lead=next(x for x in read("coursework_tdt.csv",",") if x["SNP"]=="rs7903146")
        self.assertEqual((int(lead["T"]),int(lead["U"])),(130,234))

    def test_cohort_score_alignment(self):
        meta=json.loads((ROOT/"results/metadata/cohorts.json").read_text())
        for c,v in meta.items():
            r=read(f"scores_{c}.tsv")
            self.assertEqual(sum(int(x["n_cells"]) for x in r),v["retained"][0])
            self.assertEqual(set(x["cell_type"] for x in r),set(v["cell_types"]))
            self.assertTrue(all(0<float(x["p_matched"])<=float(x["q_matched"])<=1 for x in r))

    def test_gene_rank(self):
        evidence=read("candidate_evidence.tsv")
        self.assertEqual(len(evidence),8)
        self.assertEqual({r["top_shared_type"] for r in evidence},{"beta"})

    def test_graph_integrity(self):
        d=ROOT/"results/networks"
        def table(p):
            with p.open() as f: return list(csv.DictReader(f,delimiter="\t"))
        nodes={r["id"] for r in table(d/"nodes.tsv")}
        edges=table(d/"edges.tsv")
        self.assertTrue(all(r["u"] in nodes and r["v"] in nodes and r["source"].startswith("https://") for r in edges))
        tree=ET.parse(d/"evidence.graphml")
        self.assertEqual(len(tree.findall(".//{*}edge")),len(edges))
        self.assertEqual(len(tree.findall(".//{*}node")),len(nodes))

    def test_enrichment_universe(self):
        for row in read("pathways.tsv"):
            self.assertTrue(0<=int(row["overlap"])<=min(int(row["size"]),int(row["selected"])))
            self.assertTrue(0<=float(row["p"])<=float(row["q"])<=1)

    def test_source_pins(self):
        input_records=json.loads((ROOT/"data/pancreas_sources.json").read_text())
        self.assertEqual(len(input_records),4)
        self.assertTrue(all(len(v["sha256"])==64 and v["bytes"]>0 for v in input_records.values()))
