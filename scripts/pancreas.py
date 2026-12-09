"""Create donor-aware analysis inputs from original Segerstolpe counts and Xin RPKM."""
import argparse
import csv
import gzip
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.decomposition import PCA

ROOT = Path(__file__).resolve().parents[1]
CANDIDATES = ["TCF7L2", "SLC30A8", "KCNJ11", "ABCC8"]
MARKERS = {
    "alpha": "GCG", "beta": "INS", "delta": "SST", "gamma": "PPY",
    "acinar": "PRSS1", "ductal": "KRT19", "endothelial": "PECAM1",
    "mast": "TPSAB1", "epsilon": "GHRL", "stellate": "COL1A1", "MHC class II": "CD74",
}


def metadata(cache):
    seg = pd.read_csv(cache / "seg-sdrf.tsv", sep="\t").set_index("Extract Name")
    seg = pd.DataFrame({
        "donor": seg["Characteristics [individual]"], "age": seg["Characteristics [age]"].astype(int),
        "sex": seg["Characteristics [sex]"],
        "disease": seg["Characteristics [disease]"].map({"normal": "control", "type II diabetes mellitus": "T2D"}),
        "cell_type": seg["Characteristics [inferred cell type]"].str.removesuffix(" cell").replace("PSC", "stellate"),
        "quality": seg["Characteristics [submitted single cell quality]"],
    })
    fields = {}
    with gzip.open(cache / "xin-metadata.gz", "rt") as f:
        for row in csv.reader(f, delimiter="\t"):
            if not row:
                continue
            if row[0] == "!Sample_title":
                names = ["Sample_" + x.rsplit(" ", 1)[-1] for x in row[1:]]
            if row[0] == "!Sample_characteristics_ch1":
                fields[row[1].split(": ", 1)[0]] = [x.split(": ", 1)[1] for x in row[1:]]
    xin = pd.DataFrame(fields, index=names).rename(columns={"donor id": "donor", "gender": "sex", "condition": "disease", "cell subtype": "cell_type"})
    xin["sex"] = xin.sex.map({"M": "male", "F": "female"})
    xin["age"] = xin.age.astype(int)
    xin["disease"] = xin.disease.replace("non-diabetic", "control")
    xin["cell_type"] = xin.cell_type.replace("PP", "gamma")
    keys = ["age", "sex", "disease"]
    assert seg[keys].notna().all().all() and xin[keys].notna().all().all()
    xin["ambiguous_overlap"] = pd.MultiIndex.from_frame(xin[keys]).isin(pd.MultiIndex.from_frame(seg[keys]))
    return seg, xin


def read_matrix(path, cohort, symbol_map=None):
    """Stream gene rows to sparse blocks, keeping peak memory independent of text size."""
    blocks, block, genes = [], [], []
    source = gzip.open(path, "rt") if cohort == "Xin" else path.open()
    with source as f:
        cells = f.readline().strip().split("\t")[1:]
        n = len(cells)
        for line in f:
            if cohort == "Xin":
                gid, values = line.rstrip().split("\t", 1)
                name = symbol_map.get(gid, "")
                values = np.fromstring(values, sep="\t", dtype=np.float32)
            else:
                name, _, data = line.rstrip().split("\t", 2)
                values = np.fromstring(data, sep="\t", dtype=np.float32)
                if len(values) != 2 * n:
                    raise ValueError("Unexpected RPKM/count block widths")
                values = values[n:]
            if len(values) != n or not np.isfinite(values).all() or np.any(values < 0):
                raise ValueError("Invalid expression matrix row")
            if cohort == "Segerstolpe" and np.any(values != np.floor(values)):
                raise ValueError("Noninteger value in the submitted count block")
            genes.append(name)
            block.append(values)
            if len(block) == 128:
                blocks.append(sparse.csr_matrix(np.stack(block)))
                block.clear()
    if block:
        blocks.append(sparse.csr_matrix(np.stack(block)))
    return sparse.vstack(blocks).T.tocsr(), pd.Index(cells), pd.Index(genes)


def prepare(cache, cohort, meta):
    if cohort == "Xin":
        mapping = pd.read_csv(ROOT / "data/xin_entrez_symbols.tsv", sep="\t", dtype=str)
        lookup = dict(zip(mapping.gene_id, mapping.gene))
        x, ids, genes = read_matrix(cache / "xin-rpkm.gz", cohort, lookup)
    else:
        x, ids, genes = read_matrix(cache / "seg.tsv", cohort)
    if not ids.is_unique or not meta.index.is_unique or set(ids) != set(meta.index):
        raise ValueError("Sample IDs do not align one-to-one with source metadata")
    m = meta.loc[ids].copy()
    keep_rows = (m.cell_type.isin(MARKERS) & m.quality.eq("OK")) if cohort == "Segerstolpe" else ~m.ambiguous_overlap
    keep_genes = (~genes.duplicated(keep=False) & (genes != "") & ~genes.str.startswith(("ERCC-", "EGFP", "eGFP")))
    source_dimensions = x.shape
    x = x[keep_rows.to_numpy()][:, keep_genes]
    m, genes = m.loc[keep_rows], genes[keep_genes]
    nfeatures = x.getnnz(axis=1)
    eligible = nfeatures >= 200
    x, m = x[eligible], m.iloc[np.flatnonzero(eligible)].copy()
    detected = x.getnnz(axis=0) > 0
    x, genes = x[:, detected], genes[detected]
    totals = np.asarray(x.sum(axis=1)).ravel()
    mitochondrial = genes.str.startswith("MT-")
    mito = np.asarray(x[:, mitochondrial].sum(axis=1)).ravel()/totals if mitochondrial.any() else np.full(len(m),np.nan)
    obs = m[["donor", "cell_type", "disease"]].copy()
    obs["n_genes"] = nfeatures[eligible]
    obs["mitochondrial_fraction"] = mito
    obs["total_source_expression"] = totals
    a = ad.AnnData(X=x.copy(), obs=obs, var=pd.DataFrame(index=genes))
    source_layer = "counts" if cohort == "Segerstolpe" else "rpkm"
    a.layers[source_layer] = x
    a.X = x.multiply((10000 / totals)[:, None]).tocsr()
    np.log1p(a.X.data, out=a.X.data)
    means = np.asarray(a.X.mean(axis=0)).ravel()
    var = np.asarray(a.X.power(2).mean(axis=0)).ravel() - means**2
    selected = np.argsort(var, kind="stable")[-min(1500, a.n_vars):]
    a.obsm["X_pca"] = PCA(n_components=30, random_state=17, svd_solver="randomized").fit_transform(a.X[:, selected].toarray())
    a.uns["source_layer"] = source_layer
    a.uns["source_dimensions"] = list(source_dimensions)
    a.uns["low_complexity_removed"] = int((~eligible).sum())
    a.write_h5ad(cache / f"{cohort}.h5ad", compression="lzf")
    return a, m


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--cohort", choices=["Xin", "Segerstolpe"], required=True)
    args = parser.parse_args()
    seg, xin = metadata(args.cache)
    a, _ = prepare(args.cache, args.cohort, xin if args.cohort == "Xin" else seg)
    print(args.cohort, a.shape, a.obs.donor.nunique())


if __name__ == "__main__":
    main()
