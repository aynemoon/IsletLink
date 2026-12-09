"""Run the documented PLINK 2 example against cellink's upstream synthetic fixture."""
import argparse
import inspect
import json
import tempfile
from importlib.metadata import version
from pathlib import Path
from urllib.request import urlretrieve

import cellink as cl
import numpy as np
import pgenlib
from cellink.tl.external import run_scdrs, run_seismic


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results/metadata/cellink.json"))
    args = parser.parse_args()
    base = "https://raw.githubusercontent.com/theislab/cellink/v0.3.0/tests/data/"
    with tempfile.TemporaryDirectory() as work:
        prefix = Path(work) / "simulated_genotype_calls"
        for ext in (".pgen", ".pvar", ".psam"):
            urlretrieve(base + prefix.name + ext, prefix.with_suffix(ext))
        dest = str(prefix) + ".zarr"
        cl.io.stream_pgen_to_zarr(str(prefix), dest)
        adata = cl.io.read_pgen_zarr(dest)
        calls = adata.X.compute()
        reader = pgenlib.PgenReader(bytes(prefix.with_suffix(".pgen")))
        expected = np.empty(calls.shape, dtype=np.int8)
        reader.read_range(0, calls.shape[1], geno_int_out=expected, sample_maj=1)
        reader.close()
        np.testing.assert_array_equal(calls, np.where(expected < 0, np.nan, expected))
        signatures = {f.__name__: str(inspect.signature(f)) for f in (
            cl.io.read_plink, cl.io.read_bgen, cl.io.stream_pgen_to_zarr, cl.io.read_pgen_zarr,
            cl.at.GWAS, run_scdrs, run_seismic
        )}
        info = {"version": version("cellink-tools"), "scdrs": version("scdrs"), "fixture": base,
                "shape": list(calls.shape), "validated_calls": int(calls.size), "signatures": signatures}
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(info, indent=2) + "\n")

if __name__ == "__main__":
    main()
