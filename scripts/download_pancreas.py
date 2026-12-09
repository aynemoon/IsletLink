"""Download the two original pancreas cohorts to a user-selected private cache."""
import argparse
import hashlib
import json
import os
import shutil
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

EBI = "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/061/E-MTAB-5061/Files/"
GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE81nnn/GSE81608/"
INPUTS = {
    "seg.tsv": EBI + "pancreas_refseq_rpkms_counts_3514sc.txt",
    "seg-sdrf.tsv": EBI + "E-MTAB-5061.sdrf.txt",
    "xin-metadata.gz": GEO + "matrix/GSE81608_series_matrix.txt.gz",
    "xin-rpkm.gz": GEO + "suppl/GSE81608_human_islets_rpkm.txt.gz",
}


def ranged_download(url, target):
    """Fetch the 690 MiB primary matrix using verifiable, restartable HTTP ranges."""
    total = 722957491  # E-MTAB-5061 BioStudies manifest, bytes
    with target.open("wb") as stream:
        def fetch(start):
            end = min(start + 8 * 1024**2, total) - 1
            query = urllib.request.Request(f"{url}?part={start}", headers={"Range": f"bytes={start}-{end}"})
            for attempt in range(5):
                try:
                    with urllib.request.urlopen(query, timeout=100) as response:
                        if response.headers.get("Content-Range") != f"bytes {start}-{end}/{total}":
                            raise ValueError("Unexpected byte range from source")
                        chunk = response.read()
                    if len(chunk) != end - start + 1:
                        raise ValueError("Truncated byte range")
                    os.pwrite(stream.fileno(), chunk, start)
                    return
                except (OSError, ValueError):
                    if attempt == 4:
                        raise
                    time.sleep(2**attempt)
        with ThreadPoolExecutor(6) as pool:
            list(pool.map(fetch, range(0, total, 8 * 1024**2)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    records = json.loads((Path(__file__).resolve().parents[1] / "data/pancreas_sources.json").read_text())
    for name, url in INPUTS.items():
        dest = args.cache / name
        if not dest.exists():
            tmp = dest.with_suffix(".partial")
            if name == "seg.tsv":
                ranged_download(url, tmp)
            else:
                with urllib.request.urlopen(url, timeout=180) as source, tmp.open("wb") as out:
                    shutil.copyfileobj(source, out)
            tmp.replace(dest)
        with dest.open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != records[name]["sha256"]:
                raise ValueError(f"{name} checksum mismatch; check the source revision")
        print(f"Verified {name}")


if __name__ == "__main__":
    main()
