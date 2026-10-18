"""Download Stage B inputs: LINCS Cell Painting (A549) batch-1 plate profiles and plate maps.

Profiles come from the public Cell Painting Gallery bucket (cpg0004-lincs, CC0); plate maps and the
compound annotation map from github.com/broadinstitute/lincs-cell-painting. JUMP assembled profiles and
RxRx3-core were fetched separately (see data/raw/MANIFEST.md).

usage: uv run scripts/10_download_stage_b.py
"""

from __future__ import annotations

import hashlib
import sys
import time
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "lincs"
BATCH = "2016_04_01_a549_48hr_batch1"
BUCKET = "https://cellpainting-gallery.s3.amazonaws.com/cpg0004-lincs/broad/workspace/profiles"
GH = "https://raw.githubusercontent.com/broadinstitute/lincs-cell-painting/master"
VARIANTS = ("normalized_dmso", "augmented")


def fetch(url: str, dest: Path, retries: int = 3) -> bool:
    if dest.exists() and dest.stat().st_size > 0:
        return True
    dest.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(retries):
        try:
            urllib.request.urlretrieve(url, dest)
            return True
        except Exception as exc:  # noqa: BLE001
            print(f"  retry {attempt + 1} for {dest.name}: {exc}", file=sys.stderr)
            time.sleep(2 * (attempt + 1))
    return False


def md5(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    meta = RAW / "metadata"
    fetch(f"{GH}/metadata/platemaps/{BATCH}/barcode_platemap.csv", meta / "barcode_platemap.csv")
    fetch(
        f"{GH}/metadata/moa/repurposing_info_external_moa_map_resolved.tsv",
        meta / "repurposing_info_external_moa_map_resolved.tsv",
    )
    fetch(f"{GH}/metadata/moa/repurposing_info_long.tsv", meta / "repurposing_info_long.tsv")
    bc = pd.read_csv(meta / "barcode_platemap.csv")
    for pm in bc.Plate_Map_Name.unique():
        fetch(f"{GH}/metadata/platemaps/{BATCH}/platemap/{pm}.txt", meta / "platemap" / f"{pm}.txt")
    print(f"{len(bc)} plates, {bc.Plate_Map_Name.nunique()} plate maps")
    manifest = []
    for plate in bc.Assay_Plate_Barcode:
        for variant in VARIANTS:
            fname = f"{plate}_{variant}.csv.gz"
            dest = RAW / "profiles" / BATCH / fname
            ok = fetch(f"{BUCKET}/{BATCH}/{plate}/{fname}", dest)
            if ok:
                manifest.append((plate, variant, dest.stat().st_size, md5(dest)))
            else:
                print(f"FAIL {fname}", file=sys.stderr)
        print(f"  {plate} done")
    pd.DataFrame(manifest, columns=["plate", "variant", "bytes", "md5"]).to_csv(
        RAW / "profiles_manifest.csv", index=False
    )
    print(f"downloaded {len(manifest)} files")


if __name__ == "__main__":
    main()
