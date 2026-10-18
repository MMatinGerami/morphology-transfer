"""Download the JUMP pilot (cpg0000 / CPJUMP1) well-level profiles and metadata.

Source: github.com/jump-cellpainting/2024_Chandrasekaran_NatureMethods_CPJUMP1 (data CC0-1.0).
Two files per plate: the `normalized_feature_select_negcon_batch` profiles (features) and the
`augmented` profiles (metadata incl. cell count). Plus experiment metadata and JUMP-Target plate maps.

usage: uv run scripts/00_download_pilot.py [--batches all|main]
"""

from __future__ import annotations

import argparse
import hashlib
import sys
import time
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "cpg0000"
REPO = "https://github.com/jump-cellpainting/2024_Chandrasekaran_NatureMethods_CPJUMP1/raw/main"
TARGET = "https://raw.githubusercontent.com/jump-cellpainting/JUMP-Target/master"
VARIANTS = ("normalized_feature_select_negcon_batch", "normalized_negcon", "augmented")
META_FILES = {
    "experiment-metadata.tsv": f"{REPO}/benchmark/output/experiment-metadata.tsv",
    "JUMP-Target-1_compound_metadata.tsv": f"{TARGET}/JUMP-Target-1_compound_metadata.tsv",
    "JUMP-Target-1_compound_platemap.tsv": f"{TARGET}/JUMP-Target-1_compound_platemap.tsv",
    "JUMP-Target-1_crispr_metadata.tsv": f"{TARGET}/JUMP-Target-1_crispr_metadata.tsv",
    "JUMP-Target-1_crispr_platemap.tsv": f"{TARGET}/JUMP-Target-1_crispr_platemap.tsv",
    "JUMP-Target-1_orf_metadata.tsv": f"{TARGET}/JUMP-Target-1_orf_metadata.tsv",
    "JUMP-Target-1_orf_platemap.tsv": f"{TARGET}/JUMP-Target-1_orf_platemap.tsv",
}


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
    ap = argparse.ArgumentParser()
    ap.add_argument("--batches", default="all", choices=["all", "main"])
    args = ap.parse_args()

    RAW.mkdir(parents=True, exist_ok=True)
    for name, url in META_FILES.items():
        ok = fetch(url, RAW / "metadata" / name)
        print(("ok   " if ok else "FAIL ") + name)

    meta = pd.read_csv(RAW / "metadata" / "experiment-metadata.tsv", sep="\t")
    if args.batches == "main":
        meta = meta[meta.Batch == "2020_11_04_CPJUMP1"]
    print(f"{len(meta)} plates to fetch")

    manifest = []
    for _, row in meta.iterrows():
        batch, plate = row.Batch, row.Assay_Plate_Barcode
        for variant in VARIANTS:
            fname = f"{plate}_{variant}.csv.gz"
            url = f"{REPO}/profiles/{batch}/{plate}/{fname}"
            dest = RAW / "profiles" / batch / fname
            ok = fetch(url, dest)
            if ok:
                manifest.append((batch, plate, variant, dest.stat().st_size, md5(dest)))
            else:
                print(f"FAIL {fname}", file=sys.stderr)
        print(f"  {plate} done")

    pd.DataFrame(manifest, columns=["batch", "plate", "variant", "bytes", "md5"]).to_csv(
        RAW / "profiles_manifest.csv", index=False
    )
    print(f"downloaded {len(manifest)} files; manifest written")


if __name__ == "__main__":
    main()
