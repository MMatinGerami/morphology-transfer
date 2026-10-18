"""Download the raw per-plate JUMP cpg0016 profiles (full CellProfiler features, well level) for every
JUMP-Target-2 plate, from the public Cell Painting Gallery bucket (CC0). About 13 MB per plate, 141 plates.

usage: uv run scripts/20_download_jump_target2.py
"""

from __future__ import annotations

import sys
import time
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "jump" / "target2_plates"
BUCKET = "https://cellpainting-gallery.s3.amazonaws.com/cpg0016-jump"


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


def main() -> None:
    plates = pd.read_csv(ROOT / "data" / "raw" / "jump" / "metadata" / "plate.csv")
    t2 = plates[plates.Metadata_PlateType == "TARGET2"]
    rows = []
    for _, r in t2.iterrows():
        url = f"{BUCKET}/{r.Metadata_Source}/workspace/profiles/{r.Metadata_Batch}/{r.Metadata_Plate}/{r.Metadata_Plate}.parquet"
        dest = RAW / r.Metadata_Source / f"{r.Metadata_Plate}.parquet"
        ok = fetch(url, dest)
        rows.append(
            (
                r.Metadata_Source,
                r.Metadata_Batch,
                r.Metadata_Plate,
                ok,
                dest.stat().st_size if ok else 0,
            )
        )
        print(f"{'ok  ' if ok else 'FAIL'} {r.Metadata_Source} {r.Metadata_Plate}")
    pd.DataFrame(rows, columns=["source", "batch", "plate", "ok", "bytes"]).to_csv(
        RAW / "manifest.csv", index=False
    )
    print(f"{sum(r[3] for r in rows)} of {len(rows)} plates downloaded")


if __name__ == "__main__":
    main()
