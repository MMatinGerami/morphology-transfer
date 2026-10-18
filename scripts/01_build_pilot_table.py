"""Build the Stage A well table from the JUMP pilot profiles.

Reads the per-plate `normalized_feature_select_negcon_batch` profiles (features) and the `augmented`
profiles (cell-count proxy), keeps plates passing the pre-registered filter (amendment A1), attaches the
experiment metadata, and writes one parquet of wells with a common feature set per perturbation type.

Feature sets differ between plates because feature selection was done per batch. Within each perturbation
type (compound, crispr, orf) the intersection of features over all kept plates is used; the counts are
written to results/tables/pilot_feature_counts.csv.

usage: uv run scripts/01_build_pilot_table.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "cpg0000"
OUT = ROOT / "data" / "processed"
TABLES = ROOT / "results" / "tables"
import os

FEAT_VARIANT = os.environ.get("PILOT_VARIANT", "normalized_feature_select_negcon_batch")
FALLBACK_VARIANT = "normalized_negcon"
SUFFIX = os.environ.get("PILOT_SUFFIX", "")


def plate_filter(meta: pd.DataFrame) -> pd.DataFrame:
    keep = (
        (meta.Density == 100)
        & (meta.Antibiotics == "absent")
        & (meta.Time_delay == "Day0")
        & (meta.Times_imaged == 1)
        & ~meta.Batch.str.endswith("_DL")  # DeepProfiler re-processing of the same plates
    )
    return meta[keep].copy()


def load_plate(batch: str, plate: str) -> tuple[pd.DataFrame, str] | tuple[None, str]:
    for variant in (FEAT_VARIANT, FALLBACK_VARIANT):
        path = RAW / "profiles" / batch / f"{plate}_{variant}.csv.gz"
        if path.exists():
            return pd.read_csv(path), variant
    return None, "missing"


def cell_count_proxy(batch: str, plate: str) -> pd.Series | None:
    path = RAW / "profiles" / batch / f"{plate}_augmented.csv.gz"
    if not path.exists():
        return None
    aug = pd.read_csv(path, usecols=["Metadata_Well", "Cells_Number_Object_Number"])
    # ObjectNumber restarts at 1 in every image; its per-well mean m gives about (n + 1) / 2 cells per field
    return aug.set_index("Metadata_Well")["Cells_Number_Object_Number"].mul(2).sub(1)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    TABLES.mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(RAW / "metadata" / "experiment-metadata.tsv", sep="\t")
    kept = plate_filter(meta)
    print(f"{len(kept)} of {len(meta)} plates pass the filter")

    frames = []
    variants = []
    for _, row in kept.iterrows():
        df, variant = load_plate(row.Batch, row.Assay_Plate_Barcode)
        variants.append((row.Assay_Plate_Barcode, variant))
        if df is None:
            print(f"  missing profiles for {row.Assay_Plate_Barcode}")
            continue
        df["Metadata_Batch"] = row.Batch
        df["Metadata_Perturbation"] = row.Perturbation
        df["Metadata_Cell_type"] = row.Cell_type
        df["Metadata_Cell_line"] = row.Cell_line
        df["Metadata_Time"] = row.Time
        df["Metadata_Anomaly"] = row.Anomaly
        df["Metadata_profile_variant"] = variant
        cc = cell_count_proxy(row.Batch, row.Assay_Plate_Barcode)
        df["Metadata_cell_count_proxy"] = df.Metadata_Well.map(cc).to_numpy() if cc is not None else np.nan
        frames.append(df)

    pd.DataFrame(variants, columns=["plate", "variant"]).to_csv(
        TABLES / "pilot_plate_variants.csv", index=False
    )

    # Harmonise features within each perturbation type: intersection over plates.
    counts = []
    out_frames = []
    for ptype, group in pd.concat(frames, ignore_index=True).groupby("Metadata_Perturbation"):
        plates = [g for _, g in group.groupby("Metadata_Plate")]
        feats = None
        for g in plates:
            f = {
                c
                for c in g.columns
                if not c.startswith("Metadata_") and g[c].notna().all() and g[c].std() > 0
            }
            feats = f if feats is None else feats & f
        feats = sorted(feats)
        counts.append((ptype, len(plates), len(feats)))
        meta_cols = [c for c in group.columns if c.startswith("Metadata_")]
        out_frames.append(group[meta_cols + feats])
        print(f"{ptype}: {len(plates)} plates, {len(feats)} shared features")

    pd.DataFrame(counts, columns=["perturbation_type", "n_plates", "n_shared_features"]).to_csv(
        TABLES / f"pilot_feature_counts{SUFFIX}.csv", index=False
    )
    for ptype, frame in zip([c[0] for c in counts], out_frames, strict=True):
        frame.to_parquet(OUT / f"pilot_wells_{ptype}{SUFFIX}.parquet", index=False)
        print(f"wrote pilot_wells_{ptype}.parquet: {frame.shape}")


if __name__ == "__main__":
    main()
