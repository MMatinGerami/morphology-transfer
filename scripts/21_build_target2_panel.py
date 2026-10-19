"""Build the JUMP-Target-2 panel with the pilot's processing recipe (prereg C1).

For every Target-2 plate (nine sources, U2OS, 48 h): robust-standardise each feature on that plate's DMSO
wells (median, MAD), keep the named features shared with the pilot's feature-selected set, and write one
well-level parquet. No cross-plate or cross-source correction is applied.

Writes data/processed/stage_c/jump_target2_wells.parquet and results/tables/target2_panel_features.csv.

usage: uv run scripts/21_build_target2_panel.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "jump"
OUT = ROOT / "data" / "processed" / "stage_c"
TABLES = ROOT / "results" / "tables"
DMSO_JCP = "JCP2022_033924"
MAD_SCALE = 1.4826


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    manifest = pd.read_csv(RAW / "target2_plates" / "manifest.csv")
    manifest = manifest[manifest.ok]
    well = pd.read_csv(RAW / "metadata" / "well.csv")
    comp = pd.read_csv(RAW / "metadata" / "compound.csv")
    jcp_to_ik = comp.set_index("Metadata_JCP2022").Metadata_InChIKey.str[:14]
    pilot_feats = [
        c
        for c in pq.ParquetFile(
            ROOT / "data" / "processed" / "pilot_wells_compound.parquet"
        ).schema_arrow.names
        if not c.startswith("Metadata_")
    ]

    frames = []
    feat_sets = []
    for _, r in manifest.iterrows():
        path = RAW / "target2_plates" / r.source / f"{r.plate}.parquet"
        df = pd.read_parquet(path)
        feats = [c for c in df.columns if c in set(pilot_feats)]
        meta = well[(well.Metadata_Source == r.source) & (well.Metadata_Plate == r.plate)][
            ["Metadata_Well", "Metadata_JCP2022"]
        ]
        df = df.merge(meta, on="Metadata_Well", how="left")
        dmso = df.Metadata_JCP2022.eq(DMSO_JCP)
        if dmso.sum() < 8:
            print(f"  {r.source} {r.plate}: only {int(dmso.sum())} DMSO wells, skipped")
            continue
        X = df[feats].to_numpy(float)
        med = np.nanmedian(X[dmso.to_numpy()], axis=0)
        mad = MAD_SCALE * np.nanmedian(np.abs(X[dmso.to_numpy()] - med), axis=0)
        ok = np.isfinite(med) & (mad > 0)
        Z = np.full_like(X, np.nan)
        Z[:, ok] = (X[:, ok] - med[ok]) / mad[ok]
        out = pd.DataFrame(Z, columns=feats)
        out.insert(0, "Metadata_Source", r.source)
        out.insert(1, "Metadata_Batch", r.batch)
        out.insert(2, "Metadata_Plate", r.plate)
        out.insert(3, "Metadata_Well", df.Metadata_Well.to_numpy())
        out.insert(4, "Metadata_JCP2022", df.Metadata_JCP2022.to_numpy())
        out.insert(5, "Metadata_ik14", df.Metadata_JCP2022.map(jcp_to_ik).to_numpy())
        out.insert(6, "Metadata_is_negcon", dmso.to_numpy())
        count_col = next(
            (
                c
                for c in (
                    "Cells_Number_Object_Number",
                    "Cytoplasm_Number_Object_Number",
                    "Nuclei_Number_Object_Number",
                )
                if c in df
            ),
            None,
        )
        if (
            count_col is not None
        ):  # same construction as the pilot proxy: per-well mean object number gives (n + 1) / 2
            out.insert(7, "Metadata_cell_count_proxy", df[count_col].mul(2).sub(1).to_numpy())
        frames.append(out)
        feat_sets.append(set(np.array(feats)[ok]))
    panel = pd.concat(frames, ignore_index=True)
    common = sorted(set.intersection(*feat_sets))
    meta_cols = [c for c in panel.columns if c.startswith("Metadata_")]
    panel = panel[meta_cols + common]
    panel.to_parquet(OUT / "jump_target2_wells.parquet", index=False)
    pd.DataFrame({"feature": common}).to_csv(TABLES / "target2_panel_features.csv", index=False)
    print(
        f"panel: {len(panel)} wells, {panel.Metadata_Plate.nunique()} plates, {panel.Metadata_Source.nunique()} sources, "
        f"{len(common)} features shared with the pilot (pilot has {len(pilot_feats)}), "
        f"{panel.Metadata_ik14.nunique()} compounds"
    )


if __name__ == "__main__":
    main()
