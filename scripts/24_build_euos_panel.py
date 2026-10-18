"""Build the EU-OPENSCREEN bioactives panel (Wolff et al. 2024, Zenodo 13309566, CC BY 4.0).

Five contexts: FMP_U2OS, FMP_HepG2, IMTM_HepG2, MEDINA_HepG2, USC_HepG2; 2,464 compounds at 10 uM, four
replicate batches (R1 to R4) of seven plates. Processing identical to the JUMP-Target-2 panel: per plate,
robust standardisation on that plate's DMSO wells; feature names mapped to the JUMP convention
(Nuc_ -> Nuclei_, Cyto_ -> Cytoplasm_); compounds matched by InChIKey connectivity layer.

Writes data/processed/stage_c/euos_wells.parquet
usage: uv run scripts/24_build_euos_panel.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "euos"
OUT = ROOT / "data" / "processed" / "stage_c"
MAD_SCALE = 1.4826
ANNOT = {
    "FMP_HepG2": "2022-07-08_Annotation_Bioactives_HepG2.csv",
    "FMP_U2OS": "2023-05-23_Annotation_Bioactives_U2OS_Corrected.csv",
    "IMTM_HepG2": "2023-08-14_Annotation2_IMTM_HepG2.csv",
    "MEDINA_HepG2": "2023-11-28_Annotation_MEDINA_HepG2.csv",
    "USC_HepG2": "2023-11-28_Annotation_USC_HepG2.csv",
}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    eos_pd = (
        pd.read_csv(RAW / "annotations" / "2024-08-02_EOS_pdid.csv").set_index("Metadata_EOS").Metadata_pdid
    )
    cmp = pd.read_csv(RAW / "annotations" / "pd_export_04_2022_2464_compounds_standardized.csv")
    pd_ik = cmp.set_index("pdid").inchikey.str[:14]
    frames = []
    for ctx, ann_file in ANNOT.items():
        ann = pd.read_csv(RAW / "annotations" / ann_file)
        files = sorted((RAW / "aggregated_data" / ctx).glob("*.csv"))
        for f in files:
            df = pd.read_csv(f)
            # some sites encode the replicate batch inside the plate name ("B1001_R1"); normalise
            split = df.Metadata_Plate.astype(str).str.extract(r"^(B\d+)_(R\d+)$")
            has = split[0].notna()
            df.loc[has, "Metadata_Batch"] = split.loc[has, 1]
            df.loc[has, "Metadata_Plate"] = split.loc[has, 0]
            df = df.merge(ann, on=["Metadata_Batch", "Metadata_Plate", "Metadata_Well"], how="left")
            feats = [c for c in df.columns if not c.startswith("Metadata_")]
            dmso = df.Metadata_EOS.eq("DMSO")
            if dmso.sum() < 8:
                print(f"  {ctx} {f.name}: {int(dmso.sum())} DMSO wells, skipped")
                continue
            X = df[feats].to_numpy(float)
            med = np.nanmedian(X[dmso.to_numpy()], axis=0)
            mad = MAD_SCALE * np.nanmedian(np.abs(X[dmso.to_numpy()] - med), axis=0)
            ok = np.isfinite(med) & (mad > 0)
            Z = np.full_like(X, np.nan)
            Z[:, ok] = (X[:, ok] - med[ok]) / mad[ok]
            out = pd.DataFrame(
                Z, columns=[c.replace("Nuc_", "Nuclei_", 1).replace("Cyto_", "Cytoplasm_", 1) for c in feats]
            )
            out.insert(0, "Metadata_Source", ctx)
            out.insert(1, "Metadata_Cell_type", ctx.split("_")[1])
            out.insert(2, "Metadata_Site", ctx.split("_")[0])
            out.insert(
                3,
                "Metadata_Plate",
                ctx + "_" + df.Metadata_Batch.astype(str) + "_" + df.Metadata_Plate.astype(str),
            )
            out.insert(4, "Metadata_Well", df.Metadata_Well.to_numpy())
            out.insert(5, "Metadata_EOS", df.Metadata_EOS.to_numpy())
            out.insert(6, "Metadata_ik14", df.Metadata_EOS.map(eos_pd).map(pd_ik).to_numpy())
            out.insert(7, "Metadata_is_negcon", dmso.to_numpy())
            out.insert(8, "Metadata_cell_count", df.Metadata_Object_Count.to_numpy())
            out.insert(9, "Metadata_dose_uM", df.Metadata_Concentration.to_numpy())
            frames.append(out)
        print(f"{ctx}: {len(files)} plate files")
    panel = pd.concat(frames, ignore_index=True)
    feats = [c for c in panel.columns if not c.startswith("Metadata_")]
    good = [c for c in feats if panel[c].notna().mean() > 0.99]
    panel = panel[[c for c in panel.columns if c.startswith("Metadata_")] + good]
    panel.to_parquet(OUT / "euos_wells.parquet", index=False)
    print(
        f"EU-OS panel: {len(panel)} wells, {panel.Metadata_Plate.nunique()} plates, {len(good)} features kept of {len(feats)}, "
        f"{panel.Metadata_ik14.nunique()} compounds with InChIKey"
    )


if __name__ == "__main__":
    main()
