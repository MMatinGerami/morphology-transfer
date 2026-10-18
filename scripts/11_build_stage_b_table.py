"""Build the Stage B context tables (pre-registered in prereg section B1).

Writes to data/processed/stage_b/:
  jump_wells.parquet      well-level JUMP-U2OS profiles (737 harmonised features) for the compounds shared
                          with LINCS or RxRx3-core, the JUMP-Target-2 compounds, and DMSO wells
  lincs_wells.parquet     well-level LINCS-A549 profiles normalised to DMSO, all plates of batch 1, with
                          dose and InChIKey14
  rxrx3_wells.parquet     well-level RxRx3-core HUVEC OpenPhenom embeddings, centred and scaled per plate
                          on intron-control wells, with dose and InChIKey14
  compounds.csv           the compound key table: ik14, JCP id, broad ids, SMILES, scaffold, presence per
                          context

usage: uv run scripts/11_build_stage_b_table.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from morphology_transfer import concordance as cc

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "data" / "processed" / "stage_b"
LINCS_BATCH = "2016_04_01_a549_48hr_batch1"
DMSO_IK14 = "IAZDPXIOMUYVGZ"


def ik14_from_smiles(smiles: pd.Series) -> pd.Series:
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    out = []
    for s in smiles:
        if not isinstance(s, str):
            out.append(None)
            continue
        mol = Chem.MolFromSmiles(s.split(" |")[0])
        out.append(Chem.MolToInchiKey(mol)[:14] if mol else None)
    return pd.Series(out, index=smiles.index)


def build_lincs() -> pd.DataFrame:
    """LINCS batch-1 profiles normalised to DMSO. The files carry their own metadata (broad sample, dose,
    InChIKey14, MoA, target); the cell-count proxy is taken from the augmented file as in Stage A."""
    meta = RAW / "lincs" / "metadata"
    bc = pd.read_csv(meta / "barcode_platemap.csv")
    frames = []
    for plate in bc.Assay_Plate_Barcode:
        path = RAW / "lincs" / "profiles" / LINCS_BATCH / f"{plate}_normalized_dmso.csv.gz"
        if not path.exists():
            print(f"  missing {path.name}")
            continue
        df = pd.read_csv(path)
        aug = RAW / "lincs" / "profiles" / LINCS_BATCH / f"{plate}_augmented.csv.gz"
        if aug.exists():
            a = pd.read_csv(aug, usecols=["Metadata_Well", "Cells_Number_Object_Number"])
            df["Metadata_cell_count_proxy"] = df.Metadata_Well.map(
                a.set_index("Metadata_Well").Cells_Number_Object_Number.mul(2).sub(1)
            ).to_numpy()
        else:
            df["Metadata_cell_count_proxy"] = np.nan
        frames.append(df)
    lincs = pd.concat(frames, ignore_index=True)
    lincs["Metadata_ik14"] = lincs.Metadata_InChIKey14
    lincs["Metadata_dose_uM"] = lincs.Metadata_mmoles_per_liter
    lincs["Metadata_is_negcon"] = lincs.Metadata_pert_type.eq("control")
    feats = [c for c in lincs.columns if not c.startswith("Metadata_")]
    good = [c for c in feats if lincs[c].notna().all() and lincs[c].std() > 0]
    lincs = lincs[[c for c in lincs.columns if c.startswith("Metadata_")] + good]
    print(
        f"LINCS: {len(lincs)} wells, {lincs.Metadata_Plate.nunique()} plates, {len(good)} features, "
        f"{lincs.Metadata_ik14.nunique()} compounds with InChIKey, {int(lincs.Metadata_is_negcon.sum())} DMSO wells"
    )
    return lincs


def build_rxrx3() -> pd.DataFrame:
    meta = pd.read_csv(RAW / "rxrx3_core" / "metadata_rxrx3_core.csv", low_memory=False)
    emb = pq.read_table(RAW / "rxrx3_core" / "OpenPhenom_rxrx3_core_embeddings.parquet").to_pandas()
    feats = [c for c in emb.columns if c.startswith("feature_")]
    df = meta.merge(emb, on="well_id", how="inner")
    df["plate_key"] = df.experiment_name + "_" + df.plate.astype(str)
    is_control = df.well_type_label.eq("Intron controls")
    # keep compound plates: plates that contain at least one compound well
    comp_plate_keys = set(df.loc[df.perturbation_type == "COMPOUND", "plate_key"])
    df = df[
        df.plate_key.isin(comp_plate_keys) & (df.perturbation_type.eq("COMPOUND") | is_control)
    ].copy()
    is_control = df.well_type_label.eq("Intron controls")
    X = df[feats].to_numpy(float)
    out = np.empty_like(X)
    for idx in df.groupby("plate_key").indices.values():
        ctrl = idx[is_control.to_numpy()[idx]]
        if len(ctrl) < 4:
            ctrl = idx
        mu = X[ctrl].mean(axis=0)
        sd = X[ctrl].std(axis=0) + 1e-6
        out[idx] = (X[idx] - mu) / sd
    df[feats] = out
    df["Metadata_ik14"] = ik14_from_smiles(df.SMILES)
    df = df.rename(
        columns={
            "treatment": "Metadata_treatment",
            "concentration": "Metadata_dose_uM",
            "plate_key": "Metadata_Plate",
            "well_id": "Metadata_well_id",
            "SMILES": "Metadata_SMILES",
        }
    )
    df["Metadata_is_negcon"] = is_control.to_numpy()
    keep = [c for c in df.columns if c.startswith("Metadata_")] + feats
    df = df[keep]
    print(
        f"RxRx3: {len(df)} wells on {df.Metadata_Plate.nunique()} compound plates, "
        f"{df.Metadata_ik14.nunique()} compounds with InChIKey, {int(df.Metadata_is_negcon.sum())} control wells"
    )
    return df


def build_jump(ik14_wanted: set[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    comp = pd.read_csv(RAW / "jump" / "metadata" / "compound.csv")
    comp["ik14"] = comp.Metadata_InChIKey.str[:14]
    plate = pd.read_csv(RAW / "jump" / "metadata" / "plate.csv")
    pf = pq.ParquetFile(RAW / "jump" / "compound_profiles_var_mad_int_featselect_harmony.parquet")
    meta_cols = ["Metadata_Source", "Metadata_Plate", "Metadata_Well", "Metadata_JCP2022"]
    m = pf.read(columns=meta_cols).to_pandas()
    m = m.merge(
        plate[["Metadata_Source", "Metadata_Plate", "Metadata_PlateType"]],
        on=["Metadata_Source", "Metadata_Plate"],
        how="left",
    )
    m["Metadata_ik14"] = m.Metadata_JCP2022.map(comp.set_index("Metadata_JCP2022").ik14)
    target2 = set(m.loc[m.Metadata_PlateType == "TARGET2", "Metadata_JCP2022"])
    keep = (
        m.Metadata_ik14.isin(ik14_wanted)
        | m.Metadata_JCP2022.isin(target2)
        | m.Metadata_ik14.eq(DMSO_IK14)
    )
    idx = np.where(keep.to_numpy())[0]
    print(f"JUMP: keeping {len(idx)} of {len(m)} wells")
    feats = [c for c in pf.schema_arrow.names if c.startswith("X_")]
    table = pf.read(columns=feats)
    X = table.take(idx).to_pandas()
    jump = pd.concat([m.iloc[idx].reset_index(drop=True), X.reset_index(drop=True)], axis=1)
    jump["Metadata_is_negcon"] = jump.Metadata_ik14.eq(DMSO_IK14)
    jump["Metadata_is_target2"] = jump.Metadata_JCP2022.isin(target2)
    return jump, comp


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    lincs = build_lincs()
    rxrx3 = build_rxrx3()
    wanted = set(lincs.Metadata_ik14.dropna()) | set(rxrx3.Metadata_ik14.dropna())
    jump, comp = build_jump(wanted)
    lincs.to_parquet(OUT / "lincs_wells.parquet", index=False)
    rxrx3.to_parquet(OUT / "rxrx3_wells.parquet", index=False)
    jump.to_parquet(OUT / "jump_wells.parquet", index=False)

    # compound key table
    j = comp[comp.ik14.isin(set(jump.Metadata_ik14.dropna()))].drop_duplicates("ik14")[
        ["ik14", "Metadata_JCP2022", "Metadata_SMILES"]
    ]
    j = j.rename(columns={"Metadata_JCP2022": "jcp", "Metadata_SMILES": "smiles"})
    key = pd.DataFrame({"ik14": sorted(wanted | set(j.ik14))})
    key = key.merge(j, on="ik14", how="left")
    key["in_jump"] = key.ik14.isin(set(jump.Metadata_ik14.dropna()))
    key["in_lincs"] = key.ik14.isin(set(lincs.Metadata_ik14.dropna()))
    key["in_rxrx3"] = key.ik14.isin(set(rxrx3.Metadata_ik14.dropna()))
    key["is_target2"] = key.ik14.isin(set(jump.loc[jump.Metadata_is_target2, "Metadata_ik14"]))
    key["scaffold"] = cc.murcko_scaffolds(key.smiles)
    key.to_csv(OUT / "compounds.csv", index=False)
    print(key[["in_jump", "in_lincs", "in_rxrx3", "is_target2"]].sum())
    print("three-way:", int((key.in_jump & key.in_lincs & key.in_rxrx3).sum()))


if __name__ == "__main__":
    main()
