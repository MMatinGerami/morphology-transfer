"""Stage D follow-up: is the HepG2 prediction gain (network minus copying) biology, or the network learning
the HepG2 generic response and the toxicity axis?

Three checks on the per-compound results of scripts/32:
 (a) gain by HepG2 relative cell count tercile (EU-OS has measured cell counts);
 (b) gain after removing the HepG2 generic response (leave-one-out mean over compounds) from both the
     predictions and the truths before retrieval;
 (c) gain after regressing every feature on the HepG2 cell count within plate (count-residualised truth).
usage: uv run scripts/34_prediction_decomposition.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold

from morphology_transfer import concordance as cc

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
TABLES = ROOT / "results" / "tables"
SEED = 20261018


def feats_of(df):
    return [c for c in df.columns if not c.startswith("Metadata_")]


def consensus(df, feats):
    t = df[df.Metadata_ik14.notna() & ~df.Metadata_is_negcon]
    return cc.consensus(t[feats].to_numpy(), t.Metadata_ik14.to_numpy())


def retrieval(pred, truth):
    sim = cc.cosine_matrix(pred, truth)
    diag = np.diag(sim).copy()
    off = sim.copy()
    np.fill_diagonal(off, np.nan)
    p = (1 + np.nansum(off >= diag[:, None], axis=1)) / sim.shape[1]
    return p, diag


def mlp_fit_predict(Xtr, Ytr, Xte):
    import torch

    torch.manual_seed(SEED)
    device = "mps" if torch.backends.mps.is_available() else "cpu"
    xt, yt = (
        torch.tensor(Xtr, dtype=torch.float32, device=device),
        torch.tensor(Ytr, dtype=torch.float32, device=device),
    )
    model = torch.nn.Sequential(
        torch.nn.Linear(Xtr.shape[1], 256),
        torch.nn.GELU(),
        torch.nn.Dropout(0.1),
        torch.nn.Linear(256, Ytr.shape[1]),
    ).to(device)
    opt = torch.optim.Adam(model.parameters(), lr=1e-3, weight_decay=1e-4)
    rng = np.random.default_rng(SEED)
    for _ in range(40):
        model.train()
        perm = rng.permutation(len(Xtr))
        for s in range(0, len(perm), 128):
            idx = torch.tensor(perm[s : s + 128], device=device)
            loss = 1 - torch.nn.functional.cosine_similarity(model(xt[idx]), yt[idx]).mean()
            opt.zero_grad()
            loss.backward()
            opt.step()
    model.eval()
    with torch.no_grad():
        return model(torch.tensor(Xte, dtype=torch.float32, device=device)).cpu().numpy()


def main():
    euos = pd.read_parquet(PROC / "stage_c" / "euos_wells.parquet")
    panel_feats = feats_of(
        pd.read_parquet(PROC / "stage_c" / "jump_target2_wells.parquet", columns=None).iloc[:1]
    )
    feats = [f for f in panel_feats if f in euos.columns]
    euos = euos.dropna(subset=feats).reset_index(drop=True)
    euos[feats] = euos[feats].clip(-50, 50)
    euos = cc.polish_wells(euos, feats)
    u2os = euos[euos.Metadata_Source == "FMP_U2OS"]
    hep = euos[euos.Metadata_Source == "FMP_HepG2"].copy()
    # count-residualised HepG2 profiles (within plate)
    hep_res = hep.copy()
    X = np.array(hep_res[feats].to_numpy(float), copy=True)
    cnt = hep_res.Metadata_cell_count.to_numpy(float)
    for idx in hep_res.groupby("Metadata_Plate").indices.values():
        c = cnt[idx]
        Xd = np.c_[np.ones(len(idx)), c]
        beta = np.linalg.lstsq(Xd, X[idx], rcond=None)[0]
        X[idx] = X[idx] - Xd @ beta + beta[0]
    hep_res[feats] = X
    iu, Xu = consensus(u2os, feats)
    ih, Xh = consensus(hep, feats)
    ihr, Xhr = consensus(hep_res, feats)
    common = np.intersect1d(np.intersect1d(iu, ih), ihr)
    Xu, Xh, Xhr = (
        Xu[np.searchsorted(iu, common)],
        Xh[np.searchsorted(ih, common)],
        Xhr[np.searchsorted(ihr, common)],
    )
    neg = hep[hep.Metadata_is_negcon].groupby("Metadata_Plate").Metadata_cell_count.median()
    t = hep[hep.Metadata_ik14.notna() & ~hep.Metadata_is_negcon].copy()
    t["rel"] = t.Metadata_cell_count / t.Metadata_Plate.map(neg)
    rel = t.groupby("Metadata_ik14").rel.median().reindex(common)

    key = pd.read_csv(
        ROOT / "data" / "raw" / "euos" / "annotations" / "pd_export_04_2022_2464_compounds_standardized.csv"
    )
    key["ik14"] = key.inchikey.str[:14]
    scaf = (
        cc.murcko_scaffolds(key.drop_duplicates("ik14").set_index("ik14").smiles)
        .reindex(common)
        .fillna(pd.Series(common, index=common))
        .to_numpy()
    )
    rng = np.random.default_rng(SEED)
    uniq = np.unique(scaf)
    perm = {b: k for k, b in enumerate(rng.permutation(uniq))}
    groups = np.array([perm[b] for b in scaf])

    pred = np.zeros_like(Xh)
    pred_res = np.zeros_like(Xhr)
    for tr, te in GroupKFold(n_splits=5).split(Xu, Xh, groups):
        pred[te] = mlp_fit_predict(Xu[tr], Xh[tr], Xu[te])
        pred_res[te] = mlp_fit_predict(Xu[tr], Xhr[tr], Xu[te])
    rows = []
    # (a) by HepG2 count tercile
    p_net, _ = retrieval(pred, Xh)
    p_copy, _ = retrieval(Xu, Xh)
    terc = pd.qcut(rel, 3, labels=["low_count_toxic", "mid", "high_count"])
    for lab in ("low_count_toxic", "mid", "high_count"):
        m = (terc == lab).to_numpy()
        rows.append(
            {
                "check": "a_by_hepg2_count_tercile",
                "subset": lab,
                "network": float((p_net[m] < 0.05).mean()),
                "copy_u2os": float((p_copy[m] < 0.05).mean()),
                "n": int(m.sum()),
            }
        )
    # (b) generic removed from both predictions and truths
    p_net_g, _ = retrieval(cc.specific_part(pred), cc.specific_part(Xh))
    p_copy_g, _ = retrieval(cc.specific_part(Xu), cc.specific_part(Xh))
    rows.append(
        {
            "check": "b_generic_removed",
            "subset": "all",
            "network": float((p_net_g < 0.05).mean()),
            "copy_u2os": float((p_copy_g < 0.05).mean()),
            "n": len(common),
        }
    )
    # (c) count-residualised truth (and predictor trained on residualised targets)
    p_net_r, _ = retrieval(pred_res, Xhr)
    p_copy_r, _ = retrieval(Xu, Xhr)
    rows.append(
        {
            "check": "c_count_residualised_hepg2",
            "subset": "all",
            "network": float((p_net_r < 0.05).mean()),
            "copy_u2os": float((p_copy_r < 0.05).mean()),
            "n": len(common),
        }
    )
    rows.append(
        {
            "check": "reference",
            "subset": "all",
            "network": float((p_net < 0.05).mean()),
            "copy_u2os": float((p_copy < 0.05).mean()),
            "n": len(common),
        }
    )
    out = pd.DataFrame(rows)
    out["gain"] = out.network - out.copy_u2os
    out.to_csv(TABLES / "stage_d_prediction_decomposition.csv", index=False)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
