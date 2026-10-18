"""Stage D part 3 (prereg D4): predict a line the model never saw perturbed (pilot A549) from a model
trained on another line pair (EU-OS U2OS -> HepG2), using the target line's basal DMSO profile as context.

usage: uv run scripts/33_zero_shot_line.py [--quick]
"""

from __future__ import annotations

import argparse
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


def consensus(df, feats, key="Metadata_ik14"):
    t = df[df[key].notna() & ~df.Metadata_is_negcon]
    return cc.consensus(t[feats].to_numpy(), t[key].to_numpy())


def dmso_mean(df, feats):
    return df[df.Metadata_is_negcon][feats].to_numpy(float).mean(axis=0)


def retrieval(pred, truth):
    sim = cc.cosine_matrix(pred, truth)
    diag = np.diag(sim).copy()
    off = sim.copy()
    np.fill_diagonal(off, np.nan)
    rank = 1 + np.nansum(off > diag[:, None], axis=1)
    p = (1 + np.nansum(off >= diag[:, None], axis=1)) / sim.shape[1]
    return rank, diag, p


def train_net(Xs, C, Y, quick=False, seed=SEED):
    """Network f(source signature, context descriptor) -> target signature, cosine loss."""
    import torch

    torch.manual_seed(seed)
    device = "mps" if torch.backends.mps.is_available() else "cpu"
    rng = np.random.default_rng(seed)
    n = len(Xs)
    val = rng.choice(n, size=max(1, n // 10), replace=False)
    tr = np.setdiff1d(np.arange(n), val)
    X = torch.tensor(np.c_[Xs, C], dtype=torch.float32, device=device)
    Yt = torch.tensor(Y, dtype=torch.float32, device=device)
    model = torch.nn.Sequential(
        torch.nn.Linear(X.shape[1], 256),
        torch.nn.GELU(),
        torch.nn.Dropout(0.1),
        torch.nn.Linear(256, Y.shape[1]),
    ).to(device)
    opt = torch.optim.Adam(model.parameters(), lr=1e-3, weight_decay=1e-4)
    best, state, patience = np.inf, None, 0
    for _ in range(15 if quick else 60):
        model.train()
        perm = rng.permutation(tr)
        for s in range(0, len(perm), 128):
            idx = torch.tensor(perm[s : s + 128], device=device)
            loss = 1 - torch.nn.functional.cosine_similarity(model(X[idx]), Yt[idx]).mean()
            opt.zero_grad()
            loss.backward()
            opt.step()
        model.eval()
        with torch.no_grad():
            vl = float((1 - torch.nn.functional.cosine_similarity(model(X[val]), Yt[val])).mean())
        if vl < best - 1e-4:
            best, patience, state = vl, 0, {k: v.clone() for k, v in model.state_dict().items()}
        else:
            patience += 1
            if patience >= 8:
                break
    model.load_state_dict(state)
    model.eval()

    def predict(Xs2, C2):
        with torch.no_grad():
            return model(torch.tensor(np.c_[Xs2, C2], dtype=torch.float32, device=device)).cpu().numpy()

    return predict


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    n_boot = 300 if args.quick else 2000

    euos = pd.read_parquet(PROC / "stage_c" / "euos_wells.parquet")
    panel = pd.read_parquet(PROC / "stage_c" / "jump_target2_wells.parquet")
    pilot = pd.read_parquet(PROC / "pilot_wells_compound.parquet")
    pilot = pilot[(pilot.Metadata_Cell_line == "Parental") & (pilot.Metadata_Time == 48)].copy()
    pilot["Metadata_ik14"] = pilot.Metadata_InChIKey.str[:14].where(pilot.Metadata_pert_type == "trt")
    pilot["Metadata_is_negcon"] = pilot.Metadata_control_type.eq("negcon")
    feats = [f for f in feats_of(panel) if f in euos.columns and f in pilot.columns]
    euos = euos.dropna(subset=feats).reset_index(drop=True)
    pilot = pilot.dropna(subset=feats).reset_index(drop=True)
    for df in (euos, pilot):
        df[feats] = df[feats].clip(-50, 50)
    euos = cc.polish_wells(euos, feats)
    pilot = cc.polish_wells(pilot, feats)
    print(f"{len(feats)} shared named features")

    fu, fh = euos[euos.Metadata_Source == "FMP_U2OS"], euos[euos.Metadata_Source == "FMP_HepG2"]
    pu, pa = pilot[pilot.Metadata_Cell_type == "U2OS"], pilot[pilot.Metadata_Cell_type == "A549"]
    iu, Xu = consensus(fu, feats)
    ih, Xh = consensus(fh, feats)
    ce = np.intersect1d(iu, ih)
    Xu, Xh = Xu[np.searchsorted(iu, ce)], Xh[np.searchsorted(ih, ce)]
    ipu, Xpu = consensus(pu, feats)
    ipa, Xpa = consensus(pa, feats)
    cp = np.intersect1d(ipu, ipa)
    Xpu, Xpa = Xpu[np.searchsorted(ipu, cp)], Xpa[np.searchsorted(ipa, cp)]
    print(f"EU-OS pairs {len(ce)}, pilot pairs {len(cp)}")

    # context descriptors: target DMSO minus source DMSO, same laboratory; scaled to unit norm
    def unit(v):
        return v / max(np.linalg.norm(v), 1e-9)

    c_hep = unit(dmso_mean(fh, feats) - dmso_mean(fu, feats))
    c_a549 = unit(dmso_mean(pa, feats) - dmso_mean(pu, feats))
    print(f"cosine between the HepG2 and A549 context descriptors: {float(c_hep @ c_a549):.3f}")

    # M1: trained on EU-OS pairs only (all of them), applied zero-shot to pilot A549
    C_tr = np.tile(c_hep, (len(ce), 1))
    predict = train_net(Xu, C_tr, Xh, quick=args.quick)
    pred_zero = predict(Xpu, np.tile(c_a549, (len(cp), 1)))
    pred_wrong = predict(Xpu, np.tile(c_hep, (len(cp), 1)))
    # in-context reference: trained on the pilot's own A549 pairs, scaffold-blocked folds
    key = pd.read_csv(PROC / "stage_b" / "compounds.csv").set_index("ik14")
    scaf = key.scaffold.reindex(cp).fillna(pd.Series(cp, index=cp)).to_numpy()
    rng = np.random.default_rng(SEED)
    uniq = np.unique(scaf)
    perm = {b: k for k, b in enumerate(rng.permutation(uniq))}
    groups = np.array([perm[b] for b in scaf])
    pred_in = np.zeros_like(Xpa)
    for tr, te in GroupKFold(n_splits=5).split(Xpu, Xpa, groups):
        f = train_net(Xpu[tr], np.tile(c_a549, (len(tr), 1)), Xpa[tr], quick=args.quick)
        pred_in[te] = f(Xpu[te], np.tile(c_a549, (len(te), 1)))
    # joint model: EU-OS pairs plus the pilot's training-fold pairs with their own descriptor (few-shot)
    pred_joint = np.zeros_like(Xpa)
    for tr, te in GroupKFold(n_splits=5).split(Xpu, Xpa, groups):
        Xs = np.vstack([Xu, Xpu[tr]])
        C = np.vstack([np.tile(c_hep, (len(ce), 1)), np.tile(c_a549, (len(tr), 1))])
        Y = np.vstack([Xh, Xpa[tr]])
        f = train_net(Xs, C, Y, quick=args.quick)
        pred_joint[te] = f(Xpu[te], np.tile(c_a549, (len(te), 1)))
    ceil_a = cc.replicate_ceiling(
        pa[feats].to_numpy(), pa.Metadata_ik14.to_numpy(), pa.Metadata_Plate.to_numpy(), seed=SEED
    ).ceiling_cosine.reindex(cp)

    rows = []
    results = {
        "copy_U2OS": Xpu,
        "M1_zero_shot_A549_descriptor": pred_zero,
        "M1_wrong_descriptor_HepG2": pred_wrong,
        "joint_few_shot": pred_joint,
        "in_context_A549_trained": pred_in,
    }
    ps = {}
    for name, P in results.items():
        rank, cos, p = retrieval(P, Xpa)
        ps[name] = p
        est, lo, hi = cc.bootstrap_ci(
            (p < 0.05).astype(float), scaf, stat=np.nanmean, n_boot=n_boot, seed=SEED
        )
        rows.append(
            {
                "predictor": name,
                "fraction_p<0.05": est,
                "ci_low": lo,
                "ci_high": hi,
                "top10": float((rank <= 10).mean()),
                "cosine_to_truth_median": float(np.median(cos)),
                "n": len(cp),
            }
        )
    # A549 split-half matching ceiling
    plates = np.unique(pa.Metadata_Plate)
    cf = []
    rng2 = np.random.default_rng(SEED)
    for _ in range(5):
        half = set(rng2.permutation(plates)[: len(plates) // 2])
        m = pa.Metadata_Plate.isin(half).to_numpy()
        r = cc.cross_context(
            *cc.consensus(pa[m][feats].to_numpy(), pa[m].Metadata_ik14.to_numpy()),
            *cc.consensus(pa[~m][feats].to_numpy(), pa[~m].Metadata_ik14.to_numpy()),
        )
        cf.append(float((r.p_empirical < 0.05).mean()))
    rows.append(
        {
            "predictor": "A549_split_half_ceiling",
            "fraction_p<0.05": float(np.median(cf)),
            "cosine_to_truth_median": float(ceil_a.median()),
            "n": len(cp),
        }
    )
    for name in ("M1_zero_shot_A549_descriptor", "joint_few_shot", "in_context_A549_trained"):
        d = (ps[name] < 0.05).astype(float) - (ps["copy_U2OS"] < 0.05).astype(float)
        est, lo, hi = cc.bootstrap_ci(d, scaf, stat=np.nanmean, n_boot=n_boot, seed=SEED)
        rows.append(
            {
                "predictor": f"H20_{name}_minus_copy",
                "fraction_p<0.05": est,
                "ci_low": lo,
                "ci_high": hi,
                "n": len(cp),
            }
        )
    summ = pd.DataFrame(rows)
    summ.to_csv(TABLES / "stage_d_zero_shot_line.csv", index=False)
    pd.set_option("display.width", 200)
    print(summ.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
