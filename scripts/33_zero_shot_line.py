"""Stage D part 3 (prereg D4, revised per E1.11): a context the model never saw, with an identifiable
context descriptor.

Training contexts: FMP_U2OS -> {FMP, IMTM, MEDINA, USC} HepG2 (four targets, four distinct basal
descriptors: target DMSO mean minus source DMSO mean, each from its own plates). Leave-one-target-out:
train on three targets with their descriptors, predict the fourth from its own descriptor (never seen),
scored on scaffold-blocked held-out compounds. Comparators on the same compounds: copy the U2OS
signature; the model with a wrong descriptor (another site's); a model trained in-context on the held-out
target's own training folds. Then the same model applied to the pilot's A549 after moment-matching the
pilot inputs to the EU-OS feature distribution (in-domain control first: the EU-OS held-out site).

usage: uv run scripts/33_zero_shot_line.py [--quick]
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold

from morphology_transfer import concordance as cc

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
TABLES = ROOT / "results" / "tables"
SEED = 20261018
TARGETS = ["FMP_HepG2", "IMTM_HepG2", "MEDINA_HepG2", "USC_HepG2"]


def feats_of(df):
    return [c for c in df.columns if not c.startswith("Metadata_")]


def consensus(df, feats):
    t = df[df.Metadata_ik14.notna() & ~df.Metadata_is_negcon]
    return cc.consensus(t[feats].to_numpy(), t.Metadata_ik14.to_numpy())


def dmso_mean(df, feats):
    return df[df.Metadata_is_negcon][feats].to_numpy(float).mean(axis=0)


def unit(v):
    return v / max(np.linalg.norm(v), 1e-9)


def retrieval_within(pred, truth):
    sim = cc.cosine_matrix(pred, truth)
    diag = np.diag(sim).copy()
    off = sim.copy()
    np.fill_diagonal(off, np.nan)
    rank = 1 + np.nansum(off > diag[:, None], axis=1)
    return rank, diag


def train_net(Xs, C, Y, groups, quick=False, seed=SEED):
    import torch

    torch.manual_seed(seed)
    device = "mps" if torch.backends.mps.is_available() else "cpu"
    rng = np.random.default_rng(seed)
    uniq = np.unique(groups)
    val_groups = set(rng.permutation(uniq)[: max(1, len(uniq) // 10)])
    val = np.where(np.isin(groups, list(val_groups)))[0]
    tr = np.setdiff1d(np.arange(len(Xs)), val)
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
    tag = "_ctrlpolish" if os.environ.get("MT_POLISH") == "control" else ""

    euos = pd.read_parquet(PROC / "stage_c" / "euos_wells.parquet")
    panel_feats = feats_of(pd.read_parquet(PROC / "stage_c" / "jump_target2_wells.parquet").iloc[:1])
    pilot = pd.read_parquet(PROC / "pilot_wells_compound.parquet")
    pilot = pilot[(pilot.Metadata_Cell_line == "Parental") & (pilot.Metadata_Time == 48)].copy()
    pilot["Metadata_ik14"] = pilot.Metadata_InChIKey.str[:14].where(pilot.Metadata_pert_type == "trt")
    pilot["Metadata_is_negcon"] = pilot.Metadata_control_type.eq("negcon")
    feats = [f for f in panel_feats if f in euos.columns and f in pilot.columns]
    euos = euos.dropna(subset=feats).reset_index(drop=True)
    pilot = pilot.dropna(subset=feats).reset_index(drop=True)
    for df in (euos, pilot):
        df[feats] = df[feats].clip(-50, 50)
    euos = cc.polish_wells(euos, feats)
    pilot = cc.polish_wells(pilot, feats)
    print(f"{len(feats)} shared named features; polish mode {os.environ.get('MT_POLISH', 'all')}")

    src = euos[euos.Metadata_Source == "FMP_U2OS"]
    iu, Xu_all = consensus(src, feats)
    c_src = dmso_mean(src, feats)
    ctx = {}
    for t in TARGETS:
        g = euos[euos.Metadata_Source == t]
        it, Xt = consensus(g, feats)
        common = np.intersect1d(iu, it)
        ctx[t] = {
            "ids": common,
            "Xu": Xu_all[np.searchsorted(iu, common)],
            "Xt": Xt[np.searchsorted(it, common)],
            "desc": unit(dmso_mean(g, feats) - c_src),
        }
    D = np.array([ctx[t]["desc"] for t in TARGETS])
    print("descriptor cosines between targets:\n", np.round(cc.cosine_matrix(D, D), 2))

    cmp = pd.read_csv(
        ROOT / "data" / "raw" / "euos" / "annotations" / "pd_export_04_2022_2464_compounds_standardized.csv"
    )
    cmp["ik14"] = cmp.inchikey.str[:14]
    scaf_all = cc.murcko_scaffolds(cmp.drop_duplicates("ik14").set_index("ik14").smiles)
    rng = np.random.default_rng(SEED)

    def group_ids(ids):
        sc = scaf_all.reindex(ids).fillna(pd.Series(ids, index=ids)).to_numpy()
        uniq = np.unique(sc)
        perm = {b: k for k, b in enumerate(rng.permutation(uniq))}
        return np.array([perm[b] for b in sc]), sc

    rows = []
    n_folds = 2 if args.quick else 5
    for held in TARGETS:
        others = [t for t in TARGETS if t != held]
        H = ctx[held]
        groups_h, scaf_h = group_ids(H["ids"])
        # held-out compounds of the held-out target (by fold); the model never sees the held-out target
        match = {
            k: np.zeros(len(H["ids"]), bool)
            for k in ("copy", "zero_shot_own_descriptor", "zero_shot_wrong_descriptor", "in_context")
        }
        for fold, (tr, te) in enumerate(GroupKFold(n_splits=n_folds).split(H["Xu"], H["Xt"], groups_h)):
            te_ids = H["ids"][te]
            # training data: three other targets, excluding the test compounds (scaffold-blocked by id set)
            Xs, C, Y, G = [], [], [], []
            for o in others:
                O = ctx[o]
                keep = ~np.isin(O["ids"], te_ids)
                go, _ = group_ids(O["ids"][keep])
                Xs.append(O["Xu"][keep])
                C.append(np.tile(O["desc"], (keep.sum(), 1)))
                Y.append(O["Xt"][keep])
                G.append(go + 10_000 * len(G))
            f = train_net(np.vstack(Xs), np.vstack(C), np.vstack(Y), np.concatenate(G), quick=args.quick)
            pred_own = f(H["Xu"][te], np.tile(H["desc"], (len(te), 1)))
            wrong = ctx[others[0]]["desc"]
            pred_wrong = f(H["Xu"][te], np.tile(wrong, (len(te), 1)))
            f_in = train_net(
                H["Xu"][tr], np.tile(H["desc"], (len(tr), 1)), H["Xt"][tr], groups_h[tr], quick=args.quick
            )
            pred_in = f_in(H["Xu"][te], np.tile(H["desc"], (len(te), 1)))
            kf, _ = cc.match_rule(len(te))
            for name, P in (
                ("copy", H["Xu"][te]),
                ("zero_shot_own_descriptor", pred_own),
                ("zero_shot_wrong_descriptor", pred_wrong),
                ("in_context", pred_in),
            ):
                rank, _ = retrieval_within(P, H["Xt"][te])
                match[name][te] = rank <= kf
            print(f"{held} fold {fold} done")
        for name, m in match.items():
            est, lo, hi = cc.bootstrap_ci(m.astype(float), scaf_h, stat=np.nanmean, n_boot=n_boot, seed=SEED)
            rows.append(
                {
                    "held_out_target": held,
                    "predictor": name,
                    "fraction_matched": est,
                    "ci_low": lo,
                    "ci_high": hi,
                    "n": len(m),
                }
            )
        for name in ("zero_shot_own_descriptor", "in_context"):
            d = match[name].astype(float) - match["copy"].astype(float)
            est, lo, hi = cc.bootstrap_ci(d, scaf_h, stat=np.nanmean, n_boot=n_boot, seed=SEED)
            rows.append(
                {
                    "held_out_target": held,
                    "predictor": f"H20_{name}_minus_copy",
                    "fraction_matched": est,
                    "ci_low": lo,
                    "ci_high": hi,
                    "n": len(d),
                }
            )
        d = match["zero_shot_own_descriptor"].astype(float) - match["zero_shot_wrong_descriptor"].astype(
            float
        )
        est, lo, hi = cc.bootstrap_ci(d, scaf_h, stat=np.nanmean, n_boot=n_boot, seed=SEED)
        rows.append(
            {
                "held_out_target": held,
                "predictor": "descriptor_effect_own_minus_wrong",
                "fraction_matched": est,
                "ci_low": lo,
                "ci_high": hi,
                "n": len(d),
            }
        )

    # the pilot's A549 as a truly new line: model trained on all four EU-OS targets; pilot inputs moment-matched
    Xs = np.vstack([ctx[t]["Xu"] for t in TARGETS])
    C = np.vstack([np.tile(ctx[t]["desc"], (len(ctx[t]["ids"]), 1)) for t in TARGETS])
    Y = np.vstack([ctx[t]["Xt"] for t in TARGETS])
    G = np.concatenate([group_ids(ctx[t]["ids"])[0] + 10_000 * k for k, t in enumerate(TARGETS)])
    f_all = train_net(Xs, C, Y, G, quick=args.quick)
    pu, pa = pilot[pilot.Metadata_Cell_type == "U2OS"], pilot[pilot.Metadata_Cell_type == "A549"]
    ipu, Xpu = consensus(pu, feats)
    ipa, Xpa = consensus(pa, feats)
    cp = np.intersect1d(ipu, ipa)
    Xpu, Xpa = Xpu[np.searchsorted(ipu, cp)], Xpa[np.searchsorted(ipa, cp)]
    # moment matching of pilot U2OS inputs to the EU-OS U2OS feature distribution
    mu_e, sd_e = Xu_all.mean(axis=0), Xu_all.std(axis=0) + 1e-6
    mu_p, sd_p = Xpu.mean(axis=0), Xpu.std(axis=0) + 1e-6
    Xpu_mm = (Xpu - mu_p) / sd_p * sd_e + mu_e
    c_a549 = unit(dmso_mean(pa, feats) - dmso_mean(pu, feats))
    kf, _ = cc.match_rule(len(cp))
    key = pd.read_csv(PROC / "stage_b" / "compounds.csv").set_index("ik14")
    scaf_p = key.scaffold.reindex(cp).fillna(pd.Series(cp, index=cp)).to_numpy()
    for name, P in (
        ("pilot_copy", Xpu),
        ("pilot_zero_shot_a549_descriptor", f_all(Xpu_mm, np.tile(c_a549, (len(cp), 1)))),
        ("pilot_zero_shot_hepg2_descriptor", f_all(Xpu_mm, np.tile(ctx["FMP_HepG2"]["desc"], (len(cp), 1)))),
    ):
        rank, _ = retrieval_within(P, Xpa)
        m = (rank <= kf).astype(float)
        est, lo, hi = cc.bootstrap_ci(m, scaf_p, stat=np.nanmean, n_boot=n_boot, seed=SEED)
        rows.append(
            {
                "held_out_target": "pilot_A549",
                "predictor": name,
                "fraction_matched": est,
                "ci_low": lo,
                "ci_high": hi,
                "n": len(cp),
            }
        )
    out = pd.DataFrame(rows)
    out.to_csv(TABLES / f"stage_d_zero_shot_line{tag}.csv", index=False)
    pd.set_option("display.width", 200)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
