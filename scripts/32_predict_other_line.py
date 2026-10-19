"""Stage D part 2 (prereg D3, revised per E1): predict a compound's HepG2 signature from its U2OS signature.

EU-OPENSCREEN FMP U2OS and FMP HepG2, polished (polish mode from MT_POLISH), 5 scaffold-blocked folds.
Predictors P0 copy, P1 mean, P2 k-NN, P3 ridge, P4 PLS, P5 network (pre-named primary). Controls added
after the second review: P6 position-only predictor (row and column effects of the HepG2 consensus fitted
on training compounds), P7 network refitted on shuffled U2OS-to-HepG2 pairings. Retrieval is scored among
the held-out compounds of each fold with one criterion (rank <= ceil(0.05 n)); matched and mismatched
cosines are both reported; the strong-signature subset has its own ceiling; conformal bounds are
calibrated on a scaffold-blocked calibration fold never used to fit the predictor, with a compound-
specific nonconformity score (cosine error scaled by k-NN distance), and the bound is printed.

usage: uv run scripts/32_predict_other_line.py [--quick]
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.cross_decomposition import PLSRegression
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import GroupKFold
from sklearn.neighbors import NearestNeighbors

from morphology_transfer import concordance as cc

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
TABLES = ROOT / "results" / "tables"
FIGS = ROOT / "results" / "figures"
SEED = 20261018
PRIMARY = "P5_mlp"


def feats_of(df):
    return [c for c in df.columns if not c.startswith("Metadata_")]


def consensus(df, feats):
    t = df[df.Metadata_ik14.notna() & ~df.Metadata_is_negcon]
    return cc.consensus(t[feats].to_numpy(), t.Metadata_ik14.to_numpy())


def retrieval_within(pred, truth):
    """Rank of the true item among the given truths (the held-out set), cosine to truth, mismatched mean."""
    sim = cc.cosine_matrix(pred, truth)
    diag = np.diag(sim).copy()
    off = sim.copy()
    np.fill_diagonal(off, np.nan)
    rank = 1 + np.nansum(off > diag[:, None], axis=1)
    return rank, diag, np.nanmean(off, axis=1)


def mlp_predict(Xtr, Ytr, Xte, groups_tr, quick=False):
    import torch

    torch.manual_seed(SEED)
    device = "mps" if torch.backends.mps.is_available() else "cpu"
    rng = np.random.default_rng(SEED)
    uniq = np.unique(groups_tr)
    val_groups = set(rng.permutation(uniq)[: max(1, len(uniq) // 10)])
    val = np.where(np.isin(groups_tr, list(val_groups)))[0]
    tr = np.setdiff1d(np.arange(len(Xtr)), val)
    xt = torch.tensor(Xtr, dtype=torch.float32, device=device)
    yt = torch.tensor(Ytr, dtype=torch.float32, device=device)
    model = torch.nn.Sequential(
        torch.nn.Linear(Xtr.shape[1], 256),
        torch.nn.GELU(),
        torch.nn.Dropout(0.1),
        torch.nn.Linear(256, Ytr.shape[1]),
    ).to(device)
    opt = torch.optim.Adam(model.parameters(), lr=1e-3, weight_decay=1e-4)
    best, best_state, patience = np.inf, None, 0
    for _ in range(15 if quick else 50):
        model.train()
        perm = rng.permutation(tr)
        for s in range(0, len(perm), 128):
            idx = torch.tensor(perm[s : s + 128], device=device)
            loss = 1 - torch.nn.functional.cosine_similarity(model(xt[idx]), yt[idx]).mean()
            opt.zero_grad()
            loss.backward()
            opt.step()
        model.eval()
        with torch.no_grad():
            vl = float((1 - torch.nn.functional.cosine_similarity(model(xt[val]), yt[val])).mean())
        if vl < best - 1e-4:
            best, patience = vl, 0
            best_state = {k: v.clone() for k, v in model.state_dict().items()}
        else:
            patience += 1
            if patience >= 8:
                break
    model.load_state_dict(best_state)
    model.eval()
    with torch.no_grad():
        return model(torch.tensor(Xte, dtype=torch.float32, device=device)).cpu().numpy()


def position_only_predictor(wells_tr, Ytr, wells_te):
    """Row effect + column effect of the target consensus, estimated on training compounds."""
    rows_tr, cols_tr = wells_tr.str[0].to_numpy(), wells_tr.str[1:].astype(int).to_numpy()
    rows_te, cols_te = wells_te.str[0].to_numpy(), wells_te.str[1:].astype(int).to_numpy()
    mu = Ytr.mean(axis=0)
    r_eff = {r: Ytr[rows_tr == r].mean(axis=0) - mu for r in np.unique(rows_tr)}
    c_eff = {c: Ytr[cols_tr == c].mean(axis=0) - mu for c in np.unique(cols_tr)}
    zero = np.zeros_like(mu)
    return np.array(
        [mu + r_eff.get(r, zero) + c_eff.get(c, zero) for r, c in zip(rows_te, cols_te, strict=True)]
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    n_boot = 300 if args.quick else 2000
    tag = "_ctrlpolish" if os.environ.get("MT_POLISH") == "control" else ""
    TABLES.mkdir(parents=True, exist_ok=True)

    euos = pd.read_parquet(PROC / "stage_c" / "euos_wells.parquet")
    ef = feats_of(euos)
    euos = euos.dropna(subset=ef).reset_index(drop=True)
    euos[ef] = euos[ef].clip(-50, 50)
    panel = pd.read_parquet(PROC / "stage_c" / "jump_target2_wells.parquet")
    feats = [f for f in feats_of(panel) if f in ef]
    panel = panel.dropna(subset=feats).reset_index(drop=True)
    panel[feats] = panel[feats].clip(-50, 50)
    euos = cc.polish_wells(euos, feats)
    panel = cc.polish_wells(panel, feats)
    print(f"{len(feats)} named features; polish mode {os.environ.get('MT_POLISH', 'all')}")

    u2os = euos[euos.Metadata_Source == "FMP_U2OS"]
    hepg2 = euos[euos.Metadata_Source == "FMP_HepG2"]
    iu, Xu = consensus(u2os, feats)
    ih, Xh = consensus(hepg2, feats)
    common = np.intersect1d(iu, ih)
    Xu = Xu[np.searchsorted(iu, common)]
    Xh = Xh[np.searchsorted(ih, common)]
    wells = hepg2.drop_duplicates("Metadata_ik14").set_index("Metadata_ik14").Metadata_Well.reindex(common)
    ceil_h = cc.replicate_ceiling(
        hepg2[feats].to_numpy(), hepg2.Metadata_ik14.to_numpy(), hepg2.Metadata_Plate.to_numpy(), seed=SEED
    ).ceiling_cosine.reindex(common)
    ceil_u = cc.replicate_ceiling(
        u2os[feats].to_numpy(), u2os.Metadata_ik14.to_numpy(), u2os.Metadata_Plate.to_numpy(), seed=SEED
    ).ceiling_cosine.reindex(common)
    print(
        f"{len(common)} compounds; HepG2 ceiling median {ceil_h.median():.3f}; U2OS ceiling median {ceil_u.median():.3f}"
    )

    cmp = pd.read_csv(
        ROOT / "data" / "raw" / "euos" / "annotations" / "pd_export_04_2022_2464_compounds_standardized.csv"
    )
    cmp["ik14"] = cmp.inchikey.str[:14]
    scaf = (
        cc.murcko_scaffolds(cmp.drop_duplicates("ik14").set_index("ik14").smiles)
        .reindex(common)
        .fillna(pd.Series(common, index=common))
    )
    rng = np.random.default_rng(SEED)
    uniq = np.unique(scaf.to_numpy())
    perm = {b: k for k, b in enumerate(rng.permutation(uniq))}
    groups = np.array([perm[b] for b in scaf.to_numpy()])

    src_cons = {
        s: consensus(g, feats)
        for s, g in panel.groupby("Metadata_Source")
        if g.Metadata_ik14.nunique() >= 250
    }
    disagreement = {}
    for ik in common:
        vecs = [X[np.searchsorted(ids, ik)] for ids, X in src_cons.values() if ik in set(ids)]
        if len(vecs) >= 3:
            V = np.array(vecs)
            S = cc.cosine_matrix(V, V)
            disagreement[ik] = 1 - float(np.mean(S[np.triu_indices(len(V), 1)]))
    disagreement = pd.Series(disagreement).reindex(common)

    n_folds = 2 if args.quick else 5
    splits = list(GroupKFold(n_splits=6).split(Xu, Xh, groups))
    cal_idx = splits[0][1]
    work = np.setdiff1d(np.arange(len(common)), cal_idx)
    names = [
        "P0_identity",
        "P1_mean",
        "P2_knn1",
        "P2_knn5",
        "P3_ridge",
        "P4_pls",
        "P5_mlp",
        "P6_position_only",
        "P7_mlp_shuffled_pairs",
    ]
    preds = {k: np.zeros_like(Xh) for k in names}
    knn_dist = np.zeros(len(common))
    fold_of = np.full(len(common), -1)
    for fold, (tr_w, te_w) in enumerate(GroupKFold(n_splits=n_folds).split(Xu[work], Xh[work], groups[work])):
        tr, te = work[tr_w], work[te_w]
        fold_of[te] = fold
        preds["P0_identity"][te] = Xu[te]
        preds["P1_mean"][te] = Xh[tr].mean(axis=0)
        nn = NearestNeighbors(n_neighbors=5, metric="cosine").fit(Xu[tr])
        d, j = nn.kneighbors(Xu[te])
        preds["P2_knn1"][te] = Xh[tr][j[:, 0]]
        preds["P2_knn5"][te] = Xh[tr][j].mean(axis=1)
        knn_dist[te] = d[:, 0]
        preds["P3_ridge"][te] = (
            RidgeCV(alphas=(1, 10, 100, 1000, 1e4, 1e5)).fit(Xu[tr], Xh[tr]).predict(Xu[te])
        )
        preds["P4_pls"][te] = PLSRegression(n_components=20, scale=False).fit(Xu[tr], Xh[tr]).predict(Xu[te])
        preds["P5_mlp"][te] = mlp_predict(Xu[tr], Xh[tr], Xu[te], groups[tr], quick=args.quick)
        preds["P6_position_only"][te] = position_only_predictor(wells.iloc[tr], Xh[tr], wells.iloc[te])
        shuf = np.random.default_rng(SEED + fold).permutation(len(tr))
        preds["P7_mlp_shuffled_pairs"][te] = mlp_predict(
            Xu[tr], Xh[tr][shuf], Xu[te], groups[tr], quick=args.quick
        )
        print(f"fold {fold} done")
    nn_all = NearestNeighbors(n_neighbors=1, metric="cosine").fit(Xu[work])
    knn_dist[cal_idx] = nn_all.kneighbors(Xu[cal_idx])[0][:, 0]
    pred_cal = mlp_predict(Xu[work], Xh[work], Xu[cal_idx], groups[work], quick=args.quick)

    rows = []
    per = pd.DataFrame(index=pd.Index(common, name="ik14"))
    per["scaffold"] = scaf.to_numpy()
    per["fold"] = fold_of
    per["ceiling_hepg2"] = ceil_h.to_numpy()
    per["ceiling_u2os"] = ceil_u.to_numpy()
    per["knn_distance"] = knn_dist
    per["source_disagreement"] = disagreement.to_numpy()
    strong = (per.ceiling_u2os >= 0.2).to_numpy()
    n_per_fold = int(np.round(len(work) / n_folds))
    k_rule, chance = cc.match_rule(n_per_fold)
    rows.append(
        {
            "predictor": "criterion",
            "subset": "all",
            "statistic": "rank<=k_of_n_per_fold",
            "value": k_rule,
            "n": n_per_fold,
        }
    )
    rows.append(
        {
            "predictor": "criterion",
            "subset": "all",
            "statistic": "realised_chance",
            "value": chance,
            "n": n_per_fold,
        }
    )
    for name in names:
        match = np.zeros(len(common), bool)
        cos = np.full(len(common), np.nan)
        mism = np.full(len(common), np.nan)
        for fold in range(n_folds):
            te = np.where(fold_of == fold)[0]
            rank, c, m = retrieval_within(preds[name][te], Xh[te])
            kf, _ = cc.match_rule(len(te))
            match[te] = rank <= kf
            cos[te], mism[te] = c, m
        per[f"{name}_match"] = match
        per[f"{name}_cosine"] = cos
        per[f"{name}_mismatched_cosine"] = mism
        for label, mask in (("all", fold_of >= 0), ("strong_u2os", strong & (fold_of >= 0))):
            est, lo, hi = cc.bootstrap_ci(
                match[mask].astype(float), scaf.to_numpy()[mask], stat=np.nanmean, n_boot=n_boot, seed=SEED
            )
            rows.append(
                {
                    "predictor": name,
                    "subset": label,
                    "statistic": "fraction_matched",
                    "value": est,
                    "ci_low": lo,
                    "ci_high": hi,
                    "n": int(mask.sum()),
                }
            )
            rows.append(
                {
                    "predictor": name,
                    "subset": label,
                    "statistic": "cosine_to_truth_median",
                    "value": float(np.nanmedian(cos[mask])),
                    "n": int(mask.sum()),
                }
            )
            rows.append(
                {
                    "predictor": name,
                    "subset": label,
                    "statistic": "mismatched_cosine_median",
                    "value": float(np.nanmedian(mism[mask])),
                    "n": int(mask.sum()),
                }
            )
    rng_c = np.random.default_rng(SEED)
    plates = np.unique(hepg2.Metadata_Plate)
    for label, mask in (("all", fold_of >= 0), ("strong_u2os", strong & (fold_of >= 0))):
        vals = []
        for _ in range(5):
            half = set(rng_c.permutation(plates)[: len(plates) // 2])
            m = hepg2.Metadata_Plate.isin(half).to_numpy()
            a = cc.consensus(hepg2[m][feats].to_numpy(), hepg2[m].Metadata_ik14.to_numpy())
            b = cc.consensus(hepg2[~m][feats].to_numpy(), hepg2[~m].Metadata_ik14.to_numpy())
            for fold in range(n_folds):
                ids = common[(fold_of == fold) & mask]
                ids = ids[np.isin(ids, a[0]) & np.isin(ids, b[0])]
                ia = np.searchsorted(a[0], ids)
                ib = np.searchsorted(b[0], ids)
                rank, _, _ = retrieval_within(a[1][ia], b[1][ib])
                kf, _ = cc.match_rule(len(ids))
                vals.append(float((rank <= kf).mean()))
        rows.append(
            {
                "predictor": "ceiling",
                "subset": label,
                "statistic": "hepg2_split_half_fraction_matched",
                "value": float(np.median(vals)),
                "n": int(mask.sum()),
            }
        )
    for base in ("P0_identity", "P1_mean", "P3_ridge", "P6_position_only", "P7_mlp_shuffled_pairs"):
        m = fold_of >= 0
        d = per[f"{PRIMARY}_match"].astype(float) - per[f"{base}_match"].astype(float)
        est, lo, hi = cc.bootstrap_ci(
            d.to_numpy()[m], scaf.to_numpy()[m], stat=np.nanmean, n_boot=n_boot, seed=SEED
        )
        rows.append(
            {
                "predictor": PRIMARY,
                "subset": f"minus_{base}",
                "statistic": "H17_paired_diff_matching",
                "value": est,
                "ci_low": lo,
                "ci_high": hi,
                "n": int(m.sum()),
            }
        )
    err = 1 - per[f"{PRIMARY}_cosine"]
    for sig in ("knn_distance", "source_disagreement", "ceiling_u2os"):
        ok = per[sig].notna() & (fold_of >= 0)
        r = spearmanr(per.loc[ok, sig], err[ok])
        rows.append(
            {
                "predictor": PRIMARY,
                "subset": sig,
                "statistic": "H18_spearman_signal_vs_error",
                "value": r.statistic,
                "n": int(ok.sum()),
            }
        )
    cos_cal = cc.cosine(pred_cal, Xh[cal_idx])
    score_cal = (1 - cos_cal) / (knn_dist[cal_idx] + 0.05)
    q = np.quantile(score_cal, 0.9)
    test = fold_of >= 0
    bound = 1 - q * (knn_dist + 0.05)
    cos_test = per[f"{PRIMARY}_cosine"].to_numpy()
    rows.append(
        {
            "predictor": PRIMARY,
            "subset": "conformal_scaffold_blocked",
            "statistic": "coverage_on_test",
            "value": float((cos_test[test] >= bound[test]).mean()),
            "n": int(test.sum()),
        }
    )
    rows.append(
        {
            "predictor": PRIMARY,
            "subset": "conformal_scaffold_blocked",
            "statistic": "lower_bound_cosine_90_median",
            "value": float(np.median(bound[test])),
            "n": int(test.sum()),
        }
    )
    rows.append(
        {
            "predictor": PRIMARY,
            "subset": "conformal_scaffold_blocked",
            "statistic": "lower_bound_cosine_90_q25",
            "value": float(np.quantile(bound[test], 0.25)),
            "n": int(test.sum()),
        }
    )
    rows.append(
        {
            "predictor": PRIMARY,
            "subset": "conformal_scaffold_blocked",
            "statistic": "lower_bound_cosine_90_q75",
            "value": float(np.quantile(bound[test], 0.75)),
            "n": int(test.sum()),
        }
    )
    rows.append(
        {
            "predictor": PRIMARY,
            "subset": "conformal_scaffold_blocked",
            "statistic": "n_calibration",
            "value": len(cal_idx),
            "n": len(cal_idx),
        }
    )
    terc = pd.qcut(per.knn_distance, 3, labels=["near", "mid", "far"])
    for lab in ("near", "mid", "far"):
        mm = (terc == lab).to_numpy() & test
        rows.append(
            {
                "predictor": PRIMARY,
                "subset": f"conformal_{lab}",
                "statistic": "coverage_on_test",
                "value": float((cos_test[mm] >= bound[mm]).mean()),
                "n": int(mm.sum()),
            }
        )
        rows.append(
            {
                "predictor": PRIMARY,
                "subset": f"conformal_{lab}",
                "statistic": "lower_bound_cosine_90_median",
                "value": float(np.median(bound[mm])),
                "n": int(mm.sum()),
            }
        )

    summ = pd.DataFrame(rows)
    summ.to_csv(TABLES / f"stage_d_predict_hepg2_summary{tag}.csv", index=False)
    per.to_csv(TABLES / f"stage_d_predict_hepg2_per_compound{tag}.csv")
    pd.set_option("display.width", 220)
    print(
        summ[summ.statistic.isin(["fraction_matched", "cosine_to_truth_median", "mismatched_cosine_median"])]
        .pivot_table(index=["predictor", "subset"], columns="statistic", values="value")
        .round(3)
        .to_string()
    )
    print(
        summ[~summ.statistic.isin(["fraction_matched", "cosine_to_truth_median", "mismatched_cosine_median"])]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
