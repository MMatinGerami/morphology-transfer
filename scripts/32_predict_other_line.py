"""Stage D part 2 (prereg D3): predict a compound's HepG2 signature from its U2OS signature.

Primary data: EU-OPENSCREEN FMP U2OS and FMP HepG2 (same laboratory, 2,464 compounds, polished).
Predictors P0 to P5, 5 scaffold-blocked folds, retrieval against the mismatched null, HepG2 split-half
ceiling, uncertainty from k-NN distance and from the disagreement between U2OS sources (JUMP labs, FMP,
pilot) for the 128 Target compounds; split-conformal intervals on cosine-to-truth.

usage: uv run scripts/32_predict_other_line.py [--quick]
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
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


def feats_of(df):
    return [c for c in df.columns if not c.startswith("Metadata_")]


def consensus(df, feats):
    t = df[df.Metadata_ik14.notna() & ~df.Metadata_is_negcon]
    return cc.consensus(t[feats].to_numpy(), t.Metadata_ik14.to_numpy())


def retrieval(pred: np.ndarray, truth: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Rank of the true item among all truths for each prediction, cosine to truth, and empirical p."""
    sim = cc.cosine_matrix(pred, truth)
    diag = np.diag(sim).copy()
    off = sim.copy()
    np.fill_diagonal(off, np.nan)
    rank = 1 + np.nansum(off > diag[:, None], axis=1)
    p = (1 + np.nansum(off >= diag[:, None], axis=1)) / sim.shape[1]
    return rank, diag, p


def mlp_predict(Xtr, Ytr, Xte, quick=False):
    import torch

    torch.manual_seed(SEED)
    device = "mps" if torch.backends.mps.is_available() else "cpu"
    rng = np.random.default_rng(SEED)
    n = len(Xtr)
    val = rng.choice(n, size=max(1, n // 10), replace=False)
    tr = np.setdiff1d(np.arange(n), val)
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    n_boot = 300 if args.quick else 2000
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
    print(f"{len(feats)} named features shared by EU-OS and the Target-2 panel")

    u2os = euos[euos.Metadata_Source == "FMP_U2OS"]
    hepg2 = euos[euos.Metadata_Source == "FMP_HepG2"]
    iu, Xu = consensus(u2os, feats)
    ih, Xh = consensus(hepg2, feats)
    common = np.intersect1d(iu, ih)
    Xu = Xu[np.searchsorted(iu, common)]
    Xh = Xh[np.searchsorted(ih, common)]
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

    # U2OS sources for the Target compounds: JUMP labs and the pilot (disagreement as uncertainty)
    src_cons = {}
    for s, g in panel.groupby("Metadata_Source"):
        if g.Metadata_ik14.nunique() >= 250:
            src_cons[s] = consensus(g, feats)
    disagreement = {}
    for ik in common:
        vecs = [X[np.searchsorted(ids, ik)] for ids, X in src_cons.values() if ik in set(ids)]
        if len(vecs) >= 3:
            V = np.array(vecs)
            S = cc.cosine_matrix(V, V)
            disagreement[ik] = 1 - float(np.mean(S[np.triu_indices(len(V), 1)]))
    disagreement = pd.Series(disagreement).reindex(common)

    preds = {
        k: np.zeros_like(Xh)
        for k in ("P0_identity", "P1_mean", "P2_knn1", "P2_knn5", "P3_ridge", "P4_pls", "P5_mlp")
    }
    knn_dist = np.zeros(len(common))
    for fold, (tr, te) in enumerate(GroupKFold(n_splits=2 if args.quick else 5).split(Xu, Xh, groups)):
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
        preds["P5_mlp"][te] = mlp_predict(Xu[tr], Xh[tr], Xu[te], quick=args.quick)
        print(f"fold {fold} done")

    rows = []
    per = pd.DataFrame(index=pd.Index(common, name="ik14"))
    per["scaffold"] = scaf.to_numpy()
    per["ceiling_hepg2"] = ceil_h.to_numpy()
    per["ceiling_u2os"] = ceil_u.to_numpy()
    per["knn_distance"] = knn_dist
    per["source_disagreement"] = disagreement.to_numpy()
    strong = (per.ceiling_u2os >= 0.2).to_numpy()
    for name, P in preds.items():
        rank, cos, p = retrieval(P, Xh)
        per[f"{name}_cosine"] = cos
        per[f"{name}_rank"] = rank
        per[f"{name}_p"] = p
        for label, mask in (("all", np.ones(len(common), bool)), ("strong_u2os", strong)):
            est, lo, hi = cc.bootstrap_ci(
                (p[mask] < 0.05).astype(float),
                scaf.to_numpy()[mask],
                stat=np.nanmean,
                n_boot=n_boot,
                seed=SEED,
            )
            rows.append(
                {
                    "predictor": name,
                    "subset": label,
                    "statistic": "fraction_p<0.05",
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
                    "statistic": "top10",
                    "value": float((rank[mask] <= 10).mean()),
                    "n": int(mask.sum()),
                }
            )
            rows.append(
                {
                    "predictor": name,
                    "subset": label,
                    "statistic": "cosine_to_truth_median",
                    "value": float(np.median(cos[mask])),
                    "n": int(mask.sum()),
                }
            )
            rows.append(
                {
                    "predictor": name,
                    "subset": label,
                    "statistic": "noise_corrected_median",
                    "value": float(
                        np.nanmedian(
                            cc.noise_corrected(cos[mask], ceil_h.to_numpy()[mask], ceil_h.to_numpy()[mask])
                        )
                    ),
                    "n": int(mask.sum()),
                }
            )
    rows.append(
        {
            "predictor": "ceiling",
            "subset": "all",
            "statistic": "hepg2_split_half_cosine_median",
            "value": float(ceil_h.median()),
            "n": len(common),
        }
    )
    # HepG2 split-half matching ceiling: can a compound's HepG2 signature from half the plates retrieve itself in the other half?
    rng_c = np.random.default_rng(SEED)
    plates = np.unique(hepg2.Metadata_Plate)
    cf = []
    for _ in range(5):
        half = set(rng_c.permutation(plates)[: len(plates) // 2])
        m = hepg2.Metadata_Plate.isin(half).to_numpy()
        a = cc.consensus(hepg2[m][feats].to_numpy(), hepg2[m].Metadata_ik14.to_numpy())
        b = cc.consensus(hepg2[~m][feats].to_numpy(), hepg2[~m].Metadata_ik14.to_numpy())
        r = cc.cross_context(*a, *b)
        cf.append((float((r.p_empirical < 0.05).mean()), float((r.rank_a_to_b <= 10).mean())))
    rows.append(
        {
            "predictor": "ceiling",
            "subset": "all",
            "statistic": "hepg2_split_half_fraction_p<0.05",
            "value": float(np.median([c[0] for c in cf])),
            "n": len(common),
        }
    )
    rows.append(
        {
            "predictor": "ceiling",
            "subset": "all",
            "statistic": "hepg2_split_half_top10",
            "value": float(np.median([c[1] for c in cf])),
            "n": len(common),
        }
    )
    rows.append(
        {
            "predictor": "chance",
            "subset": "all",
            "statistic": "top10",
            "value": 10 / len(common),
            "n": len(common),
        }
    )
    # H17: paired differences against P0 and P1 on the matching indicator
    for name in ("P2_knn1", "P2_knn5", "P3_ridge", "P4_pls", "P5_mlp"):
        for base in ("P0_identity", "P1_mean"):
            d = (per[f"{name}_p"] < 0.05).astype(float) - (per[f"{base}_p"] < 0.05).astype(float)
            est, lo, hi = cc.bootstrap_ci(
                d.to_numpy(), scaf.to_numpy(), stat=np.nanmean, n_boot=n_boot, seed=SEED
            )
            rows.append(
                {
                    "predictor": name,
                    "subset": f"minus_{base}",
                    "statistic": "H17_paired_diff_matching",
                    "value": est,
                    "ci_low": lo,
                    "ci_high": hi,
                    "n": len(d),
                }
            )
    # H18: do uncertainty signals rank the errors of the best predictor?
    best = max(
        ("P2_knn1", "P2_knn5", "P3_ridge", "P4_pls", "P5_mlp"), key=lambda k: (per[f"{k}_p"] < 0.05).mean()
    )
    err = 1 - per[f"{best}_cosine"]
    for sig in ("knn_distance", "source_disagreement", "ceiling_u2os"):
        ok = per[sig].notna()
        r = spearmanr(per.loc[ok, sig], err[ok])
        boots = []
        rng2 = np.random.default_rng(SEED)
        idx = np.where(ok)[0]
        for _ in range(n_boot):
            b = rng2.choice(idx, size=len(idx), replace=True)
            boots.append(spearmanr(per[sig].to_numpy()[b], err.to_numpy()[b]).statistic)
        rows.append(
            {
                "predictor": best,
                "subset": sig,
                "statistic": "H18_spearman_signal_vs_error",
                "value": r.statistic,
                "ci_low": float(np.nanpercentile(boots, 2.5)),
                "ci_high": float(np.nanpercentile(boots, 97.5)),
                "n": int(ok.sum()),
            }
        )
    # split-conformal on cosine-to-truth of the best predictor: calibrate on half the compounds, test coverage on the rest
    rng3 = np.random.default_rng(SEED)
    cal = rng3.random(len(common)) < 0.5
    cos_best = per[f"{best}_cosine"].to_numpy()
    q = np.quantile(cos_best[cal], 0.1)  # lower bound such that 90% of calibration compounds exceed it
    rows.append(
        {
            "predictor": best,
            "subset": "conformal",
            "statistic": "lower_bound_cosine_90",
            "value": float(q),
            "n": int(cal.sum()),
        }
    )
    rows.append(
        {
            "predictor": best,
            "subset": "conformal",
            "statistic": "coverage_on_test",
            "value": float((cos_best[~cal] >= q).mean()),
            "n": int((~cal).sum()),
        }
    )
    # conditional conformal by knn distance tercile
    terc = pd.qcut(per.knn_distance, 3, labels=["near", "mid", "far"])
    for lab in ("near", "mid", "far"):
        m = (terc == lab).to_numpy()
        qq = np.quantile(cos_best[cal & m], 0.1)
        rows.append(
            {
                "predictor": best,
                "subset": f"conformal_{lab}",
                "statistic": "lower_bound_cosine_90",
                "value": float(qq),
                "n": int((cal & m).sum()),
            }
        )
        rows.append(
            {
                "predictor": best,
                "subset": f"conformal_{lab}",
                "statistic": "coverage_on_test",
                "value": float((cos_best[~cal & m] >= qq).mean()),
                "n": int((~cal & m).sum()),
            }
        )

    summ = pd.DataFrame(rows)
    summ.to_csv(TABLES / "stage_d_predict_hepg2_summary.csv", index=False)
    per.to_csv(TABLES / "stage_d_predict_hepg2_per_compound.csv")
    pd.set_option("display.width", 220)
    print(
        summ[summ.statistic.isin(["fraction_p<0.05", "top10", "cosine_to_truth_median"])]
        .pivot_table(index=["predictor", "subset"], columns="statistic", values="value")
        .round(3)
        .to_string()
    )
    print(
        summ[summ.statistic.str.startswith(("H17", "H18", "lower_bound", "coverage", "hepg2"))]
        .round(3)
        .to_string(index=False)
    )

    plt.rcParams.update({"figure.dpi": 150, "font.size": 9})
    fig, ax = plt.subplots(figsize=(6, 3.8))
    s = summ[(summ.statistic == "fraction_p<0.05") & summ.subset.isin(["all", "strong_u2os"])].pivot(
        index="predictor", columns="subset", values="value"
    )
    s.plot.bar(ax=ax)
    ax.axhline(0.05, color="grey", ls="--", lw=0.8)
    ax.set_ylabel("held-out compounds whose HepG2 signature is retrieved (p < 0.05)")
    ax.set_title("Predicting HepG2 from U2OS, EU-OPENSCREEN, same laboratory")
    ax.tick_params(axis="x", rotation=45, labelsize=8)
    fig.tight_layout()
    fig.savefig(FIGS / "fig16_predict_hepg2.png")
    print("done")


if __name__ == "__main__":
    main()
