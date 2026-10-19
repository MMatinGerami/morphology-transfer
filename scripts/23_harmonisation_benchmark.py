"""Stage C part 2 (prereg C4, C5): harmonisation benchmark on the JUMP-Target-2 panel plus the pilot.

Methods U0 to U3 (label-free) and S1 to S3 (supervised on bridge compounds), evaluated on held-out,
scaffold-blocked compounds, per source pair. Outputs results/tables/stage_c_harmonisation_*.csv and
results/figures/fig14_harmonisation.png.

usage: uv run scripts/23_harmonisation_benchmark.py [--quick]
"""

from __future__ import annotations

import argparse
import itertools
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.linalg import orthogonal_procrustes
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold

from morphology_transfer import concordance as cc

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
TABLES = ROOT / "results" / "tables"
FIGS = ROOT / "results" / "figures"
SEED = 20261018
REFERENCE = "source_4"
MIN_COMPOUNDS = 250
PILOT_SOURCES = ("pilot_A549", "pilot_U2OS")


def feats_of(df):
    return [c for c in df.columns if not c.startswith("Metadata_")]


# ---------------------------------------------------------------- label-free methods
def u1_standardise(wells: pd.DataFrame, feats, src_col="Metadata_Source"):
    out = wells.copy()
    for idx in out.groupby(src_col).indices.values():
        X = out.iloc[idx][feats].to_numpy(float)
        out.iloc[idx, [out.columns.get_loc(f) for f in feats]] = (X - X.mean(0)) / (X.std(0) + 1e-6)
    return out


def u2_sphere(wells: pd.DataFrame, feats, src_col="Metadata_Source", eps=1e-2):
    out = wells.copy()
    cols = [out.columns.get_loc(f) for f in feats]
    for idx in out.groupby(src_col).indices.values():
        X = out.iloc[idx][feats].to_numpy(float)
        neg = out.iloc[idx].Metadata_is_negcon.to_numpy()
        C = np.cov(X[neg].T) + eps * np.eye(len(feats))
        w, V = np.linalg.eigh(C)
        W = V @ np.diag(1 / np.sqrt(w)) @ V.T
        mu = X[neg].mean(0)
        out.iloc[idx, cols] = (X - mu) @ W
    return out


def u3_harmony(wells: pd.DataFrame, feats, src_col="Metadata_Source", n_pcs=100):
    import harmonypy as hm
    from sklearn.decomposition import PCA

    X = wells[feats].to_numpy(float)
    X = (X - X.mean(0)) / (X.std(0) + 1e-6)
    Z = PCA(n_components=min(n_pcs, X.shape[1] - 1), random_state=SEED).fit_transform(X)
    ho = hm.run_harmony(
        Z, wells[[src_col]].reset_index(drop=True), [src_col], verbose=False, random_state=SEED
    )
    Zc = ho.Z_corr.T if ho.Z_corr.shape[0] == Z.shape[1] else ho.Z_corr
    out = wells[[c for c in wells.columns if c.startswith("Metadata_")]].copy().reset_index(drop=True)
    for k in range(Zc.shape[1]):
        out[f"H_{k}"] = np.asarray(Zc)[:, k]
    return out


# ---------------------------------------------------------------- supervised methods (fit on train compounds)
def consensus_by_source(wells, feats, src_col="Metadata_Source"):
    out = {}
    for src, g in wells.groupby(src_col):
        t = g[g.Metadata_ik14.notna() & ~g.Metadata_is_negcon]
        out[src] = cc.consensus(t[feats].to_numpy(), t.Metadata_ik14.to_numpy())
    return out


def fit_linear_maps(cons, train_ids, kind):
    """Map each source's consensus space to the reference's, fitted on training compounds."""
    ref_ids, ref_cons = cons[REFERENCE]
    maps = {}
    for src, (ids, X) in cons.items():
        common = np.intersect1d(np.intersect1d(ids, ref_ids), train_ids)
        ia = np.searchsorted(ids, common)
        ib = np.searchsorted(ref_ids, common)
        A, B = X[ia], ref_cons[ib]
        if kind == "procrustes":
            A = np.nan_to_num(A, nan=0.0, posinf=50.0, neginf=-50.0)
            B = np.nan_to_num(B, nan=0.0, posinf=50.0, neginf=-50.0)
            try:
                R, _ = orthogonal_procrustes(A, B)
            except np.linalg.LinAlgError:
                from scipy.linalg import svd

                u, _, vt = svd(A.T @ B, lapack_driver="gesvd")
                R = u @ vt
            maps[src] = ("linear", R, np.zeros(B.shape[1]))
        else:
            m = Ridge(alpha=10.0).fit(A, B)
            maps[src] = ("linear", m.coef_.T, m.intercept_)
    return maps


def apply_maps(cons, maps):
    out = {}
    for src, (ids, X) in cons.items():
        _, W, b = maps[src]
        out[src] = (ids, X @ W + b)
    return out


def s3_contrastive(wells, feats, train_ids, src_col="Metadata_Source", dim=64, epochs=30, quick=False):
    import torch
    import torch.nn.functional as F

    torch.manual_seed(SEED)
    device = "mps" if torch.backends.mps.is_available() else "cpu"
    w = wells[wells.Metadata_ik14.notna() | wells.Metadata_is_negcon].reset_index(drop=True)
    sources = sorted(w[src_col].unique())
    s_idx = {s: i for i, s in enumerate(sources)}
    X = torch.tensor(w[feats].to_numpy(np.float32), device=device)
    src = torch.tensor(w[src_col].map(s_idx).to_numpy(), device=device)
    # DMSO wells are encoded (for the same-position control) but never trained on
    train_mask = (w.Metadata_ik14.isin(train_ids) & ~w.Metadata_is_negcon).to_numpy()
    comp_codes, comp = pd.factorize(w.Metadata_ik14)
    comp_t = torch.tensor(comp_codes, device=device)
    enc = torch.nn.ModuleList([torch.nn.Linear(len(feats), dim) for _ in sources]).to(device)
    opt = torch.optim.Adam(enc.parameters(), lr=1e-3)
    tr = np.where(train_mask)[0]
    batch = 1024
    tau = 0.1
    n_epochs = 5 if quick else epochs
    rng_epochs = np.random.default_rng(SEED)
    for _ in range(n_epochs):
        perm = rng_epochs.permutation(tr)
        for start in range(0, len(perm), batch):
            idx = torch.tensor(perm[start : start + batch], device=device)
            xb, sb = X[idx], src[idx]
            z_all = torch.stack([e(xb) for e in enc])  # (n_sources, batch, dim)
            z = z_all[sb, torch.arange(len(idx), device=device)]
            z = F.normalize(z, dim=1)
            sim = z @ z.T / tau
            same_comp = comp_t[idx][:, None] == comp_t[idx][None, :]
            diff_src = src[idx][:, None] != src[idx][None, :]
            pos = same_comp & diff_src
            eye = torch.eye(len(idx), dtype=torch.bool, device=device)
            same_src_same_comp = (
                same_comp & ~diff_src & ~eye
            )  # replicate wells in the same source: neither positive nor negative
            sim = sim.masked_fill(eye | same_src_same_comp, -1e9)
            logp = sim - torch.logsumexp(sim, dim=1, keepdim=True)
            has_pos = pos.any(1)
            if has_pos.sum() == 0:
                continue
            loss = -(logp[pos].sum() / pos.sum())
            opt.zero_grad()
            loss.backward()
            opt.step()
    with torch.no_grad():
        Z = np.empty((len(w), dim), dtype=np.float32)
        for start in range(0, len(w), 8192):
            sl = slice(start, start + 8192)
            z_all = torch.stack([e(X[sl]) for e in enc])
            Z[sl] = z_all[src[sl], torch.arange(z_all.shape[1], device=device)].cpu().numpy()
    out = w[[c for c in w.columns if c.startswith("Metadata_")]].copy()
    for k in range(dim):
        out[f"C_{k}"] = Z[:, k]
    return out


# ---------------------------------------------------------------- evaluation
def evaluate(cons, test_ids, sources_a, sources_b, label):
    rows = []
    for a, b in itertools.product(sources_a, sources_b):
        if a == b or a not in cons or b not in cons:
            continue
        ia, Xa = cons[a]
        ib, Xb = cons[b]
        ka, kb = np.isin(ia, test_ids), np.isin(ib, test_ids)
        if ka.sum() < 10 or kb.sum() < 10:
            continue
        r = cc.cross_context(ia[ka], Xa[ka], ib[kb], Xb[kb])
        r["source_a"], r["source_b"], r["method"] = a, b, label
        rows.append(r.reset_index())
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--polished", action="store_true")
    ap.add_argument("--depth-matched", action="store_true", help="subsample every JUMP source to 4 plates")
    args = ap.parse_args()
    import os

    tag = (
        ("_polished" if args.polished else "")
        + ("_depth4" if args.depth_matched else "")
        + ("_ctrlpolish" if os.environ.get("MT_POLISH") == "control" else "")
    )
    TABLES.mkdir(parents=True, exist_ok=True)
    FIGS.mkdir(parents=True, exist_ok=True)

    panel = pd.read_parquet(PROC / "stage_c" / "jump_target2_wells.parquet")
    feats = feats_of(panel)
    pilot = pd.read_parquet(PROC / "pilot_wells_compound.parquet")
    pilot = pilot[(pilot.Metadata_Cell_line == "Parental") & (pilot.Metadata_Time == 48)].copy()
    pilot["Metadata_ik14"] = pilot.Metadata_InChIKey.str[:14].where(pilot.Metadata_pert_type == "trt")
    pilot["Metadata_is_negcon"] = pilot.Metadata_control_type.eq("negcon")
    pilot["Metadata_Source"] = "pilot_" + pilot.Metadata_Cell_type
    feats = [f for f in feats if f in pilot.columns and pilot[f].notna().all()]
    if args.depth_matched:
        rng_d = np.random.default_rng(SEED)
        keep_plates = []
        for _, g in panel.groupby("Metadata_Source"):
            keep_plates.extend(rng_d.permutation(np.unique(g.Metadata_Plate))[:4])
        panel = panel[panel.Metadata_Plate.isin(keep_plates)].reset_index(drop=True)
    keep_src = [s for s, g in panel.groupby("Metadata_Source") if g.Metadata_ik14.nunique() >= MIN_COMPOUNDS]
    meta_cols = [
        "Metadata_Source",
        "Metadata_Plate",
        "Metadata_Well",
        "Metadata_ik14",
        "Metadata_is_negcon",
    ]
    wells = pd.concat(
        [panel[panel.Metadata_Source.isin(keep_src)][meta_cols + feats], pilot[meta_cols + feats]],
        ignore_index=True,
    )
    n_before = len(wells)
    wells[feats] = wells[feats].replace([np.inf, -np.inf], np.nan)
    wells = wells.dropna(subset=feats).reset_index(drop=True)
    n_clipped = int((wells[feats].abs() > 50).to_numpy().sum())
    wells[feats] = wells[feats].clip(-50, 50)
    if args.polished:
        wells = cc.polish_wells(wells, feats)
        print("position effects removed by per-plate median polish")
    print(
        f"dropped {n_before - len(wells)} wells with missing or infinite features; clipped {n_clipped} values to |z| <= 50"
    )
    jump_sources = sorted(keep_src)
    print(f"{len(wells)} wells, {len(feats)} features, sources: {jump_sources + list(PILOT_SOURCES)}")

    key = pd.read_csv(PROC / "stage_b" / "compounds.csv").set_index("ik14")
    ids_all = np.array(sorted(wells.loc[~wells.Metadata_is_negcon, "Metadata_ik14"].dropna().unique()))
    blocks = key.scaffold.reindex(ids_all).fillna(pd.Series(ids_all, index=ids_all)).to_numpy()
    rng = np.random.default_rng(SEED)
    uniq = np.unique(blocks)
    perm = {b: k for k, b in enumerate(rng.permutation(uniq))}
    groups = np.array([perm[b] for b in blocks])

    # label-free transforms are computed once on all wells (they use no compound labels)
    transformed = {"U0_none": (wells, feats)}
    transformed["U1_source_standardise"] = (u1_standardise(wells, feats), feats)
    transformed["U2_sphering_dmso_eps0.1_prenamed"] = (u2_sphere(wells, feats, eps=1e-1), feats)
    transformed["U2a_sphering_dmso_eps0.01"] = (u2_sphere(wells, feats, eps=1e-2), feats)
    transformed["U2c_sphering_dmso_eps1"] = (u2_sphere(wells, feats, eps=1.0), feats)
    h = u3_harmony(wells, feats)
    transformed["U3_harmony"] = (h, [c for c in h.columns if c.startswith("H_")])

    results = []
    ceil_contrastive = []
    dmso_control = []
    n_folds = 2 if args.quick else 5
    for fold, (train, test) in enumerate(GroupKFold(n_splits=n_folds).split(ids_all, ids_all, groups)):
        train_ids, test_ids = ids_all[train], ids_all[test]
        for name, (w, f) in transformed.items():
            cons = consensus_by_source(w, f)
            results.append(
                evaluate(cons, test_ids, jump_sources, jump_sources, name).assign(fold=fold, pair_type="lab")
            )
            results.append(
                evaluate(cons, test_ids, ["pilot_A549"], jump_sources, name).assign(
                    fold=fold, pair_type="lab_x_line"
                )
            )
            results.append(
                evaluate(cons, test_ids, ["pilot_U2OS"], jump_sources, name).assign(
                    fold=fold, pair_type="lab_pilot"
                )
            )
            results.append(
                evaluate(cons, test_ids, ["pilot_A549"], ["pilot_U2OS"], name).assign(
                    fold=fold, pair_type="line"
                )
            )
        cons0 = consensus_by_source(wells, feats)
        for name, kind in (("S1_procrustes", "procrustes"), ("S2_ridge", "ridge")):
            mapped = apply_maps(cons0, fit_linear_maps(cons0, train_ids, kind))
            results.append(
                evaluate(mapped, test_ids, jump_sources, jump_sources, name).assign(
                    fold=fold, pair_type="lab"
                )
            )
            results.append(
                evaluate(mapped, test_ids, ["pilot_A549"], jump_sources, name).assign(
                    fold=fold, pair_type="lab_x_line"
                )
            )
            results.append(
                evaluate(mapped, test_ids, ["pilot_U2OS"], jump_sources, name).assign(
                    fold=fold, pair_type="lab_pilot"
                )
            )
            results.append(
                evaluate(mapped, test_ids, ["pilot_A549"], ["pilot_U2OS"], name).assign(
                    fold=fold, pair_type="line"
                )
            )
        c = s3_contrastive(wells, feats, set(train_ids), quick=args.quick)
        cf = [x for x in c.columns if x.startswith("C_")]
        cons_c = consensus_by_source(c, cf)
        dmso_pairs = [("pilot_A549", "pilot_U2OS")] + [
            (pl, js) for pl in PILOT_SOURCES for js in jump_sources
        ]
        for la, lb in dmso_pairs:  # the first pair shares a layout; the others do not
            da = c[(c.Metadata_Source == la) & c.Metadata_is_negcon]
            db = c[(c.Metadata_Source == lb) & c.Metadata_is_negcon]
            if len(da) and len(db):
                rd = cc.cross_context(
                    *cc.consensus(da[cf].to_numpy(), da.Metadata_Well.to_numpy()),
                    *cc.consensus(db[cf].to_numpy(), db.Metadata_Well.to_numpy()),
                )
                kd, _ = cc.match_rule(len(rd))
                ra = wells[(wells.Metadata_Source == la) & wells.Metadata_is_negcon]
                rb = wells[(wells.Metadata_Source == lb) & wells.Metadata_is_negcon]
                rr = cc.cross_context(
                    *cc.consensus(ra[feats].to_numpy(), ra.Metadata_Well.to_numpy()),
                    *cc.consensus(rb[feats].to_numpy(), rb.Metadata_Well.to_numpy()),
                )
                for space, r_ in (("contrastive_64d", rd), ("features", rr)):
                    dmso_control.append(
                        {
                            "fold": fold,
                            "pair": f"{la}|{lb}",
                            "space": space,
                            "shared_layout": lb == "pilot_U2OS",
                            "dmso_same_position_cosine": float(r_.cosine.median()),
                            "dmso_same_position_matched": float((r_.rank_a_to_b <= kd).mean()),
                            "n_positions": len(r_),
                        }
                    )
        # representation-matched ceiling: split-half inside each source, in this fold's contrastive space,
        # on the held-out compounds only (the encoder never saw them as labelled pairs)
        rng_cf = np.random.default_rng(SEED + fold)
        for src, g in c.groupby("Metadata_Source"):
            t = g[g.Metadata_ik14.isin(test_ids) & ~g.Metadata_is_negcon]
            plates = np.unique(t.Metadata_Plate)
            if len(plates) < 2:
                continue
            half = set(rng_cf.permutation(plates)[: len(plates) // 2])
            m = t.Metadata_Plate.isin(half).to_numpy()
            r = cc.cross_context(
                *cc.consensus(t[m][cf].to_numpy(), t[m].Metadata_ik14.to_numpy()),
                *cc.consensus(t[~m][cf].to_numpy(), t[~m].Metadata_ik14.to_numpy()),
            )
            kf, _ = cc.match_rule(len(r))
            ceil_contrastive.append(
                {
                    "fold": fold,
                    "source": src,
                    "space": "contrastive_64d_heldout",
                    "fraction_matched": float((r.rank_a_to_b <= kf).mean()),
                    "n": len(r),
                }
            )
        for pt, sa, sb in (
            ("lab", jump_sources, jump_sources),
            ("lab_x_line", ["pilot_A549"], jump_sources),
            ("lab_pilot", ["pilot_U2OS"], jump_sources),
            ("line", ["pilot_A549"], ["pilot_U2OS"]),
        ):
            results.append(
                evaluate(cons_c, test_ids, sa, sb, "S3_contrastive").assign(fold=fold, pair_type=pt)
            )
        print(f"fold {fold} done")

    res = pd.concat([r for r in results if len(r)], ignore_index=True)
    res.to_csv(TABLES / f"stage_c_harmonisation_all_pairs{tag}.csv", index=False)

    # within-source ceilings on the test compounds (U0 features) for noise correction
    ceil = {}
    for src, g in wells.groupby("Metadata_Source"):
        t = g[g.Metadata_ik14.notna() & ~g.Metadata_is_negcon]
        if t.Metadata_Plate.nunique() >= 2:
            ceil[src] = cc.replicate_ceiling(
                t[feats].to_numpy(),
                t.Metadata_ik14.to_numpy(),
                t.Metadata_Plate.to_numpy(),
                seed=SEED,
            ).ceiling_cosine
    ceil_df = pd.DataFrame(ceil)
    ceil_med = ceil_df.median(axis=1)
    # within-source matching ceiling: split each source's plates in two halves, match compounds across halves
    rng2 = np.random.default_rng(SEED)
    ceil_match = []
    for src, g in wells.groupby("Metadata_Source"):
        t = g[g.Metadata_ik14.notna() & ~g.Metadata_is_negcon]
        plates = np.unique(t.Metadata_Plate)
        if len(plates) < 2:
            continue
        for _ in range(5):
            half = set(rng2.permutation(plates)[: len(plates) // 2])
            m = t.Metadata_Plate.isin(half).to_numpy()
            a = cc.consensus(t[m][feats].to_numpy(), t[m].Metadata_ik14.to_numpy())
            b = cc.consensus(t[~m][feats].to_numpy(), t[~m].Metadata_ik14.to_numpy())
            r = cc.cross_context(*a, *b)
            ceil_match.append(
                {
                    "source": src,
                    "fraction_p<0.05": float((r.p_empirical < 0.05).mean()),
                    "top10": float((r.rank_a_to_b <= 10).mean()),
                    "n": len(r),
                }
            )
    ceil_match = pd.DataFrame(ceil_match)
    ceil_match.to_csv(TABLES / f"stage_c_harmonisation_within_source_matching_ceiling{tag}.csv", index=False)
    print(
        "within-source matching ceiling (split-half, all compounds): fraction p<0.05 median over sources "
        f"{ceil_match.groupby('source')['fraction_p<0.05'].median().median():.3f}; top-10 {ceil_match.groupby('source').top10.median().median():.3f} (chance {10 / ceil_match.n.median():.3f})"
    )

    summ = []
    res["match"] = res.rank_a_to_b <= res.n_candidates.map(lambda n: cc.match_rule(int(n))[0])
    per_comp = (
        res.groupby(["method", "pair_type", "group"])
        .agg(
            cosine=("cosine", "median"),
            frac_p=("match", "mean"),
            top10=("rank_a_to_b", lambda r: (r <= 10).mean()),
        )
        .reset_index()
    )
    per_comp["nc"] = per_comp.cosine / ceil_med.reindex(per_comp.group).to_numpy()
    per_comp["scaffold"] = (
        key.scaffold.reindex(per_comp.group)
        .fillna(pd.Series(per_comp.group.to_numpy(), index=per_comp.group))
        .to_numpy()
    )
    per_comp.to_csv(TABLES / f"stage_c_harmonisation_per_compound{tag}.csv", index=False)
    for (m, pt), g in per_comp.groupby(["method", "pair_type"]):
        for stat, col, fn in (
            ("cosine_median", "cosine", np.nanmedian),
            ("fraction_p<0.05", "frac_p", np.nanmean),
            ("top10", "top10", np.nanmean),
            ("noise_corrected_median", "nc", np.nanmedian),
        ):
            est, lo, hi = cc.bootstrap_ci(
                g[col].to_numpy(float),
                g.scaffold.to_numpy(),
                stat=fn,
                n_boot=300 if args.quick else 2000,
                seed=SEED,
            )
            summ.append(
                {
                    "method": m,
                    "pair_type": pt,
                    "statistic": stat,
                    "value": est,
                    "ci_low": lo,
                    "ci_high": hi,
                    "n": len(g),
                }
            )
    summ = pd.DataFrame(summ)
    summ.to_csv(TABLES / f"stage_c_harmonisation_summary{tag}.csv", index=False)
    pd.set_option("display.width", 220)
    print(
        summ[summ.statistic.isin(["cosine_median", "fraction_p<0.05", "top10"])]
        .pivot_table(index=["pair_type", "method"], columns="statistic", values="value")
        .round(3)
        .to_string()
    )

    # H12: paired difference best supervised minus best label-free on lab pairs
    rows_h12 = []
    for pt in ("lab", "lab_x_line", "line", "lab_pilot"):
        lab = per_comp[per_comp.pair_type == pt].pivot(index="group", columns="method", values="frac_p")
        # C9.13: comparisons pre-named in the pre-registration, not selected on the data
        prenamed = {
            "lab": ("S3_contrastive", "U3_harmony"),
            "lab_x_line": ("S1_procrustes", "U3_harmony"),
            "line": ("S1_procrustes", "U3_harmony"),
            "lab_pilot": ("S3_contrastive", "U3_harmony"),
        }
        best_s, best_u = prenamed[pt]
        d = (lab[best_s] - lab[best_u]).dropna()
        est, lo, hi = cc.bootstrap_ci(
            d.to_numpy(),
            key.scaffold.reindex(d.index).fillna(pd.Series(d.index, index=d.index)).to_numpy(),
            stat=np.nanmean,
            n_boot=300 if args.quick else 2000,
            seed=SEED,
        )
        n_test = per_comp[per_comp.pair_type == pt].group.nunique()
        print(
            f"H12 [{pt}]: {best_s} minus {best_u}, matching fraction on held-out compounds: {est:.3f} [{lo:.3f}, {hi:.3f}]"
        )
        rows_h12.append(
            {
                "pair_type": pt,
                "best_supervised": best_s,
                "best_label_free": best_u,
                "paired_diff_matching_fraction": est,
                "ci_low": lo,
                "ci_high": hi,
                "n": len(d),
                "candidates_per_fold": round(n_test / n_folds),
            }
        )
    pd.DataFrame(rows_h12).to_csv(TABLES / f"stage_c_harmonisation_H12{tag}.csv", index=False)
    # C9.13: within-source matching ceiling on the same test folds (split-half inside each source, test compounds only)
    ceil_fold = []
    rng3 = np.random.default_rng(SEED)
    for fold, (_train, test) in enumerate(GroupKFold(n_splits=n_folds).split(ids_all, ids_all, groups)):
        test_ids = ids_all[test]
        for src, g in wells.groupby("Metadata_Source"):
            t = g[g.Metadata_ik14.isin(test_ids) & ~g.Metadata_is_negcon]
            plates = np.unique(t.Metadata_Plate)
            if len(plates) < 2:
                continue
            half = set(rng3.permutation(plates)[: len(plates) // 2])
            m = t.Metadata_Plate.isin(half).to_numpy()
            r = cc.cross_context(
                *cc.consensus(t[m][feats].to_numpy(), t[m].Metadata_ik14.to_numpy()),
                *cc.consensus(t[~m][feats].to_numpy(), t[~m].Metadata_ik14.to_numpy()),
            )
            kf0, _ = cc.match_rule(len(r))
            ceil_fold.append(
                {
                    "fold": fold,
                    "source": src,
                    "space": "features",
                    "fraction_matched": float((r.rank_a_to_b <= kf0).mean()),
                    "fraction_p<0.05": float((r.p_empirical < 0.05).mean()),
                    "top10": float((r.rank_a_to_b <= 10).mean()),
                    "n": len(r),
                }
            )
    ceil_fold = pd.DataFrame(ceil_fold + ceil_contrastive)
    pd.DataFrame(dmso_control).to_csv(TABLES / f"stage_c_harmonisation_dmso_control{tag}.csv", index=False)
    if dmso_control:
        dc = (
            pd.DataFrame(dmso_control)
            .groupby(["shared_layout", "space"])[["dmso_same_position_cosine", "dmso_same_position_matched"]]
            .median()
        )
        print(
            "DMSO same-position control (shared layout = pilot pair; else pilot vs JUMP):\n"
            + dc.round(3).to_string()
        )
    pp = res[
        res.pair_type.isin(["lab_x_line", "line"])
        & res.method.isin(["U0_none", "S1_procrustes", "S3_contrastive"])
    ]
    pp_tab = pp.groupby(["method", "source_a", "source_b"]).match.mean().unstack(0).round(3)
    pp_tab.to_csv(TABLES / f"stage_c_harmonisation_line_pairs_by_layout{tag}.csv")
    print("line change by pair (shared layout only for pilot_A549|pilot_U2OS):\n" + pp_tab.to_string())
    ceil_fold.to_csv(TABLES / f"stage_c_harmonisation_ceiling_test_folds{tag}.csv", index=False)
    print(
        f"within-source matching ceiling on test folds: fraction p<0.05 median {ceil_fold['fraction_p<0.05'].median():.3f}, top-10 {ceil_fold.top10.median():.3f} (candidates about {ceil_fold.n.median():.0f})"
    )
    # bootstrap over sources for the lab-pair statistics of the pre-named methods
    lab_pairs = res[res.pair_type == "lab"]
    rows_src = []
    rng4 = np.random.default_rng(SEED)
    for method in ("U0_none", "U3_harmony", "S1_procrustes", "S3_contrastive"):
        rm = lab_pairs[lab_pairs.method == method]
        vals = []
        for _ in range(300 if args.quick else 1000):
            pick = rng4.choice(jump_sources, size=len(jump_sources), replace=True)
            sub = rm[rm.source_a.isin(pick) & rm.source_b.isin(pick)]
            vals.append(float((sub.p_empirical < 0.05).mean()))
        rows_src.append(
            {
                "method": method,
                "fraction_p<0.05_point": float((rm.p_empirical < 0.05).mean()),
                "ci_low_over_sources": float(np.percentile(vals, 2.5)),
                "ci_high_over_sources": float(np.percentile(vals, 97.5)),
            }
        )
    pd.DataFrame(rows_src).to_csv(TABLES / f"stage_c_harmonisation_source_bootstrap{tag}.csv", index=False)
    print(pd.DataFrame(rows_src).round(3).to_string(index=False))

    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    for ax, stat in zip(axes, ("cosine_median", "fraction_p<0.05"), strict=True):
        s = summ[summ.statistic == stat].pivot(index="method", columns="pair_type", values="value")
        s.plot.bar(ax=ax)
        ax.set_ylabel(stat)
        ax.set_title("Held-out compounds, after harmonisation")
        ax.tick_params(axis="x", rotation=45, labelsize=7)
    fig.tight_layout()
    fig.savefig(FIGS / f"fig14_harmonisation{tag}.png")
    plt.close(fig)
    print("done")


if __name__ == "__main__":
    main()
