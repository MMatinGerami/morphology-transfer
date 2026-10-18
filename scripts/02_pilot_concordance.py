"""Stage A: pre-registered concordance analysis on the JUMP pilot (A549 vs U2OS, one laboratory).

Implements Q1 to Q7 of prereg/PREREGISTRATION.md (with amendment A1). Writes:
  results/tables/pilot_per_perturbation.csv   one row per (perturbation type, time, perturbation)
  results/tables/pilot_summary.csv            medians with 95% bootstrap CIs, retrieval, activity
  results/tables/pilot_hypotheses.csv         the pre-registered decision rules evaluated
  results/figures/fig1_*.png ... fig5_*.png

usage: uv run scripts/02_pilot_concordance.py [--quick]   (--quick: fewer permutations/bootstraps)
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from morphology_transfer import concordance as cc

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
TABLES = ROOT / "results" / "tables"
FIGS = ROOT / "results" / "figures"
SEED = 20261018
LINES = ("A549", "U2OS")
TIMES = {"compound": (24, 48), "crispr": (96, 144), "orf": (48, 96)}
TAG = ""
POLISH = False
VARIANT = ""
COUNT_WINDOW = (0.7, 1.3)


def load(ptype: str) -> tuple[pd.DataFrame, list[str]]:
    df = pd.read_parquet(PROC / f"pilot_wells_{ptype}{VARIANT}.parquet")
    feats = [c for c in df.columns if not c.startswith("Metadata_")]
    # perturbation identity: compounds by InChIKey (merges re-plated samples), genes by symbol
    if ptype == "compound":
        df["pert_id"] = df.Metadata_InChIKey.where(df.Metadata_pert_type == "trt")
        # compounds: use Parental plates only for the main contrast (Cas9 plates are a clone control)
        df = df[df.Metadata_Cell_line == "Parental"]
    else:
        df["pert_id"] = df.Metadata_gene.where(df.Metadata_pert_type == "trt")
    df["is_negcon"] = df.Metadata_control_type.eq("negcon")
    df = df.reset_index(drop=True)
    if POLISH:
        df = cc.polish_wells(df, feats)
    return df, feats


def relative_cell_count(df: pd.DataFrame) -> pd.Series:
    """Per perturbation: median over plates of (treated proxy / plate negcon median proxy)."""
    neg = df[df.is_negcon].groupby("Metadata_Plate").Metadata_cell_count_proxy.median()
    trt = df[df.pert_id.notna()].copy()
    trt["rel"] = trt.Metadata_cell_count_proxy / trt.Metadata_Plate.map(neg)
    return trt.groupby("pert_id").rel.median()


def analyse_context(df: pd.DataFrame, feats: list[str], line: str, time: int, n_perm: int) -> dict:
    sub = df[(df.Metadata_Cell_type == line) & (df.Metadata_Time == time)]
    trt = sub[sub.pert_id.notna()]
    ids, cons = cc.consensus(trt[feats].to_numpy(), trt.pert_id.to_numpy())
    ceil = cc.replicate_ceiling(
        trt[feats].to_numpy(), trt.pert_id.to_numpy(), trt.Metadata_Plate.to_numpy(), seed=SEED
    )
    ceil_spec = cc.replicate_ceiling(
        trt[feats].to_numpy(),
        trt.pert_id.to_numpy(),
        trt.Metadata_Plate.to_numpy(),
        seed=SEED,
        remove_generic=True,
    )
    act = cc.activity_map(
        sub[feats].to_numpy(),
        sub.pert_id.to_numpy(),
        sub.is_negcon.to_numpy(),
        sub.Metadata_Plate.to_numpy(),
        n_perm=n_perm,
        seed=SEED,
    )
    norm = pd.Series(np.linalg.norm(cons, axis=1), index=ids, name="norm")
    return {
        "ids": ids,
        "cons": cons,
        "ceiling": ceil,
        "ceiling_specific": ceil_spec,
        "cons_specific": cc.specific_part(cons),
        "activity": act,
        "norm": norm,
        "rel_count": relative_cell_count(sub),
        "n_plates": sub.Metadata_Plate.nunique(),
        "n_wells": len(trt),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--polished", action="store_true", help="remove per-plate row/column position effects (prereg C9.1)")
    ap.add_argument("--tag", default="", help="suffix for output files")
    ap.add_argument("--variant", default="", help="pilot table suffix, e.g. _full for the unselected feature variant")
    args = ap.parse_args()
    global TAG, POLISH, VARIANT
    VARIANT = args.variant
    TAG, POLISH = args.tag or (("_polished" if args.polished else "") + VARIANT), args.polished
    n_perm = 50 if args.quick else 200
    n_boot = 300 if args.quick else 2000
    TABLES.mkdir(parents=True, exist_ok=True)
    FIGS.mkdir(parents=True, exist_ok=True)

    per_rows = []
    summary = []
    contexts: dict[tuple[str, str, int], dict] = {}
    scaffold_blocks: dict[str, str] = {}

    for ptype, times in TIMES.items():
        df, feats = load(ptype)
        if ptype == "compound":
            smi = (
                df[df.pert_id.notna()]
                .drop_duplicates("pert_id")
                .set_index("pert_id")
                .Metadata_smiles
            )
            scaffold_blocks = cc.murcko_scaffolds(smi).to_dict()
        for line in LINES:
            for t in times:
                ctx = analyse_context(df, feats, line, t, n_perm)
                contexts[(ptype, line, t)] = ctx
                summary.append(
                    {
                        "perturbation_type": ptype,
                        "context": f"{line}_{t}h",
                        "statistic": "replicate_ceiling_cosine_median",
                        "value": float(ctx["ceiling"].ceiling_cosine.median()),
                        "n": len(ctx["ceiling"]),
                        "n_plates": ctx["n_plates"],
                    }
                )
                summary.append(
                    {
                        "perturbation_type": ptype,
                        "context": f"{line}_{t}h",
                        "statistic": "fraction_active_mAP_p<0.05",
                        "value": float((ctx["activity"].p_perm < 0.05).mean()),
                        "n": len(ctx["activity"]),
                        "n_plates": ctx["n_plates"],
                    }
                )
                print(
                    f"{ptype} {line} {t}h: {ctx['n_plates']} plates, {len(ctx['ceiling'])} perturbations, "
                    f"ceiling cos {ctx['ceiling'].ceiling_cosine.median():.3f}, "
                    f"active {(ctx['activity'].p_perm < 0.05).mean():.2f}"
                )

        # Q2 to Q5: cross-line at matched time; Q7: cross-time within line
        for t in times:
            a, u = contexts[(ptype, "A549", t)], contexts[(ptype, "U2OS", t)]
            res = cc.cross_context(a["ids"], a["cons"], u["ids"], u["cons"])
            res["ceiling_A549"] = a["ceiling"].ceiling_cosine.reindex(res.index)
            res["ceiling_U2OS"] = u["ceiling"].ceiling_cosine.reindex(res.index)
            res["cosine_noise_corrected"] = cc.noise_corrected(
                res.cosine.to_numpy(), res.ceiling_A549.to_numpy(), res.ceiling_U2OS.to_numpy()
            )
            spec = cc.cross_context(a["ids"], a["cons_specific"], u["ids"], u["cons_specific"])
            res["cosine_specific"] = spec.cosine.reindex(res.index)
            res["null_mean_specific"] = spec.null_mean.reindex(res.index)
            res["p_empirical_specific"] = spec.p_empirical.reindex(res.index)
            res["rank_a_to_b_specific"] = spec.rank_a_to_b.reindex(res.index)
            res["rank_b_to_a_specific"] = spec.rank_b_to_a.reindex(res.index)
            res["ceiling_specific_A549"] = a["ceiling_specific"].ceiling_cosine.reindex(res.index)
            res["ceiling_specific_U2OS"] = u["ceiling_specific"].ceiling_cosine.reindex(res.index)
            res["cosine_specific_noise_corrected"] = cc.noise_corrected(
                res.cosine_specific.to_numpy(),
                res.ceiling_specific_A549.to_numpy(),
                res.ceiling_specific_U2OS.to_numpy(),
            )
            res["mAP_A549"] = a["activity"].mAP.reindex(res.index)
            res["mAP_U2OS"] = u["activity"].mAP.reindex(res.index)
            res["active_A549"] = (a["activity"].p_perm < 0.05).reindex(res.index)
            res["active_U2OS"] = (u["activity"].p_perm < 0.05).reindex(res.index)
            res["norm_A549"] = a["norm"].reindex(res.index)
            res["norm_U2OS"] = u["norm"].reindex(res.index)
            res["rel_count_A549"] = a["rel_count"].reindex(res.index)
            res["rel_count_U2OS"] = u["rel_count"].reindex(res.index)
            res["perturbation_type"] = ptype
            res["time_h"] = t
            res["comparison"] = "A549_vs_U2OS"
            res["scaffold"] = res.index.map(scaffold_blocks) if ptype == "compound" else res.index
            per_rows.append(res.reset_index())

            both_active = res.active_A549.fillna(False) & res.active_U2OS.fillna(False)
            blocks = res.scaffold.to_numpy()

            def add(stat_name, vals, mask=None, extra=None):
                v = (
                    vals.to_numpy(dtype=float)
                    if hasattr(vals, "to_numpy")
                    else np.asarray(vals, float)
                )
                b = blocks
                if mask is not None:
                    v, b = v[mask], b[mask]
                if np.isfinite(v).sum() < 3:
                    return
                stat = np.nanmean if "fraction" in stat_name else np.nanmedian
                est, lo, hi = cc.bootstrap_ci(v, b, stat=stat, n_boot=n_boot, seed=SEED)
                summary.append(
                    {
                        "perturbation_type": ptype,
                        "context": f"A549_vs_U2OS_{t}h",
                        "statistic": stat_name,
                        "value": est,
                        "ci_low": lo,
                        "ci_high": hi,
                        "n": int(np.isfinite(v).sum()),
                        **(extra or {}),
                    }
                )

            add("cross_line_cosine_median", res.cosine)
            add("cross_line_cosine_median_both_active", res.cosine, both_active.to_numpy())
            add("cross_line_cosine_noise_corrected_median", res.cosine_noise_corrected)
            add(
                "cross_line_cosine_noise_corrected_median_both_active",
                res.cosine_noise_corrected,
                both_active.to_numpy(),
            )
            add("null_cosine_mean_median", res.null_mean)
            add("specific_cross_line_cosine_median", res.cosine_specific)
            add(
                "specific_cross_line_cosine_median_both_active",
                res.cosine_specific,
                both_active.to_numpy(),
            )
            add("specific_null_cosine_mean_median", res.null_mean_specific)
            add(
                "specific_cross_line_cosine_noise_corrected_median",
                res.cosine_specific_noise_corrected,
            )
            add(
                "specific_cross_line_cosine_noise_corrected_median_both_active",
                res.cosine_specific_noise_corrected,
                both_active.to_numpy(),
            )
            add("specific_fraction_p<0.05", (res.p_empirical_specific < 0.05).astype(float))
            add(
                "specific_fraction_p<0.05_both_active",
                (res.p_empirical_specific < 0.05).astype(float),
                both_active.to_numpy(),
            )
            for direction, col in (
                ("A549_to_U2OS", "rank_a_to_b_specific"),
                ("U2OS_to_A549", "rank_b_to_a_specific"),
            ):
                rs = cc.retrieval_summary(res[col].to_numpy(), int(res.n_candidates.iloc[0]))
                for k, v in rs.items():
                    summary.append(
                        {
                            "perturbation_type": ptype,
                            "context": f"A549_vs_U2OS_{t}h",
                            "statistic": f"specific_retrieval_{direction}_{k}",
                            "value": v,
                            "n": len(res),
                        }
                    )
            # specific replicate ceilings per context
            for line, ctxd in (("A549", a), ("U2OS", u)):
                summary.append(
                    {
                        "perturbation_type": ptype,
                        "context": f"{line}_{t}h",
                        "statistic": "specific_replicate_ceiling_cosine_median",
                        "value": float(ctxd["ceiling_specific"].ceiling_cosine.median()),
                        "n": len(ctxd["ceiling_specific"]),
                    }
                )
            add("fraction_p<0.05", (res.p_empirical < 0.05).astype(float))
            add(
                "fraction_p<0.05_both_active",
                (res.p_empirical < 0.05).astype(float),
                both_active.to_numpy(),
            )
            # count-matched subset (Q6)
            cm = (
                res.rel_count_A549.between(*COUNT_WINDOW)
                & res.rel_count_U2OS.between(*COUNT_WINDOW)
            ).to_numpy()
            add(
                "cross_line_cosine_noise_corrected_median_count_matched",
                res.cosine_noise_corrected,
                cm,
            )
            add("cross_line_cosine_median_count_matched", res.cosine, cm)
            add("fraction_p<0.05_count_matched", (res.p_empirical < 0.05).astype(float), cm)

            for direction, col in (
                ("A549_to_U2OS", "rank_a_to_b"),
                ("U2OS_to_A549", "rank_b_to_a"),
            ):
                rs = cc.retrieval_summary(res[col].to_numpy(), int(res.n_candidates.iloc[0]))
                for k, v in rs.items():
                    summary.append(
                        {
                            "perturbation_type": ptype,
                            "context": f"A549_vs_U2OS_{t}h",
                            "statistic": f"retrieval_{direction}_{k}",
                            "value": v,
                            "n": len(res),
                        }
                    )
            # Q5 activity transfer
            ok = res.mAP_A549.notna() & res.mAP_U2OS.notna()
            rho = spearmanr(res.mAP_A549[ok], res.mAP_U2OS[ok]).statistic
            rho_norm = spearmanr(res.norm_A549[ok], res.norm_U2OS[ok]).statistic
            n_act_a = int(res.active_A549.fillna(False).sum())
            frac_shared = float(both_active.sum() / n_act_a) if n_act_a else np.nan
            # phi coefficient between activity calls in the two lines (base-rate corrected association)
            a_ = res.active_A549.fillna(False).astype(int)
            u_ = res.active_U2OS.fillna(False).astype(int)
            phi = float(np.corrcoef(a_, u_)[0, 1]) if a_.std() > 0 and u_.std() > 0 else np.nan
            base_rate_u2os = float(u_.mean())
            from scipy.stats import rankdata

            cnt = ((res.rel_count_A549.fillna(1) + res.rel_count_U2OS.fillna(1)) / 2)[ok]
            ra, ru, rcn = rankdata(res.mAP_A549[ok]), rankdata(res.mAP_U2OS[ok]), rankdata(cnt)

            def _resid(y, x):
                X = np.c_[np.ones(len(x)), x]
                return y - X @ np.linalg.lstsq(X, y, rcond=None)[0]

            partial = float(np.corrcoef(_resid(ra, rcn), _resid(ru, rcn))[0, 1])
            clipped = float(((res.cosine_noise_corrected >= 1.5) | (res.cosine_noise_corrected <= -1)).mean())
            rho_count = spearmanr(
                res.rel_count_A549[ok].fillna(1), res.rel_count_U2OS[ok].fillna(1)
            ).statistic
            for name, val in (
                ("activity_spearman_mAP", rho),
                ("activity_spearman_norm", rho_norm),
                ("fraction_active_in_A549_also_active_in_U2OS", frac_shared),
                ("base_rate_active_U2OS", base_rate_u2os),
                ("phi_activity_calls_across_lines", phi),
                ("activity_spearman_mAP_partial_on_count", partial),
                ("fraction_noise_corrected_clipped", clipped),
                ("cell_count_spearman_across_lines", rho_count),
            ):
                summary.append(
                    {
                        "perturbation_type": ptype,
                        "context": f"A549_vs_U2OS_{t}h",
                        "statistic": name,
                        "value": float(val),
                        "n": int(ok.sum()),
                    }
                )
            # count-only predictor of the cross-line signature: does |rel count - 1| explain cosine?
            dev = ((res.rel_count_A549 - 1).abs() + (res.rel_count_U2OS - 1).abs()) / 2
            okc = dev.notna() & res.cosine.notna()
            summary.append(
                {
                    "perturbation_type": ptype,
                    "context": f"A549_vs_U2OS_{t}h",
                    "statistic": "spearman_count_deviation_vs_cross_line_cosine",
                    "value": float(spearmanr(dev[okc], res.cosine[okc]).statistic),
                    "n": int(okc.sum()),
                }
            )

        # A2(iii): anomaly-matched sensitivity, compounds 48 h, U2OS anomaly-free plates only
        if ptype == "compound":
            sub = df[
                (df.Metadata_Cell_type == "U2OS")
                & (df.Metadata_Time == 48)
                & (df.Metadata_Anomaly == "none")
            ]
            trt = sub[sub.pert_id.notna()]
            ids_u, cons_u = cc.consensus(trt[feats].to_numpy(), trt.pert_id.to_numpy())
            a = contexts[("compound", "A549", 48)]
            sens = cc.cross_context(a["ids"], a["cons"], ids_u, cons_u)
            rs = cc.retrieval_summary(sens.rank_a_to_b.to_numpy(), int(sens.n_candidates.iloc[0]))
            for name, val in (
                ("anomaly_free_cross_line_cosine_median", float(sens.cosine.median())),
                ("anomaly_free_fraction_p<0.05", float((sens.p_empirical < 0.05).mean())),
                ("anomaly_free_retrieval_A549_to_U2OS_top10", rs["top10"]),
                ("anomaly_free_retrieval_A549_to_U2OS_mAP", rs["mAP"]),
                ("anomaly_free_n_U2OS_plates", float(sub.Metadata_Plate.nunique())),
            ):
                summary.append(
                    {
                        "perturbation_type": ptype,
                        "context": "A549_vs_U2OS_48h",
                        "statistic": name,
                        "value": val,
                        "n": len(sens),
                    }
                )

        # C9.4: residualise every feature on the cell-count proxy within plate, recompute Q2 and Q4
        for t in times:
            dres = df.copy()
            X = np.array(dres[feats].to_numpy(float), copy=True)
            cnt = dres.Metadata_cell_count_proxy.to_numpy(float)
            for _, idx in dres.groupby("Metadata_Plate").indices.items():
                c = cnt[idx]
                okc = np.isfinite(c)
                if okc.sum() < 10:
                    continue
                Xd = np.c_[np.ones(okc.sum()), c[okc]]
                beta = np.linalg.lstsq(Xd, X[idx][okc], rcond=None)[0]
                X[idx[okc]] = X[idx][okc] - Xd @ beta + beta[0]
            dres[feats] = X
            a = dres[(dres.Metadata_Cell_type == "A549") & (dres.Metadata_Time == t) & dres.pert_id.notna()]
            u = dres[(dres.Metadata_Cell_type == "U2OS") & (dres.Metadata_Time == t) & dres.pert_id.notna()]
            rr = cc.cross_context(*cc.consensus(a[feats].to_numpy(), a.pert_id.to_numpy()), *cc.consensus(u[feats].to_numpy(), u.pert_id.to_numpy()))
            rsr = cc.retrieval_summary(rr.rank_a_to_b.to_numpy(), int(rr.n_candidates.iloc[0]))
            for name, val in (
                ("count_residualised_cross_line_cosine_median", float(rr.cosine.median())),
                ("count_residualised_fraction_p<0.05", float((rr.p_empirical < 0.05).mean())),
                ("count_residualised_retrieval_A549_to_U2OS_top10", rsr["top10"]),
            ):
                summary.append({"perturbation_type": ptype, "context": f"A549_vs_U2OS_{t}h", "statistic": name, "value": val, "n": len(rr)})

        # Q7 time effect within each line
        t1, t2 = times
        for line in LINES:
            c1, c2 = contexts[(ptype, line, t1)], contexts[(ptype, line, t2)]
            rt = cc.cross_context(c1["ids"], c1["cons"], c2["ids"], c2["cons"])
            rt["ceiling_t1"] = c1["ceiling"].ceiling_cosine.reindex(rt.index)
            rt["ceiling_t2"] = c2["ceiling"].ceiling_cosine.reindex(rt.index)
            rt["cosine_noise_corrected"] = cc.noise_corrected(
                rt.cosine.to_numpy(), rt.ceiling_t1.to_numpy(), rt.ceiling_t2.to_numpy()
            )
            rt["perturbation_type"] = ptype
            rt["time_h"] = np.nan
            rt["comparison"] = f"{line}_{t1}h_vs_{t2}h"
            blocks = (
                rt.index.map(scaffold_blocks).to_numpy()
                if ptype == "compound"
                else rt.index.to_numpy()
            )
            for name, vals in (
                ("cross_time_cosine_median", rt.cosine),
                ("cross_time_cosine_noise_corrected_median", rt.cosine_noise_corrected),
                ("fraction_p<0.05", (rt.p_empirical < 0.05).astype(float)),
            ):
                v = vals.to_numpy(dtype=float)
                stat = np.nanmean if "fraction" in name else np.nanmedian
                est, lo, hi = cc.bootstrap_ci(v, blocks, stat=stat, n_boot=n_boot, seed=SEED)
                summary.append(
                    {
                        "perturbation_type": ptype,
                        "context": f"{line}_{t1}h_vs_{t2}h",
                        "statistic": name,
                        "value": est,
                        "ci_low": lo,
                        "ci_high": hi,
                        "n": int(np.isfinite(v).sum()),
                    }
                )
            per_rows.append(rt.reset_index())

    per = pd.concat(per_rows, ignore_index=True)
    per.to_csv(TABLES / f"pilot_per_perturbation{TAG}.csv", index=False)
    summ = pd.DataFrame(summary)
    summ.to_csv(TABLES / f"pilot_summary{TAG}.csv", index=False)

    # ---------------- pre-registered decision rules ----------------
    def get(ptype, context, stat):
        row = summ[
            (summ.perturbation_type == ptype) & (summ.context == context) & (summ.statistic == stat)
        ]
        return float(row.value.iloc[0]) if len(row) else np.nan

    hyp = []
    for ptype, (t1, t2) in TIMES.items():
        for t in (t1, t2):
            ctx = f"A549_vs_U2OS_{t}h"
            frac = get(ptype, ctx, "fraction_p<0.05_both_active")
            hyp.append(
                (ptype, t, "H1 majority of both-active perturbations p<0.05", frac, frac > 0.5)
            )
            rho = get(ptype, ctx, "activity_spearman_mAP")
            ncc = get(ptype, ctx, "cross_line_cosine_noise_corrected_median")
            hyp.append(
                (
                    ptype,
                    t,
                    "H2 activity spearman > noise-corrected cosine median",
                    rho - ncc,
                    rho > ncc,
                )
            )
            cm = get(ptype, ctx, "cross_line_cosine_noise_corrected_median_count_matched")
            null = get(ptype, ctx, "null_cosine_mean_median")
            hyp.append(
                (
                    ptype,
                    t,
                    "H0 count-matched noise-corrected cosine above null",
                    cm - null,
                    cm > null,
                )
            )
        # H4: time effect vs line effect, compared at the first time point's line contrast
        for line in LINES:
            ct = get(ptype, f"{line}_{t1}h_vs_{t2}h", "cross_time_cosine_median")
            cl = get(ptype, f"A549_vs_U2OS_{t1}h", "cross_line_cosine_median")
            cl2 = get(ptype, f"A549_vs_U2OS_{t2}h", "cross_line_cosine_median")
            hyp.append(
                (
                    ptype,
                    np.nan,
                    f"H4 time effect ({line}) smaller than line effect: cos_time > max(cos_line)",
                    ct - max(cl, cl2),
                    ct > max(cl, cl2),
                )
            )
    # H3 compounds > crispr at the matched "long" time point (48 h vs 144 h) on noise-corrected cosine
    comp = per[
        (per.perturbation_type == "compound")
        & (per.comparison == "A549_vs_U2OS")
        & (per.time_h == 48)
    ]
    cri = per[
        (per.perturbation_type == "crispr")
        & (per.comparison == "A549_vs_U2OS")
        & (per.time_h == 144)
    ]
    rng = np.random.default_rng(SEED)
    a = comp.cosine_noise_corrected.dropna().to_numpy()
    b = cri.cosine_noise_corrected.dropna().to_numpy()
    comp_blocks = comp.dropna(subset=["cosine_noise_corrected"]).scaffold.to_numpy()
    uniq_b = np.unique(comp_blocks)
    members = {bk: np.where(comp_blocks == bk)[0] for bk in uniq_b}
    diffs = []
    for _ in range(n_boot):
        pick = rng.choice(uniq_b, size=len(uniq_b), replace=True)
        ia_ = np.concatenate([members[bk] for bk in pick])
        diffs.append(np.median(a[ia_]) - np.median(rng.choice(b, len(b))))
    lo, hi = np.percentile(diffs, [2.5, 97.5])
    hyp.append(
        (
            "compound_vs_crispr",
            np.nan,
            "H3 compounds transfer more than CRISPR (median diff, 95% CI excludes 0)",
            float(np.median(a) - np.median(b)),
            bool(lo > 0 or hi < 0),
        )
    )
    hyp_df = pd.DataFrame(
        hyp, columns=["perturbation_type", "time_h", "rule", "value", "supported"]
    )
    hyp_df.to_csv(TABLES / f"pilot_hypotheses{TAG}.csv", index=False)
    print(hyp_df.to_string())

    # ---------------- figures ----------------
    plt.rcParams.update({"figure.dpi": 150, "font.size": 9})

    # Fig 1: cross-line cosine vs null, per type and time; noise-corrected alongside
    fig, axes = plt.subplots(2, 3, figsize=(11, 6), sharey="row")
    for j, ptype in enumerate(TIMES):
        d = per[(per.perturbation_type == ptype) & (per.comparison == "A549_vs_U2OS")]
        ax = axes[0, j]
        for t, color in zip(TIMES[ptype], ("tab:blue", "tab:orange"), strict=True):
            dt = d[d.time_h == t]
            ax.hist(
                dt.null_mean,
                bins=30,
                alpha=0.3,
                color="grey",
                label="null (mismatched)" if t == TIMES[ptype][0] else None,
            )
            ax.hist(dt.cosine, bins=30, alpha=0.6, color=color, label=f"matched, {t} h")
        ax.set_title(f"{ptype}: A549 vs U2OS, raw cosine")
        ax.set_xlabel("cosine similarity")
        ax.legend(fontsize=7)
        ax = axes[1, j]
        for t, color in zip(TIMES[ptype], ("tab:blue", "tab:orange"), strict=True):
            dt = d[d.time_h == t]
            ax.hist(
                dt.cosine_noise_corrected.dropna(), bins=30, alpha=0.6, color=color, label=f"{t} h"
            )
        ax.axvline(1.0, color="k", ls="--", lw=0.8)
        ax.set_title("noise-corrected (1 = replicate ceiling)")
        ax.set_xlabel("cosine / replicate ceiling")
        ax.legend(fontsize=7)
    axes[0, 0].set_ylabel("perturbations")
    axes[1, 0].set_ylabel("perturbations")
    fig.tight_layout()
    fig.savefig(FIGS / f"fig1_cross_line_concordance{TAG}.png")
    plt.close(fig)

    # Fig 2: retrieval: fraction with rank <= k
    fig, ax = plt.subplots(figsize=(5, 4))
    for ptype in TIMES:
        for t in TIMES[ptype]:
            d = per[
                (per.perturbation_type == ptype)
                & (per.comparison == "A549_vs_U2OS")
                & (per.time_h == t)
            ]
            ks = np.arange(1, 51)
            ax.plot(
                ks, [(d.rank_a_to_b <= k).mean() for k in ks], label=f"{ptype} {t} h (n={len(d)})"
            )
    n = per[per.comparison == "A549_vs_U2OS"].groupby(["perturbation_type", "time_h"]).size().min()
    ax.plot(ks, ks / n, color="grey", ls="--", label="chance (smallest set)")
    ax.set_xlabel("k")
    ax.set_ylabel("fraction of perturbations whose U2OS match is in top k")
    ax.set_title("Retrieval of the same perturbation across lines (query A549)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(FIGS / f"fig2_cross_line_retrieval{TAG}.png")
    plt.close(fig)

    # Fig 3: activity transfer scatter
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.6))
    for ax, ptype in zip(axes, TIMES, strict=True):
        t = TIMES[ptype][1]
        d = per[
            (per.perturbation_type == ptype)
            & (per.comparison == "A549_vs_U2OS")
            & (per.time_h == t)
        ]
        sc = ax.scatter(
            d.mAP_A549, d.mAP_U2OS, c=d.cosine, cmap="coolwarm", vmin=-0.5, vmax=0.5, s=12
        )
        ax.set_xlabel("activity mAP in A549")
        ax.set_ylabel("activity mAP in U2OS")
        ax.set_title(f"{ptype}, {t} h")
    fig.colorbar(sc, ax=axes, label="cross-line cosine", shrink=0.8)
    fig.savefig(FIGS / f"fig3_activity_transfer{TAG}.png", bbox_inches="tight")
    plt.close(fig)

    # Fig 4: cell-count control
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.6))
    for ax, ptype in zip(axes, TIMES, strict=True):
        t = TIMES[ptype][1]
        d = per[
            (per.perturbation_type == ptype)
            & (per.comparison == "A549_vs_U2OS")
            & (per.time_h == t)
        ]
        dev = ((d.rel_count_A549 - 1).abs() + (d.rel_count_U2OS - 1).abs()) / 2
        ax.scatter(dev, d.cosine, s=12, alpha=0.7)
        ax.set_xlabel("mean |relative cell count - 1| (proxy)")
        ax.set_ylabel("cross-line cosine")
        ax.set_title(f"{ptype}, {t} h")
    fig.tight_layout()
    fig.savefig(FIGS / f"fig4_cell_count_control{TAG}.png")
    plt.close(fig)

    # Fig 5: line effect vs time effect
    fig, ax = plt.subplots(figsize=(6, 4))
    rows = summ[summ.statistic.isin(["cross_line_cosine_median", "cross_time_cosine_median"])]
    labels = rows.perturbation_type + " | " + rows.context
    y = np.arange(len(rows))
    ax.errorbar(
        rows.value,
        y,
        xerr=[rows.value - rows.ci_low, rows.ci_high - rows.value],
        fmt="o",
        capsize=2,
    )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=7)
    ax.set_xlabel("median cosine of matched perturbations (95% bootstrap CI)")
    ax.set_title("Same perturbation: across lines (line effect) vs across time (time effect)")
    ax.axvline(0, color="grey", lw=0.8)
    fig.tight_layout()
    fig.savefig(FIGS / f"fig5_line_vs_time_effect{TAG}.png")
    plt.close(fig)

    with open(TABLES / f"pilot_run_info{TAG}.json", "w") as f:
        json.dump(
            {"seed": SEED, "n_perm": n_perm, "n_boot": n_boot, "count_window": COUNT_WINDOW}, f
        )
    print("done")


if __name__ == "__main__":
    main()
