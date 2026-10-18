"""Stage B: cross-context transfer of compound signatures across JUMP-U2OS, LINCS-A549 and RxRx3-HUVEC.

Implements prereg sections B1 to B5. Writes results/tables/stage_b_*.csv and results/figures/fig8_* to fig11_*.

usage: uv run scripts/12_stage_b_concordance.py [--quick]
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
from scipy.stats import spearmanr

from morphology_transfer import concordance as cc

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed" / "stage_b"
TABLES = ROOT / "results" / "tables"
FIGS = ROOT / "results" / "figures"
SEED = 20261018
PRIMARY_DOSE = 10.0
COUNT_WINDOW = (0.7, 1.3)


def feats_of(df: pd.DataFrame) -> list[str]:
    return [c for c in df.columns if not c.startswith("Metadata_")]


def consensus_by(df: pd.DataFrame, feats: list[str], key: str) -> tuple[np.ndarray, np.ndarray]:
    trt = df[df[key].notna()]
    return cc.consensus(trt[feats].to_numpy(), trt[key].to_numpy())


def primary_dose_subset(df: pd.DataFrame, at_or_below: bool) -> pd.DataFrame:
    """Per compound, keep wells at the dose closest to PRIMARY_DOSE (at or below it if requested)."""
    d = df[df.Metadata_ik14.notna() & df.Metadata_dose_uM.notna()].copy()
    if at_or_below:
        d = d[d.Metadata_dose_uM <= PRIMARY_DOSE + 1e-9]
    d["_gap"] = (np.log(d.Metadata_dose_uM) - np.log(PRIMARY_DOSE)).abs()
    best = d.groupby("Metadata_ik14")._gap.transform("min")
    return d[d._gap == best].drop(columns="_gap")


def rel_count(df: pd.DataFrame) -> pd.Series:
    if "Metadata_cell_count_proxy" not in df:
        return pd.Series(dtype=float)
    neg = df[df.Metadata_is_negcon].groupby("Metadata_Plate").Metadata_cell_count_proxy.median()
    t = df[df.Metadata_ik14.notna() & ~df.Metadata_is_negcon].copy()
    t["rel"] = t.Metadata_cell_count_proxy / t.Metadata_Plate.map(neg)
    return t.groupby("Metadata_ik14").rel.median()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    n_boot = 300 if args.quick else 2000
    TABLES.mkdir(parents=True, exist_ok=True)
    FIGS.mkdir(parents=True, exist_ok=True)

    key = pd.read_csv(PROC / "compounds.csv").set_index("ik14")
    jump = pd.read_parquet(PROC / "jump_wells.parquet")
    lincs = pd.read_parquet(PROC / "lincs_wells.parquet")
    rxrx3 = pd.read_parquet(PROC / "rxrx3_wells.parquet")
    fj, fl, fr = feats_of(jump), feats_of(lincs), feats_of(rxrx3)
    print(f"features: JUMP {len(fj)}, LINCS {len(fl)}, RxRx3 {len(fr)}")

    jump_trt = jump[jump.Metadata_ik14.notna() & ~jump.Metadata_is_negcon]
    lincs_p = primary_dose_subset(lincs[~lincs.Metadata_is_negcon], at_or_below=False)
    rxrx3_p = primary_dose_subset(rxrx3[~rxrx3.Metadata_is_negcon], at_or_below=True)
    print(
        f"primary-dose wells: LINCS {len(lincs_p)} ({lincs_p.Metadata_ik14.nunique()} compounds, "
        f"median dose {lincs_p.Metadata_dose_uM.median():.2f}), RxRx3 {len(rxrx3_p)} "
        f"({rxrx3_p.Metadata_ik14.nunique()} compounds, median dose {rxrx3_p.Metadata_dose_uM.median():.2f})"
    )

    # ---------- consensus and replicate ceilings per context ----------
    ctx = {}
    for name, df, feats in (
        ("JUMP_U2OS", jump_trt, fj),
        ("LINCS_A549", lincs_p, fl),
        ("RxRx3_HUVEC", rxrx3_p, fr),
    ):
        ids, cons = consensus_by(df, feats, "Metadata_ik14")
        ceil = cc.replicate_ceiling(
            df[feats].to_numpy(),
            df.Metadata_ik14.to_numpy(),
            df.Metadata_Plate.to_numpy(),
            seed=SEED,
        )
        ctx[name] = {
            "ids": ids,
            "cons": cons,
            "ceiling": ceil,
            "rel_count": rel_count(df),
            "n_wells": len(df),
        }
        print(
            f"{name}: {len(ids)} compounds, replicate ceiling median cosine {ceil.ceiling_cosine.median():.3f}"
        )

    summary = []
    per_rows = []

    def add(stat, vals, blocks, context, mask=None, extra=None):
        v = np.asarray(vals, float)
        b = np.asarray(blocks)
        if mask is not None:
            v, b = v[mask], b[mask]
        if np.isfinite(v).sum() < 3:
            return
        fn = np.nanmean if "fraction" in stat else np.nanmedian
        est, lo, hi = cc.bootstrap_ci(v, b, stat=fn, n_boot=n_boot, seed=SEED)
        summary.append(
            {
                "context": context,
                "statistic": stat,
                "value": est,
                "ci_low": lo,
                "ci_high": hi,
                "n": int(np.isfinite(v).sum()),
                **(extra or {}),
            }
        )

    # ---------- B2: site effect inside JUMP (Target-2 compounds across sources), direct cosine ----------
    t2 = jump_trt[jump_trt.Metadata_is_target2]
    per_source = {}
    for src, g in t2.groupby("Metadata_Source"):
        if g.Metadata_ik14.nunique() < 250:
            continue
        per_source[src] = consensus_by(g, fj, "Metadata_ik14")
    pair_rows = []
    for s1, s2 in itertools.combinations(sorted(per_source), 2):
        r = cc.cross_context(*per_source[s1], *per_source[s2])
        r["source_a"], r["source_b"] = s1, s2
        pair_rows.append(r.reset_index())
    # within-source replicate ceilings for Target-2 compounds (plate split inside each source)
    ceil_rows = []
    for src, g in t2.groupby("Metadata_Source"):
        if src not in per_source:
            continue
        c = cc.replicate_ceiling(
            g[fj].to_numpy(), g.Metadata_ik14.to_numpy(), g.Metadata_Plate.to_numpy(), seed=SEED
        )
        c["source"] = src
        ceil_rows.append(c.reset_index())
    t2_ceil = pd.concat(ceil_rows, ignore_index=True)
    t2_ceil.to_csv(TABLES / "stage_b_target2_within_source_ceiling.csv", index=False)
    summary.append(
        {
            "context": "JUMP_U2OS_within_source",
            "statistic": "target2_replicate_ceiling_cosine_median",
            "value": float(t2_ceil.ceiling_cosine.median()),
            "n": len(t2_ceil),
        }
    )
    # validation of the RSA statistic on a known positive: same compounds, same features, two sources
    rsa_val = []
    for s1, s2 in itertools.combinations(sorted(per_source), 2):
        r = cc.rsa_cross_context(*per_source[s1], *per_source[s2])
        rsa_val.append(
            {
                "source_a": s1,
                "source_b": s2,
                "rsa_fraction_p<0.05": float((r.p_empirical < 0.05).mean()),
                "rsa_top10": float((r.rank_a_to_b <= 10).mean()),
                "rsa_spearman_median": float(r.rsa_spearman.median()),
            }
        )
    rsa_val = pd.DataFrame(rsa_val)
    rsa_val.to_csv(TABLES / "stage_b_rsa_validation_sources.csv", index=False)
    summary.append(
        {
            "context": "RSA_validation_JUMP_source_pairs",
            "statistic": "rsa_fraction_p<0.05_median_over_pairs",
            "value": float(rsa_val["rsa_fraction_p<0.05"].median()),
            "n": len(rsa_val),
        }
    )
    summary.append(
        {
            "context": "RSA_validation_JUMP_source_pairs",
            "statistic": "rsa_top10_median_over_pairs",
            "value": float(rsa_val.rsa_top10.median()),
            "n": len(rsa_val),
        }
    )
    site = pd.concat(pair_rows, ignore_index=True)
    site.to_csv(TABLES / "stage_b_site_pairs.csv", index=False)
    site_per = site.groupby("group").agg(
        cosine=("cosine", "median"),
        null_mean=("null_mean", "median"),
        frac_p=("p_empirical", lambda p: (p < 0.05).mean()),
        rank=("rank_a_to_b", "median"),
    )
    site_per["scaffold"] = site_per.index.map(key.scaffold)
    site_per.to_csv(TABLES / "stage_b_site_per_compound.csv")
    add("site_effect_cosine_median", site_per.cosine, site_per.scaffold, "JUMP_U2OS_across_sources")
    add("site_effect_null_median", site_per.null_mean, site_per.scaffold, "JUMP_U2OS_across_sources")
    add(
        "site_effect_fraction_p<0.05",
        site_per.frac_p,
        site_per.scaffold,
        "JUMP_U2OS_across_sources",
    )
    summary.append(
        {
            "context": "JUMP_U2OS_across_sources",
            "statistic": "n_sources",
            "value": len(per_source),
            "n": len(site_per),
        }
    )
    summary.append(
        {
            "context": "JUMP_U2OS_across_sources",
            "statistic": "retrieval_top10_median_over_pairs",
            "value": float(
                site.groupby(["source_a", "source_b"]).apply(lambda g: (g.rank_a_to_b <= 10).mean()).median()
            ),
            "n": len(site_per),
        }
    )
    # the Stage A line effect on the same 302 compounds, for H5
    pilot = pd.read_csv(TABLES / "pilot_per_perturbation.csv")
    pilot = pilot[
        (pilot.perturbation_type == "compound") & (pilot.comparison == "A549_vs_U2OS") & (pilot.time_h == 48)
    ].copy()
    pilot["ik14"] = pilot.group.str[:14]
    pilot = pilot.groupby("ik14").cosine.median().to_frame()
    both = site_per.index.intersection(pilot.index)
    diff = site_per.loc[both, "cosine"].to_numpy() - pilot.loc[both, "cosine"].to_numpy()
    est, lo, hi = cc.bootstrap_ci(diff, site_per.loc[both, "scaffold"].to_numpy(), n_boot=n_boot, seed=SEED)
    summary.append(
        {
            "context": "H5_site_minus_line_same_compounds",
            "statistic": "median_paired_difference_cosine",
            "value": est,
            "ci_low": lo,
            "ci_high": hi,
            "n": len(both),
        }
    )
    summary.append(
        {
            "context": "H5_site_minus_line_same_compounds",
            "statistic": "line_effect_pilot_48h_cosine_median",
            "value": float(pilot.loc[both, "cosine"].median()),
            "n": len(both),
        }
    )
    summary.append(
        {
            "context": "H5_site_minus_line_same_compounds",
            "statistic": "site_effect_cosine_median",
            "value": float(site_per.loc[both, "cosine"].median()),
            "n": len(both),
        }
    )

    # ---------- B3a: RSA across contexts; B3b: ridge map ----------
    pairs = [
        ("JUMP_U2OS", "LINCS_A549"),
        ("JUMP_U2OS", "RxRx3_HUVEC"),
        ("LINCS_A549", "RxRx3_HUVEC"),
    ]
    rsa_tables = {}
    for a, b in pairs:
        A, B = ctx[a], ctx[b]
        r = cc.rsa_cross_context(A["ids"], A["cons"], B["ids"], B["cons"])
        r["scaffold"] = r.index.map(key.scaffold)
        r["ceiling_a"] = A["ceiling"].ceiling_cosine.reindex(r.index)
        r["ceiling_b"] = B["ceiling"].ceiling_cosine.reindex(r.index)
        r["rel_count_lincs"] = ctx["LINCS_A549"]["rel_count"].reindex(r.index)
        r["moa"] = r.index.map(lincs.drop_duplicates("Metadata_ik14").set_index("Metadata_ik14").Metadata_moa)
        r["pert_iname"] = r.index.map(
            lincs.drop_duplicates("Metadata_ik14").set_index("Metadata_ik14").Metadata_pert_iname
        )
        r["pair"] = f"{a}_vs_{b}"
        rsa_tables[(a, b)] = r
        per_rows.append(r.reset_index())
        label = f"{a}_vs_{b}"
        add("rsa_spearman_median", r.rsa_spearman, r.scaffold, label)
        add("rsa_null_median", r.null_mean, r.scaffold, label)
        add("rsa_fraction_p<0.05", (r.p_empirical < 0.05).astype(float), r.scaffold, label)
        rep = ((r.ceiling_a >= 0.2) & (r.ceiling_b >= 0.2)).fillna(False).to_numpy()
        r["both_reproducible"] = rep
        # RSA recomputed with reproducible compounds only (anchors and queries)
        rep_ids = r.index[rep].to_numpy()
        if len(rep_ids) >= 20:
            ka = np.isin(A["ids"], rep_ids)
            kb = np.isin(B["ids"], rep_ids)
            rr = cc.rsa_cross_context(A["ids"][ka], A["cons"][ka], B["ids"][kb], B["cons"][kb])
            rr["scaffold"] = rr.index.map(key.scaffold)
            add("rsa_reproducible_anchors_spearman_median", rr.rsa_spearman, rr.scaffold, label)
            add("rsa_reproducible_anchors_null_median", rr.null_mean, rr.scaffold, label)
            add(
                "rsa_reproducible_anchors_fraction_p<0.05",
                (rr.p_empirical < 0.05).astype(float),
                rr.scaffold,
                label,
            )
            rs = cc.retrieval_summary(rr.rank_a_to_b.to_numpy(), int(rr.n_candidates.iloc[0]))
            for k in ("mAP", "top10", "chance_mAP"):
                summary.append(
                    {
                        "context": label,
                        "statistic": f"rsa_reproducible_anchors_retrieval_a_to_b_{k}",
                        "value": rs[k],
                        "n": len(rr),
                    }
                )
            r["p_empirical_reproducible_anchors"] = rr.p_empirical.reindex(r.index)
            r["rsa_spearman_reproducible_anchors"] = rr.rsa_spearman.reindex(r.index)
        add("rsa_spearman_median_both_reproducible", r.rsa_spearman, r.scaffold, label, rep)
        add(
            "rsa_fraction_p<0.05_both_reproducible",
            (r.p_empirical < 0.05).astype(float),
            r.scaffold,
            label,
            rep,
        )
        summary.append(
            {
                "context": label,
                "statistic": "n_both_reproducible",
                "value": int(rep.sum()),
                "n": len(r),
            }
        )
        for direction, col in (("a_to_b", "rank_a_to_b"), ("b_to_a", "rank_b_to_a")):
            rs = cc.retrieval_summary(r.loc[rep, col].to_numpy(), int(r.n_candidates.iloc[0]))
            for k in ("mAP", "top10"):
                summary.append(
                    {
                        "context": label,
                        "statistic": f"rsa_retrieval_{direction}_{k}_both_reproducible",
                        "value": rs[k],
                        "n": int(rep.sum()),
                    }
                )
        # activity transfer across datasets: does phenotypic strength in A predict strength in B?
        ok = r.ceiling_a.notna() & r.ceiling_b.notna()
        rho = spearmanr(r.ceiling_a[ok], r.ceiling_b[ok]).statistic
        norm_a = pd.Series(np.linalg.norm(A["cons"], axis=1), index=A["ids"]).reindex(r.index)
        norm_b = pd.Series(np.linalg.norm(B["cons"], axis=1), index=B["ids"]).reindex(r.index)
        rho_n = spearmanr(norm_a[ok], norm_b[ok]).statistic
        rep_a, rep_b = (r.ceiling_a >= 0.2), (r.ceiling_b >= 0.2)
        summary.append(
            {
                "context": label,
                "statistic": "activity_spearman_replicate_ceiling",
                "value": float(rho),
                "n": int(ok.sum()),
            }
        )
        summary.append(
            {
                "context": label,
                "statistic": "activity_spearman_consensus_norm",
                "value": float(rho_n),
                "n": int(ok.sum()),
            }
        )
        summary.append(
            {
                "context": label,
                "statistic": "fraction_reproducible_in_A_also_reproducible_in_B",
                "value": float((rep_a & rep_b).sum() / max(rep_a.sum(), 1)),
                "n": int(rep_a.sum()),
            }
        )
        summary.append(
            {
                "context": label,
                "statistic": "fraction_reproducible_in_B_also_reproducible_in_A",
                "value": float((rep_a & rep_b).sum() / max(rep_b.sum(), 1)),
                "n": int(rep_b.sum()),
            }
        )
        cm = r.rel_count_lincs.between(*COUNT_WINDOW).to_numpy()
        add(
            "rsa_fraction_p<0.05_count_matched_lincs",
            (r.p_empirical < 0.05).astype(float),
            r.scaffold,
            label,
            cm,
        )
        add("rsa_spearman_median_count_matched_lincs", r.rsa_spearman, r.scaffold, label, cm)
        for direction, col in (("a_to_b", "rank_a_to_b"), ("b_to_a", "rank_b_to_a")):
            rs = cc.retrieval_summary(r[col].to_numpy(), int(r.n_candidates.iloc[0]))
            for k, v in rs.items():
                summary.append(
                    {
                        "context": label,
                        "statistic": f"rsa_retrieval_{direction}_{k}",
                        "value": v,
                        "n": len(r),
                    }
                )
        # ridge map A -> B and B -> A with scaffold-blocked folds
        common, ia, ib = np.intersect1d(A["ids"], B["ids"], return_indices=True)
        blocks = key.scaffold.reindex(common).fillna(pd.Series(common, index=common)).to_numpy()
        for src_name, src, tgt, tgt_ceiling in (
            (a, A["cons"][ia], B["cons"][ib], B["ceiling"]),
            (b, B["cons"][ib], A["cons"][ia], A["ceiling"]),
        ):
            tgt_name = b if src_name == a else a
            res, _ = cc.ridge_map_cv(common, src, tgt, blocks, seed=SEED)
            rs = cc.retrieval_summary(res["rank"].to_numpy(), len(common))
            # structure-only baseline: nearest training neighbour by Tanimoto on Morgan fingerprints
            tan = tanimoto_baseline(common, tgt, blocks, key)
            rs_t = cc.retrieval_summary(tan, len(common))
            # C9.11a: mean-profile baseline (predict the training compounds' mean target profile)
            mean_pred = np.tile(tgt.mean(axis=0), (len(common), 1))
            simm = cc.cosine_matrix(mean_pred, tgt)
            dm = np.diag(simm).copy()
            offm = simm.copy()
            np.fill_diagonal(offm, np.nan)
            rank_mean = 1 + np.nansum(offm > dm[:, None], axis=1)
            rs_m = cc.retrieval_summary(rank_mean, len(common))
            summary.append(
                {
                    "context": f"ridge_{src_name}_to_{tgt_name}",
                    "statistic": "mean_profile_mAP",
                    "value": rs_m["mAP"],
                    "n": len(common),
                }
            )
            summary.append(
                {
                    "context": f"ridge_{src_name}_to_{tgt_name}",
                    "statistic": "ridge_alpha_median",
                    "value": float(res.alpha.median()),
                    "n": len(common),
                }
            )
            ceil_vals = tgt_ceiling.ceiling_cosine.reindex(common)
            for k in ("mAP", "top1", "top10", "chance_mAP"):
                summary.append(
                    {
                        "context": f"ridge_{src_name}_to_{tgt_name}",
                        "statistic": f"ridge_{k}",
                        "value": rs[k],
                        "n": len(common),
                    }
                )
                if k != "chance_mAP":
                    summary.append(
                        {
                            "context": f"ridge_{src_name}_to_{tgt_name}",
                            "statistic": f"tanimoto_nn_{k}",
                            "value": rs_t[k],
                            "n": len(common),
                        }
                    )
            summary.append(
                {
                    "context": f"ridge_{src_name}_to_{tgt_name}",
                    "statistic": "ridge_cosine_to_truth_median",
                    "value": float(res.cosine_to_truth.median()),
                    "n": len(common),
                }
            )
            summary.append(
                {
                    "context": f"ridge_{src_name}_to_{tgt_name}",
                    "statistic": "target_replicate_ceiling_median",
                    "value": float(ceil_vals.median()),
                    "n": int(ceil_vals.notna().sum()),
                }
            )
            res["pair"] = f"ridge_{src_name}_to_{tgt_name}"
            res.reset_index().to_csv(TABLES / f"stage_b_ridge_{src_name}_to_{tgt_name}.csv", index=False)

    # ---------- H9: dose axis, JUMP (10 uM) vs LINCS per dose ----------
    dose_rows = []
    J = ctx["JUMP_U2OS"]
    for dose, g in lincs[~lincs.Metadata_is_negcon & lincs.Metadata_ik14.notna()].groupby("Metadata_dose_uM"):
        if g.Metadata_ik14.nunique() < 100:
            continue
        ids, cons = consensus_by(g, fl, "Metadata_ik14")
        r = cc.rsa_cross_context(J["ids"], J["cons"], ids, cons)
        dose_rows.append(
            {
                "lincs_dose_uM": dose,
                "n": len(r),
                "rsa_spearman_median": float(r.rsa_spearman.median()),
                "fraction_p<0.05": float((r.p_empirical < 0.05).mean()),
                "top10": float((r.rank_a_to_b <= 10).mean()),
            }
        )
    dose = pd.DataFrame(dose_rows).sort_values("lincs_dose_uM")
    dose.to_csv(TABLES / "stage_b_dose.csv", index=False)
    print(dose.to_string(index=False))

    # ---------- H8: mechanism classes (LINCS MoA annotation), JUMP vs LINCS and JUMP vs RxRx3 ----------
    moa_rows = []
    for (a, b), r in rsa_tables.items():
        for moa, g in r.dropna(subset=["moa"]).groupby("moa"):
            if len(g) < 5:
                continue
            moa_rows.append(
                {
                    "pair": f"{a}_vs_{b}",
                    "moa": moa,
                    "n": len(g),
                    "rsa_spearman_median": float(g.rsa_spearman.median()),
                    "fraction_p<0.05": float((g.p_empirical < 0.05).mean()),
                    "median_rel_count_lincs": float(g.rel_count_lincs.median()),
                }
            )
    moa_df = pd.DataFrame(moa_rows).sort_values(["pair", "fraction_p<0.05"], ascending=[True, False])
    moa_df.to_csv(TABLES / "stage_b_moa.csv", index=False)

    per = pd.concat(per_rows, ignore_index=True)
    per.to_csv(TABLES / "stage_b_per_compound.csv", index=False)
    summ = pd.DataFrame(summary)
    summ.to_csv(TABLES / "stage_b_summary.csv", index=False)
    pd.set_option("display.width", 200)
    print(summ[~summ.statistic.str.contains("chance|top1$")].round(3).to_string(index=False))

    # ---------- figures ----------
    plt.rcParams.update({"figure.dpi": 150, "font.size": 9})
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.6))
    for ax, ((a, b), r) in zip(axes, rsa_tables.items(), strict=True):
        ax.hist(r.null_mean, bins=30, alpha=0.4, color="grey", label="mismatched null")
        ax.hist(r.rsa_spearman, bins=30, alpha=0.7, label="same compound")
        ax.set_title(f"{a} vs {b} (n={len(r)})")
        ax.set_xlabel("representational similarity (Spearman)")
        ax.legend(fontsize=7)
    axes[0].set_ylabel("compounds")
    fig.tight_layout()
    fig.savefig(FIGS / "fig8_stage_b_rsa.png")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5, 3.6))
    ax.plot(dose.lincs_dose_uM, dose["fraction_p<0.05"], "o-", label="fraction p < 0.05")
    ax.plot(dose.lincs_dose_uM, dose.top10, "s--", label="top-10 retrieval")
    ax.set_xscale("log")
    ax.set_xlabel("LINCS A549 dose (uM); JUMP U2OS at 10 uM")
    ax.set_ylabel("cross-context match")
    ax.set_title("Dose: does non-transfer at low dose reflect potency?")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(FIGS / "fig9_stage_b_dose.png")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6, 3.6))
    vals = [site_per.loc[both, "cosine"], pilot.loc[both, "cosine"]]
    ax.boxplot(
        vals,
        tick_labels=[
            "same line, other lab\n(JUMP sources, U2OS)",
            "same lab, other line\n(pilot, A549 vs U2OS)",
        ],
        showfliers=False,
    )
    for i, v in enumerate(vals, start=1):
        ax.scatter(
            np.full(len(v), i) + np.random.default_rng(SEED).uniform(-0.15, 0.15, len(v)),
            v,
            s=6,
            alpha=0.5,
        )
    ax.set_ylabel("matched cosine, same compound")
    ax.set_title(f"Site effect vs line effect on the same {len(both)} compounds")
    fig.tight_layout()
    fig.savefig(FIGS / "fig10_site_vs_line.png")
    plt.close(fig)

    d = moa_df[moa_df.pair == "JUMP_U2OS_vs_LINCS_A549"].sort_values("fraction_p<0.05")
    d = d[d.n >= 8]
    fig, ax = plt.subplots(figsize=(7, max(3, 0.25 * len(d))))
    ax.barh([f"{m} (n={n})" for m, n in zip(d.moa, d.n, strict=True)], d["fraction_p<0.05"])
    ax.axvline(0.05, color="grey", ls="--", lw=0.8)
    ax.set_xlabel("fraction of compounds matching themselves across U2OS and A549 (RSA p < 0.05)")
    ax.set_title("Which mechanisms transfer across datasets?")
    fig.tight_layout()
    fig.savefig(FIGS / "fig11_stage_b_moa.png")
    plt.close(fig)
    print("done")


def tanimoto_baseline(
    common: np.ndarray, tgt: np.ndarray, blocks: np.ndarray, key: pd.DataFrame
) -> np.ndarray:
    """Rank obtained by predicting each held-out compound's target profile as that of its nearest
    training neighbour by Tanimoto similarity of Morgan fingerprints (structure-only baseline)."""
    from rdkit import Chem, DataStructs, RDLogger
    from rdkit.Chem import rdFingerprintGenerator
    from sklearn.model_selection import GroupKFold

    RDLogger.DisableLog("rdApp.*")
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
    fps = []
    for ik in common:
        s = key.smiles.get(ik) if ik in key.index else None
        mol = Chem.MolFromSmiles(s) if isinstance(s, str) else None
        fps.append(gen.GetFingerprint(mol) if mol else None)
    rng = np.random.default_rng(SEED)
    uniq = np.unique(blocks)
    perm = {b: k for k, b in enumerate(rng.permutation(uniq))}
    groups = np.array([perm[b] for b in blocks])
    pred = np.zeros_like(tgt)
    for train, test in GroupKFold(n_splits=5).split(tgt, tgt, groups):
        train_fps = [fps[i] for i in train]
        for i in test:
            if fps[i] is None:
                pred[i] = tgt[train].mean(axis=0)
                continue
            sims = np.array(
                [DataStructs.TanimotoSimilarity(fps[i], f) if f is not None else -1 for f in train_fps]
            )
            pred[i] = tgt[train[int(np.argmax(sims))]]
    sim = cc.cosine_matrix(pred, tgt)
    diag = np.diag(sim).copy()
    off = sim.copy()
    np.fill_diagonal(off, np.nan)
    return 1 + np.nansum(off > diag[:, None], axis=1)


if __name__ == "__main__":
    main()
