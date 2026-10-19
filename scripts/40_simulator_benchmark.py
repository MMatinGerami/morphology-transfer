"""Ground-truth benchmark of the project's statistics on simulated data (simulator.py).

Scenarios (each 10 seeds):
  S1 planted line transfer rho in {0, 0.3, 0.6, 0.9}: is the noise-corrected cosine unbiased, and is the
     mismatched-pair p-value calibrated at rho = 0?
  S2 shared-layout position artefact of increasing size at rho = 0.3: how much does the raw matched
     cosine inflate, how much does polishing remove, what residual remains?
  S3 cell-count component at rho = 0: how much apparent transfer does toxicity alone create, and does
     count matching remove it?
  S4 generic response: does leave-one-out generic removal restore the planted rho for the specific part?
  S5 lab effect (feature-wise scale and offset plus a feature mixing of increasing strength) with
     randomised layouts at rho = 1 (same line, two labs): what matched cosine does an untreated lab
     change leave, and does Procrustes fitted on a bridge half recover held-out compounds?

Outputs results/tables/simulator_benchmark.csv and results/figures/fig17_simulator.png.
usage: uv run scripts/40_simulator_benchmark.py [--quick]
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.linalg import orthogonal_procrustes

from morphology_transfer import concordance as cc
from morphology_transfer.simulator import SimConfig, simulate, standardise_per_plate

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
FIGS = ROOT / "results" / "figures"


def pair_stats(
    df, feats, line_a="line0", line_b="line1", lab_a="lab0", lab_b="lab0", polish=False, remove_generic=False
):
    if polish:
        df = cc.polish_wells(df, feats)
    a = df[(df.Metadata_Line == line_a) & (df.Metadata_Lab == lab_a) & ~df.Metadata_is_negcon]
    b = df[(df.Metadata_Line == line_b) & (df.Metadata_Lab == lab_b) & ~df.Metadata_is_negcon]
    ia, Xa = cc.consensus(a[feats].to_numpy(), a.Metadata_ik14.to_numpy())
    ib, Xb = cc.consensus(b[feats].to_numpy(), b.Metadata_ik14.to_numpy())
    if remove_generic:
        Xa, Xb = cc.specific_part(Xa), cc.specific_part(Xb)
    r = cc.cross_context(ia, Xa, ib, Xb)
    ca = cc.replicate_ceiling(
        a[feats].to_numpy(),
        a.Metadata_ik14.to_numpy(),
        a.Metadata_Plate.to_numpy(),
        n_splits=10,
        remove_generic=remove_generic,
    ).ceiling_cosine.reindex(r.index)
    cb = cc.replicate_ceiling(
        b[feats].to_numpy(),
        b.Metadata_ik14.to_numpy(),
        b.Metadata_Plate.to_numpy(),
        n_splits=10,
        remove_generic=remove_generic,
    ).ceiling_cosine.reindex(r.index)
    nc = cc.noise_corrected(r.cosine.to_numpy(), ca.to_numpy(), cb.to_numpy())
    return {
        "cosine": float(r.cosine.median()),
        "frac_p": float((r.p_empirical < 0.05).mean()),
        "noise_corrected": float(np.nanmedian(nc)),
        "ceiling": float(np.nanmedian(np.r_[ca, cb])),
    }, r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    seeds = range(3) if args.quick else range(10)
    base = dict(n_compounds=150, n_features=80, n_plates=4, inactive_frac=0.25, noise_sd=1.0)
    rows = []
    # S1
    for rho in (0.0, 0.3, 0.6, 0.9):
        for s in seeds:
            df, _ = simulate(SimConfig(rho_line=rho, seed=s, **base))
            feats = [c for c in df.columns if c.startswith("f")]
            st, _ = pair_stats(standardise_per_plate(df, feats), feats)
            rows.append({"scenario": "S1_line_transfer", "param": rho, "seed": s, **st})
    # S2
    for psd in (0.0, 0.5, 1.0, 2.0):
        for s in seeds:
            df, _ = simulate(SimConfig(rho_line=0.3, position_sd=psd, shared_layout=True, seed=s, **base))
            feats = [c for c in df.columns if c.startswith("f")]
            d = standardise_per_plate(df, feats)
            raw, _ = pair_stats(d, feats)
            pol, _ = pair_stats(d, feats, polish=True)
            rows.append({"scenario": "S2_position_raw", "param": psd, "seed": s, **raw})
            rows.append({"scenario": "S2_position_polished", "param": psd, "seed": s, **pol})
            df2, _ = simulate(SimConfig(rho_line=0.3, position_sd=psd, shared_layout=False, seed=s, **base))
            rnd, _ = pair_stats(standardise_per_plate(df2, feats), feats)
            rows.append({"scenario": "S2_position_randomised_layout", "param": psd, "seed": s, **rnd})
    # S3
    for ce in (0.0, 0.25, 0.5, 1.0):
        for s in seeds:
            df, truth = simulate(SimConfig(rho_line=0.0, count_sd=0.3, count_effect=ce, seed=s, **base))
            feats = [c for c in df.columns if c.startswith("f")]
            st, r = pair_stats(standardise_per_plate(df, feats), feats)
            dev = pd.Series(np.abs(truth["count"] - 1), index=truth["ids"]).reindex(r.index)
            matched = (dev < 0.1).to_numpy()
            rows.append({"scenario": "S3_count_all", "param": ce, "seed": s, **st})
            rows.append(
                {
                    "scenario": "S3_count_matched",
                    "param": ce,
                    "seed": s,
                    "cosine": float(r.cosine[matched].median()),
                    "frac_p": float((r.p_empirical[matched] < 0.05).mean()),
                    "noise_corrected": np.nan,
                    "ceiling": np.nan,
                }
            )
    # S4
    for gsd in (0.0, 1.0, 2.0):
        for s in seeds:
            df, _ = simulate(
                SimConfig(
                    rho_line=0.5,
                    generic_frac=1.0,
                    generic_sd=gsd,
                    inactive_frac=0.0,
                    seed=s,
                    **{k: v for k, v in base.items() if k != "inactive_frac"},
                )
            )
            feats = [c for c in df.columns if c.startswith("f")]
            d = standardise_per_plate(df, feats)
            raw, _ = pair_stats(d, feats)
            spec, _ = pair_stats(d, feats, remove_generic=True)
            rows.append({"scenario": "S4_generic_raw", "param": gsd, "seed": s, **raw})
            rows.append({"scenario": "S4_generic_specific", "param": gsd, "seed": s, **spec})
    # S5: same line, two labs, randomised layouts; harmonisation on held-out compounds
    for lsd in (0.0, 0.3, 0.6, 0.9):
        for s in seeds:
            df, truth = simulate(
                SimConfig(
                    rho_line=1.0,
                    lab_scale_sd=0.3,
                    lab_offset_sd=0.3,
                    lab_mixing=lsd,
                    shared_layout=False,
                    inactive_frac=0.0,
                    seed=s,
                    **{k: v for k, v in base.items() if k != "inactive_frac"},
                ),
                n_lines=1,
                n_labs=2,
            )
            feats = [c for c in df.columns if c.startswith("f")]
            d = standardise_per_plate(df, feats)
            raw, r = pair_stats(d, feats, line_a="line0", line_b="line0", lab_a="lab0", lab_b="lab1")
            rows.append({"scenario": "S5_lab_raw", "param": lsd, "seed": s, **raw})
            # Procrustes on a bridge half, scored on the other half
            a = d[(d.Metadata_Lab == "lab0") & ~d.Metadata_is_negcon]
            b = d[(d.Metadata_Lab == "lab1") & ~d.Metadata_is_negcon]
            ia, Xa = cc.consensus(a[feats].to_numpy(), a.Metadata_ik14.to_numpy())
            ib, Xb = cc.consensus(b[feats].to_numpy(), b.Metadata_ik14.to_numpy())
            rng = np.random.default_rng(s)
            bridge = rng.random(len(ia)) < 0.5
            R, _ = orthogonal_procrustes(Xb[bridge], Xa[bridge])
            rr = cc.cross_context(ia[~bridge], Xa[~bridge], ib[~bridge], Xb[~bridge] @ R)
            rows.append(
                {
                    "scenario": "S5_lab_procrustes_heldout",
                    "param": lsd,
                    "seed": s,
                    "cosine": float(rr.cosine.median()),
                    "frac_p": float((rr.p_empirical < 0.05).mean()),
                    "noise_corrected": np.nan,
                    "ceiling": np.nan,
                }
            )
    # S6: compound-position confounding (active compounds fill rows in order) with a structured artefact:
    # does the all-well polish subtract real signal where the control-only polish does not?
    base_act = {k: v for k, v in base.items() if k != "inactive_frac"}
    for psd in (0.0, 1.0):
        for s in seeds:
            df, _ = simulate(
                SimConfig(
                    rho_line=0.5,
                    position_sd=psd,
                    shared_layout=True,
                    layout_by_activity=True,
                    feature_rank=20,
                    inactive_frac=0.0,
                    seed=s,
                    **base_act,
                )
            )
            feats = [c for c in df.columns if c.startswith("f")]
            d = standardise_per_plate(df, feats)
            for name, dd in (
                ("S6_confounded_layout_raw", d),
                ("S6_confounded_layout_polish_all", cc.polish_wells(d, feats, control_only=False)),
                ("S6_confounded_layout_polish_control", cc.polish_wells(d, feats, control_only=True)),
            ):
                st, _ = pair_stats(dd, feats)
                rows.append({"scenario": name, "param": psd, "seed": s, **st})
    # S7: non-orthogonal laboratory effect (monotone warp plus mixing), low-rank features: raw vs Procrustes held-out
    for warp in (0.0, 0.5, 1.0):
        for s in seeds:
            df, truth = simulate(
                SimConfig(
                    rho_line=1.0,
                    lab_scale_sd=0.3,
                    lab_offset_sd=0.3,
                    lab_mixing=0.5,
                    lab_warp=warp,
                    feature_rank=20,
                    shared_layout=False,
                    inactive_frac=0.0,
                    seed=s,
                    **base_act,
                ),
                n_lines=1,
                n_labs=2,
            )
            feats = [c for c in df.columns if c.startswith("f")]
            d = standardise_per_plate(df, feats)
            raw, r = pair_stats(d, feats, line_a="line0", line_b="line0", lab_a="lab0", lab_b="lab1")
            rows.append({"scenario": "S7_warp_lab_raw", "param": warp, "seed": s, **raw})
            a = d[(d.Metadata_Lab == "lab0") & ~d.Metadata_is_negcon]
            b_ = d[(d.Metadata_Lab == "lab1") & ~d.Metadata_is_negcon]
            ia, Xa = cc.consensus(a[feats].to_numpy(), a.Metadata_ik14.to_numpy())
            ib, Xb = cc.consensus(b_[feats].to_numpy(), b_.Metadata_ik14.to_numpy())
            rng = np.random.default_rng(s)
            bridge = rng.random(len(ia)) < 0.5
            R, _ = orthogonal_procrustes(Xb[bridge], Xa[bridge])
            rr = cc.cross_context(ia[~bridge], Xa[~bridge], ib[~bridge], Xb[~bridge] @ R)
            rows.append(
                {
                    "scenario": "S7_warp_lab_procrustes_heldout",
                    "param": warp,
                    "seed": s,
                    "cosine": float(rr.cosine.median()),
                    "frac_p": float((rr.p_empirical < 0.05).mean()),
                    "noise_corrected": np.nan,
                    "ceiling": np.nan,
                }
            )
    res = pd.DataFrame(rows)
    res.to_csv(TABLES / "simulator_benchmark.csv", index=False)
    summ = (
        res.groupby(["scenario", "param"])
        .agg(
            cosine=("cosine", "median"),
            frac_p=("frac_p", "median"),
            noise_corrected=("noise_corrected", "median"),
            ceiling=("ceiling", "median"),
        )
        .round(3)
    )
    pd.set_option("display.width", 200)
    print(summ.to_string())
    summ.to_csv(TABLES / "simulator_benchmark_summary.csv")

    plt.rcParams.update({"figure.dpi": 150, "font.size": 9})
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.6))
    s1 = summ.loc["S1_line_transfer"]
    axes[0].plot(s1.index, s1.noise_corrected, "o-", label="noise-corrected cosine")
    axes[0].plot(s1.index, s1.cosine, "s--", label="raw cosine")
    axes[0].plot([0, 0.9], [0, 0.9], color="grey", lw=0.8)
    axes[0].set_xlabel("planted cross-line transfer (rho)")
    axes[0].set_title("S1: recovery of planted transfer")
    axes[0].legend(fontsize=7)
    for k, lab in (
        ("S2_position_raw", "shared layout, raw"),
        ("S2_position_polished", "shared layout, polished"),
        ("S2_position_randomised_layout", "randomised layout"),
    ):
        s2 = summ.loc[k]
        axes[1].plot(s2.index, s2.cosine, "o-", label=lab)
    axes[1].axhline(
        summ.loc["S1_line_transfer"].loc[0.3, "cosine"], color="grey", ls="--", lw=0.8, label="no artefact"
    )
    axes[1].set_xlabel("position artefact sd (rho = 0.3)")
    axes[1].set_title("S2: position artefact and polish")
    axes[1].legend(fontsize=7)
    for k, lab in (("S3_count_all", "all compounds"), ("S3_count_matched", "count-matched")):
        s3 = summ.loc[k]
        axes[2].plot(s3.index, s3.frac_p, "o-", label=lab)
    axes[2].axhline(0.05, color="grey", ls="--", lw=0.8)
    axes[2].set_xlabel("toxicity component size (rho = 0)")
    axes[2].set_ylabel("fraction p < 0.05")
    axes[2].set_title("S3: apparent transfer from cell count")
    axes[2].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(FIGS / "fig17_simulator.png")
    print("done")


if __name__ == "__main__":
    main()
