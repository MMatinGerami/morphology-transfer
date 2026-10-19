"""Layout-free estimate of the cell-line effect.

Every earlier line-change number comes from the pilot pair (A549 vs U2OS in one laboratory), whose two
lines share one plate layout, so a residual same-position signal bounds it. The harmonisation benchmark
holds a cleaner contrast that was not used: the pilot's U2OS against each JUMP laboratory (laboratory
changes, layouts differ) and the pilot's A549 against the same laboratories (laboratory and line change,
layouts differ). The two arms share compounds, laboratories, features, folds and criterion; only the line
differs, and no plate position is shared in either arm. The paired difference is the line effect free of
layout, at the cost of being measured on top of a laboratory change.

Post-hoc (prereg E5): the two marginal fractions were visible in the benchmark output before this script
was specified; the paired statistics, the ratio and the intervals were not.
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path

import numpy as np
import pandas as pd

from morphology_transfer import concordance as cc

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
TABLES = ROOT / "results" / "tables"
METHODS = ("U0_none", "S1_procrustes", "S3_contrastive")


def paired(a: pd.DataFrame, label: str, blocks: pd.Series, drop_source: str | None) -> list[dict]:
    rows = []
    if drop_source:
        a = a[a.source_b != drop_source]
    for method in METHODS:
        m = a[a.method == method]
        wide = m.pivot_table(index=["group", "source_b"], columns="pair_type", values=["match", "cosine"])
        wide = wide.dropna()
        d_match = wide[("match", "lab_x_line")] - wide[("match", "lab_pilot")]
        d_cos = wide[("cosine", "lab_x_line")] - wide[("cosine", "lab_pilot")]
        per_comp = pd.DataFrame({"d_match": d_match, "d_cos": d_cos}).groupby(level="group").mean()
        per_src = pd.DataFrame({"d_match": d_match, "d_cos": d_cos}).groupby(level="source_b").mean()
        kept = wide[("match", "lab_x_line")].mean() / wide[("match", "lab_pilot")].mean()
        blk = (
            blocks.reindex(per_comp.index).fillna(pd.Series(per_comp.index, index=per_comp.index)).to_numpy()
        )
        for stat, col in (("match", "d_match"), ("cosine", "d_cos")):
            med, lo, hi = cc.bootstrap_ci(per_comp[col].to_numpy(), blk, stat=np.mean)
            s_med, s_lo, s_hi = cc.bootstrap_ci(per_src[col].to_numpy(), None, stat=np.mean)
            rows.append(
                {
                    "subset": label,
                    "method": method,
                    "statistic": stat,
                    "lab_only": float(wide[(stat, "lab_pilot")].mean()),
                    "lab_and_line": float(wide[(stat, "lab_x_line")].mean()),
                    "paired_diff_line": med,
                    "ci_low": lo,
                    "ci_high": hi,
                    "paired_diff_over_sources": s_med,
                    "ci_low_sources": s_lo,
                    "ci_high_sources": s_hi,
                    "fraction_kept_across_line": kept if stat == "match" else float("nan"),
                    "n_compounds": per_comp.shape[0],
                    "n_sources": per_src.shape[0],
                }
            )
    return rows


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--depth-matched", action="store_true")
    args = ap.parse_args()
    tag = (
        "_polished"
        + ("_depth4" if args.depth_matched else "")
        + ("_ctrlpolish" if os.environ.get("MT_POLISH") == "control" else "")
    )
    a = pd.read_csv(TABLES / f"stage_c_harmonisation_all_pairs{tag}.csv")
    a = a[a.pair_type.isin(["lab_pilot", "lab_x_line"]) & a.method.isin(METHODS)].copy()
    a["match"] = (a.rank_a_to_b <= a.n_candidates.map(lambda n: cc.match_rule(int(n))[0])).astype(float)
    key = pd.read_csv(PROC / "stage_b" / "compounds.csv").set_index("ik14")
    rows = paired(a, "all_sources", key.scaffold, None) + paired(
        a, "without_source_9", key.scaffold, "source_9"
    )
    out = pd.DataFrame(rows)
    out.to_csv(TABLES / f"stage_c_line_effect_layout_free{tag}.csv", index=False)
    show = out[out.statistic == "match"][
        [
            "subset",
            "method",
            "lab_only",
            "lab_and_line",
            "paired_diff_line",
            "ci_low",
            "ci_high",
            "fraction_kept_across_line",
        ]
    ]
    print("line effect with no shared plate position (matching fraction, chance about 5%):")
    print(show.round(3).to_string(index=False))
    # noise-corrected cosine version from scripts/22's per-compound table: nc_lab_pilot (pilot U2OS vs JUMP)
    # against nc_site_x_line (pilot A549 vs JUMP), paired per compound; nc_line is the shared-layout pilot pair
    nc_rows = []
    for suffix, label in (("", "polished"), ("_countresid", "count_residualised")):
        f = TABLES / f"stage_c_site_line_per_compound{tag}{suffix}.csv"
        if not f.exists():
            continue
        d = pd.read_csv(f).dropna(subset=["nc_lab_pilot", "nc_site_x_line", "nc_line"])
        blk = d.scaffold.fillna(d.ik14).to_numpy()
        diff = cc.bootstrap_ci((d.nc_site_x_line - d.nc_lab_pilot).to_numpy(), blk)
        nc_rows.append(
            {
                "features": label,
                "nc_lab_only": float(d.nc_lab_pilot.median()),
                "nc_lab_and_line": float(d.nc_site_x_line.median()),
                "paired_diff_line": diff[0],
                "ci_low": diff[1],
                "ci_high": diff[2],
                "fraction_kept_across_line": float(d.nc_site_x_line.median() / d.nc_lab_pilot.median()),
                "nc_line_shared_layout": float(d.nc_line.median()),
                "n_compounds": len(d),
            }
        )
    if nc_rows:
        nc = pd.DataFrame(nc_rows)
        nc.to_csv(TABLES / f"stage_c_line_effect_layout_free_noise_corrected{tag}.csv", index=False)
        print(
            "noise-corrected cosine (ceiling-divided), layout-free arms against the shared-layout pilot pair:"
        )
        print(nc.round(3).to_string(index=False))
    # the shared-layout estimate for comparison: pilot line pair against its own within-line ceiling
    cf = pd.read_csv(TABLES / f"stage_c_harmonisation_ceiling_test_folds{tag}.csv")
    cf = cf[cf.space == "features"]
    pil = cf[cf.source.isin(["pilot_A549", "pilot_U2OS"])].groupby("source").fraction_matched.median()
    s = pd.read_csv(TABLES / f"stage_c_harmonisation_summary{tag}.csv")
    line_u0 = s[
        (s.method == "U0_none") & (s.pair_type == "line") & (s.statistic == "fraction_p<0.05")
    ].value.iloc[0]
    print(
        f"shared-layout pilot pair: {line_u0:.3f} matched against within-line ceilings "
        f"{pil.to_dict()} (kept {line_u0 / pil.mean():.2f} of the ceiling)"
    )


if __name__ == "__main__":
    main()
