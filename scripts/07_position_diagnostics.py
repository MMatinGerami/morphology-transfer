"""Position diagnostics that the second review asked to see produced by code (prereg E1):

(a) Pilot DMSO wells at the same position across lines and across plate halves within a line, under four
    treatments: raw, all-well median polish, control-only polish, all-well polish plus local 5x5 median.
(b) Pilot compounds: a position-structured null. For compound i in A549, the mismatched cosines in U2OS
    are split into compounds in the same row or column as i and compounds elsewhere; if layout artefacts
    drive matching, near-position mismatches exceed far-position mismatches.
(c) JUMP calibration of what polishing does: within a deep source (fixed layout) the split-half cosine
    before and after polish, against cross-source pairs (different layouts) before and after polish.
Outputs results/tables/position_diagnostics.csv
usage: uv run scripts/07_position_diagnostics.py
"""

from __future__ import annotations

import itertools
from pathlib import Path

import numpy as np
import pandas as pd

from morphology_transfer import concordance as cc

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
TABLES = ROOT / "results" / "tables"
SEED = 20261018
DEEP = ("source_3", "source_4", "source_5", "source_6")


def dmso_pair(df, feats, line_a, line_b):
    a = df[(df.Metadata_Cell_type == line_a) & df.Metadata_is_negcon]
    b = df[(df.Metadata_Cell_type == line_b) & df.Metadata_is_negcon]
    r = cc.cross_context(
        *cc.consensus(a[feats].to_numpy(), a.Metadata_Well.to_numpy()),
        *cc.consensus(b[feats].to_numpy(), b.Metadata_Well.to_numpy()),
    )
    return float(r.cosine.median()), float((r.p_empirical < 0.05).mean())


def dmso_within(df, feats, line):
    a = df[(df.Metadata_Cell_type == line) & df.Metadata_is_negcon]
    plates = sorted(a.Metadata_Plate.unique())
    h = a.Metadata_Plate.isin(plates[: len(plates) // 2])
    r = cc.cross_context(
        *cc.consensus(a[h][feats].to_numpy(), a[h].Metadata_Well.to_numpy()),
        *cc.consensus(a[~h][feats].to_numpy(), a[~h].Metadata_Well.to_numpy()),
    )
    return float(r.cosine.median()), float((r.p_empirical < 0.05).mean())


def compound_pair(df, feats):
    a = df[(df.Metadata_Cell_type == "A549") & df.pid.notna()]
    u = df[(df.Metadata_Cell_type == "U2OS") & df.pid.notna()]
    ia, Xa = cc.consensus(a[feats].to_numpy(), a.pid.to_numpy())
    iu, Xu = cc.consensus(u[feats].to_numpy(), u.pid.to_numpy())
    common, i1, i2 = np.intersect1d(ia, iu, return_indices=True)
    S = cc.cosine_matrix(Xa[i1], Xu[i2])
    well = a.drop_duplicates("pid").set_index("pid").Metadata_Well.reindex(common)
    row = well.str[0].to_numpy()
    col = well.str[1:].astype(int).to_numpy()
    near = (row[:, None] == row[None, :]) | (col[:, None] == col[None, :])
    np.fill_diagonal(near, False)
    far = ~near
    np.fill_diagonal(far, False)
    diag = np.diag(S)
    near_mean = np.array([S[i, near[i]].mean() for i in range(len(common))])
    far_mean = np.array([S[i, far[i]].mean() for i in range(len(common))])
    p_far = np.array([(1 + (S[i, far[i]] >= diag[i]).sum()) / (far[i].sum() + 1) for i in range(len(common))])
    p_near = np.array(
        [(1 + (S[i, near[i]] >= diag[i]).sum()) / (near[i].sum() + 1) for i in range(len(common))]
    )
    return {
        "matched_cosine": float(np.median(diag)),
        "near_mismatch_cosine": float(np.median(near_mean)),
        "far_mismatch_cosine": float(np.median(far_mean)),
        "frac_p<0.05_vs_far": float((p_far < 0.05).mean()),
        "frac_p<0.05_vs_near": float((p_near < 0.05).mean()),
        "n": len(common),
    }


def main():
    rows = []
    pilot = pd.read_parquet(PROC / "pilot_wells_compound.parquet")
    pilot = pilot[(pilot.Metadata_Cell_line == "Parental") & (pilot.Metadata_Time == 48)].reset_index(
        drop=True
    )
    feats = [c for c in pilot.columns if not c.startswith("Metadata_")]
    pilot["Metadata_is_negcon"] = pilot.Metadata_control_type.eq("negcon")
    pilot["pid"] = pilot.Metadata_InChIKey.where(pilot.Metadata_pert_type == "trt")
    variants = {
        "raw": pilot,
        "polish_all_wells": cc.polish_wells(pilot, feats, control_only=False),
        "polish_control_only": cc.polish_wells(pilot, feats, control_only=True),
        "polish_all_plus_local5": cc.polish_wells(pilot, feats, control_only=False, local_size=5),
    }
    for name, d in variants.items():
        c, f = dmso_pair(d, feats, "A549", "U2OS")
        rows.append(
            {
                "part": "a_pilot_dmso",
                "variant": name,
                "comparison": "same position, A549 vs U2OS",
                "cosine": c,
                "frac_p<0.05": f,
                "n": 64,
            }
        )
        for line in ("A549", "U2OS"):
            c, f = dmso_within(d, feats, line)
            rows.append(
                {
                    "part": "a_pilot_dmso",
                    "variant": name,
                    "comparison": f"same position, {line} plate halves",
                    "cosine": c,
                    "frac_p<0.05": f,
                    "n": 64,
                }
            )
        st = compound_pair(d, feats)
        rows.append(
            {"part": "b_pilot_compounds_structured_null", "variant": name, "comparison": "A549 vs U2OS", **st}
        )
        print(name, "done")

    # (c) JUMP deep sources: within-source split-half (fixed layout) vs cross-source (different layouts)
    panel = pd.read_parquet(PROC / "stage_c" / "jump_target2_wells.parquet")
    pf = [f for f in feats if f in panel.columns]
    panel = panel[panel.Metadata_Source.isin(DEEP)].dropna(subset=pf).reset_index(drop=True)
    panel[pf] = panel[pf].clip(-50, 50)
    jvar = {
        "raw": panel,
        "polish_all_wells": cc.polish_wells(panel, pf, control_only=False),
        "polish_control_only": cc.polish_wells(panel, pf, control_only=True),
    }
    rng = np.random.default_rng(SEED)
    for name, d in jvar.items():
        within, between = [], []
        cons = {}
        for src in DEEP:
            g = d[(d.Metadata_Source == src) & d.Metadata_ik14.notna() & ~d.Metadata_is_negcon]
            plates = np.unique(g.Metadata_Plate)
            half = set(rng.permutation(plates)[: len(plates) // 2])
            m = g.Metadata_Plate.isin(half).to_numpy()
            r = cc.cross_context(
                *cc.consensus(g[m][pf].to_numpy(), g[m].Metadata_ik14.to_numpy()),
                *cc.consensus(g[~m][pf].to_numpy(), g[~m].Metadata_ik14.to_numpy()),
            )
            within.append((float(r.cosine.median()), float((r.p_empirical < 0.05).mean())))
            cons[src] = cc.consensus(g[pf].to_numpy(), g.Metadata_ik14.to_numpy())
        for a, b in itertools.combinations(DEEP, 2):
            r = cc.cross_context(*cons[a], *cons[b])
            between.append((float(r.cosine.median()), float((r.p_empirical < 0.05).mean())))
        rows.append(
            {
                "part": "c_jump_deep_sources",
                "variant": name,
                "comparison": "within source, plate halves (shared layout)",
                "cosine": float(np.median([w[0] for w in within])),
                "frac_p<0.05": float(np.median([w[1] for w in within])),
                "n": 302,
            }
        )
        rows.append(
            {
                "part": "c_jump_deep_sources",
                "variant": name,
                "comparison": "between sources (different layouts)",
                "cosine": float(np.median([w[0] for w in between])),
                "frac_p<0.05": float(np.median([w[1] for w in between])),
                "n": 302,
            }
        )
        print("jump", name, "done")
    out = pd.DataFrame(rows)
    out.to_csv(TABLES / "position_diagnostics.csv", index=False)
    pd.set_option("display.width", 220)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
