"""Stage A sensitivity (prereg C9.20): instead of dropping plates with dye anomalies, drop every feature
that involves the affected channel (Mitotracker at 48 h in U2OS; WGA/AGP at 24 h in both lines) and
recompute the cross-line concordance on polished profiles with all plates.
usage: uv run scripts/05_anomaly_channel_sensitivity.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from morphology_transfer import concordance as cc

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
TABLES = ROOT / "results" / "tables"
SEED = 20261018
CHANNEL_TOKENS = {24: ["AGP"], 48: ["Mito"]}


def main():
    df = pd.read_parquet(PROC / "pilot_wells_compound.parquet")
    df = df[df.Metadata_Cell_line == "Parental"].reset_index(drop=True)
    feats_all = [c for c in df.columns if not c.startswith("Metadata_")]
    df["pid"] = df.Metadata_InChIKey.where(df.Metadata_pert_type == "trt")
    df = cc.polish_wells(df, feats_all)
    rows = []
    for t, tokens in CHANNEL_TOKENS.items():
        sub = df[df.Metadata_Time == t]
        for label, feats in (
            ("all_features", feats_all),
            (
                f"without_{'_'.join(tokens)}_features",
                [f for f in feats_all if not any(tok in f for tok in tokens)],
            ),
        ):
            a = sub[(sub.Metadata_Cell_type == "A549") & sub.pid.notna()]
            u = sub[(sub.Metadata_Cell_type == "U2OS") & sub.pid.notna()]
            r = cc.cross_context(
                *cc.consensus(a[feats].to_numpy(), a.pid.to_numpy()),
                *cc.consensus(u[feats].to_numpy(), u.pid.to_numpy()),
            )
            rows.append(
                {
                    "time_h": t,
                    "features": label,
                    "n_features": len(feats),
                    "cosine_median": float(r.cosine.median()),
                    "fraction_p<0.05": float((r.p_empirical < 0.05).mean()),
                    "top10": float((r.rank_a_to_b <= 10).mean()),
                    "n": len(r),
                }
            )
    out = pd.DataFrame(rows)
    out.to_csv(TABLES / "pilot_anomaly_channel_sensitivity.csv", index=False)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
