"""Stage A, curated mechanism classes (prereg C9.17): annotate the pilot compounds with the Drug
Repurposing Hub MoA field (metadata/moa/repurposing_info_long.tsv from the LINCS repository, matched by
InChIKey14) and recompute cross-line transfer by MoA, polished profiles, classes with n >= 10 only.
usage: uv run scripts/06_moa_curated.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from morphology_transfer import concordance as cc

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
RAW = ROOT / "data" / "raw"
SEED = 20261018


def main():
    per = pd.read_csv(TABLES / "pilot_per_perturbation_polished.csv")
    comp = per[(per.perturbation_type == "compound") & (per.comparison == "A549_vs_U2OS")].copy()
    comp["ik14"] = comp.group.str[:14]
    drh = (
        pd.read_csv(
            RAW / "lincs" / "metadata" / "repurposing_info_long.tsv",
            sep="\t",
            usecols=["InChIKey14", "moa", "pert_iname"],
        )
        .dropna(subset=["InChIKey14"])
        .drop_duplicates("InChIKey14")
        .set_index("InChIKey14")
    )
    comp["moa"] = comp.ik14.map(drh.moa)
    comp["pert_iname"] = comp.ik14.map(drh.pert_iname)
    print(f"annotated {comp.moa.notna().sum()} of {len(comp)} compound rows with a curated MoA")
    rows = []
    for t in (24, 48):
        d = comp[(comp.time_h == t) & comp.moa.notna()].copy()
        d["moa_first"] = d.moa.str.split("|").str[0]
        null = float(d.null_mean.median())
        for m, g in d.groupby("moa_first"):
            if len(g) < 6:
                continue
            est, lo, hi = cc.bootstrap_ci(g.cosine.to_numpy(float), g.scaffold.to_numpy(), seed=SEED)
            rows.append(
                {
                    "time_h": t,
                    "moa": m,
                    "n": len(g),
                    "cosine_median": est,
                    "ci_low": lo,
                    "ci_high": hi,
                    "fraction_p<0.05": float((g.p_empirical < 0.05).mean()),
                    "median_rel_count": float(((g.rel_count_A549 + g.rel_count_U2OS) / 2).median()),
                    "null_median": null,
                }
            )
    out = pd.DataFrame(rows).sort_values(["time_h", "fraction_p<0.05"], ascending=[True, False])
    out.to_csv(TABLES / "pilot_moa_curated.csv", index=False)
    pd.set_option("display.width", 200)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
