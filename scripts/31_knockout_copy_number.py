"""Stage D part 1b (prereg D2): knockout transfer against copy number and gene effect from DepMap 24Q4.

usage: uv run scripts/31_knockout_copy_number.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from morphology_transfer import concordance as cc

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "depmap"
TABLES = ROOT / "results" / "tables"


def pick_columns(path: Path, genes: set[str]) -> pd.DataFrame:
    header = pd.read_csv(path, nrows=0).columns
    cols = [c for c in header if c.split(" (")[0] in genes]
    df = pd.read_csv(path, usecols=[header[0]] + cols, index_col=0)
    df.columns = [c.split(" (")[0] for c in df.columns]
    return df


def main() -> None:
    model = pd.read_csv(RAW / "Model.csv")
    ids = {}
    for name, key in (("A549", "A549"), ("U2OS", "U2OS")):
        m = model[model.StrippedCellLineName.str.upper() == key]
        ids[name] = m.ModelID.iloc[0]
    print(ids)
    guide = pd.read_csv(TABLES / "stage_d_guide_level.csv")
    genes = set(guide.gene.dropna())
    cn = pick_columns(RAW / "OmicsAbsoluteCNGene.csv", genes)
    ge = pick_columns(RAW / "CRISPRGeneEffect.csv", genes)
    rows = []
    for g in sorted(genes):
        rows.append(
            {
                "gene": g,
                "cn_A549": cn.loc[ids["A549"], g] if g in cn.columns and ids["A549"] in cn.index else np.nan,
                "cn_U2OS": cn.loc[ids["U2OS"], g] if g in cn.columns and ids["U2OS"] in cn.index else np.nan,
                "effect_A549": ge.loc[ids["A549"], g]
                if g in ge.columns and ids["A549"] in ge.index
                else np.nan,
                "effect_U2OS": ge.loc[ids["U2OS"], g]
                if g in ge.columns and ids["U2OS"] in ge.index
                else np.nan,
            }
        )
    cov = pd.DataFrame(rows).set_index("gene")
    cov["cn_min"] = cov[["cn_A549", "cn_U2OS"]].min(axis=1)
    cov["effect_mean"] = cov[["effect_A549", "effect_U2OS"]].mean(axis=1)
    cov.to_csv(TABLES / "stage_d_knockout_covariates.csv")
    g96 = (
        guide[guide.time_h == 96]
        .groupby("gene")
        .agg(
            same_guide=("cross_line_same_guide", "mean"),
            other_guide=("cross_line_other_guide", "mean"),
            expressed_both=("expressed_both", "first"),
        )
        .join(cov)
    )
    out = []
    for stat in ("same_guide", "other_guide"):
        for cov_name in ("cn_min", "effect_mean"):
            d = g96.dropna(subset=[stat, cov_name])
            r = spearmanr(d[stat], d[cov_name])
            out.append(
                {
                    "statistic": stat,
                    "covariate": cov_name,
                    "spearman": r.statistic,
                    "p": r.pvalue,
                    "n": len(d),
                }
            )
    res = pd.DataFrame(out)
    res.to_csv(TABLES / "stage_d_knockout_copy_number.csv", index=False)
    print(res.round(3).to_string(index=False))
    ess = (g96.effect_A549 < -0.5) & (g96.effect_U2OS < -0.5)
    rows = []
    for name, mask in (("essential_in_both", ess), ("not_essential_in_both", ~ess)):
        v = g96[mask].same_guide.dropna().to_numpy()
        med, lo, hi = cc.bootstrap_ci(v, None)
        rows.append(
            {
                "group": name,
                "n": int(mask.sum()),
                "same_guide_cosine_median": med,
                "ci_low": lo,
                "ci_high": hi,
            }
        )
    ess_tab = pd.DataFrame(rows)
    ess_tab.to_csv(TABLES / "stage_d_knockout_essentiality.csv", index=False)
    print(ess_tab.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
