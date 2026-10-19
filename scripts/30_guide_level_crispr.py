"""Stage D part 1 (prereg D1): guide-level analysis of knockout transfer in the JUMP pilot.

usage: uv run scripts/30_guide_level_crispr.py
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


def main() -> None:
    df = pd.read_parquet(PROC / "pilot_wells_crispr.parquet")
    feats = [c for c in df.columns if not c.startswith("Metadata_")]
    df = df[df.Metadata_pert_type.isin(["trt", "control"])].reset_index(drop=True)
    df = cc.polish_wells(df, feats)
    import os

    tag = "_ctrlpolish" if os.environ.get("MT_POLISH") == "control" else ""
    hpa = pd.read_csv(
        ROOT / "data" / "raw" / "hpa" / "rna_celline.tsv",
        sep="\t",
        usecols=["Gene name", "Cell line", "nTPM"],
    )
    hpa = hpa[hpa["Cell line"].isin(["A-549", "U2OS"])].pivot_table(
        index="Gene name", columns="Cell line", values="nTPM", aggfunc="max"
    )
    expressed_both = set(hpa.index[(hpa["A-549"] >= 1) & (hpa["U2OS"] >= 1)])
    guide_gene = (
        df[df.Metadata_pert_type == "trt"]
        .drop_duplicates("Metadata_broad_sample")
        .set_index("Metadata_broad_sample")
        .Metadata_gene
    )

    rows = []
    summary = []
    for t in (96, 144):
        cons = {}
        for line in ("A549", "U2OS"):
            sub = df[
                (df.Metadata_Cell_type == line) & (df.Metadata_Time == t) & (df.Metadata_pert_type == "trt")
            ]
            ids, X = cc.consensus(sub[feats].to_numpy(), sub.Metadata_broad_sample.to_numpy())
            cons[line] = (ids, cc.specific_part(X))
        # within-line same-guide split-half ceiling (plate halves), specific part
        ceil = {}
        for line in ("A549", "U2OS"):
            sub = df[
                (df.Metadata_Cell_type == line) & (df.Metadata_Time == t) & (df.Metadata_pert_type == "trt")
            ]
            ceil[line] = cc.replicate_ceiling(
                sub[feats].to_numpy(),
                sub.Metadata_broad_sample.to_numpy(),
                sub.Metadata_Plate.to_numpy(),
                seed=SEED,
                remove_generic=True,
            ).ceiling_cosine
        ia, Xa = cons["A549"]
        iu, Xu = cons["U2OS"]
        common = np.intersect1d(ia, iu)
        Xa = Xa[np.searchsorted(ia, common)]
        Xu = Xu[np.searchsorted(iu, common)]
        genes = guide_gene.reindex(common).to_numpy()
        wells_a = (
            df[(df.Metadata_Cell_type == "A549") & (df.Metadata_Time == t)]
            .drop_duplicates("Metadata_broad_sample")
            .set_index("Metadata_broad_sample")
            .Metadata_Well.reindex(common)
        )
        row_a, col_a = wells_a.str[0].to_numpy(), wells_a.str[1:].astype(int).to_numpy()
        near = (row_a[:, None] == row_a[None, :]) | (col_a[:, None] == col_a[None, :])
        np.fill_diagonal(near, False)
        S_cross = cc.cosine_matrix(Xa, Xu)
        S_a = cc.cosine_matrix(Xa, Xa)
        S_u = cc.cosine_matrix(Xu, Xu)
        same_gene = genes[:, None] == genes[None, :]
        np.fill_diagonal(same_gene, False)
        for i, g in enumerate(common):
            j = np.where(same_gene[i])[0]
            other = j[0] if len(j) else None
            null_cross = np.delete(S_cross[i], np.r_[i, j] if len(j) else i)
            rows.append(
                {
                    "time_h": t,
                    "guide": g,
                    "gene": genes[i],
                    "expressed_both": genes[i] in expressed_both,
                    "cross_line_same_guide": S_cross[i, i],
                    "near_position_mismatch_cosine": float(S_cross[i, near[i] & ~same_gene[i]].mean())
                    if (near[i] & ~same_gene[i]).any()
                    else np.nan,
                    "far_position_mismatch_cosine": float(
                        S_cross[i, ~near[i] & ~same_gene[i] & (np.arange(len(common)) != i)].mean()
                    ),
                    "cross_line_other_guide": S_cross[i, other] if other is not None else np.nan,
                    "within_A549_same_guide_ceiling": float(ceil["A549"].get(g, np.nan)),
                    "within_U2OS_same_guide_ceiling": float(ceil["U2OS"].get(g, np.nan)),
                    "within_A549_other_guide": S_a[i, other] if other is not None else np.nan,
                    "within_U2OS_other_guide": S_u[i, other] if other is not None else np.nan,
                    "null_cross_mean": float(null_cross.mean()),
                    "p_same_guide": float((1 + (null_cross >= S_cross[i, i]).sum()) / (len(null_cross) + 1)),
                    "p_other_guide": float(
                        (1 + (null_cross >= S_cross[i, other]).sum()) / (len(null_cross) + 1)
                    )
                    if other is not None
                    else np.nan,
                }
            )
    res = pd.DataFrame(rows)
    res.to_csv(TABLES / f"stage_d_guide_level{tag}.csv", index=False)
    for t in (96, 144):
        for label, mask in (
            ("all", res.time_h == t),
            ("expressed_both", (res.time_h == t) & res.expressed_both),
        ):
            d = res[mask].dropna(subset=["cross_line_other_guide"])
            diff = d.cross_line_same_guide - d.cross_line_other_guide
            est, lo, hi = cc.bootstrap_ci(diff.to_numpy(), d.gene.to_numpy(), seed=SEED)
            summary.append(
                {
                    "time_h": t,
                    "subset": label,
                    "n_guides": len(d),
                    "near_position_mismatch_cosine_median": float(d.near_position_mismatch_cosine.median()),
                    "far_position_mismatch_cosine_median": float(d.far_position_mismatch_cosine.median()),
                    "within_line_same_guide_ceiling_median": float(
                        pd.concat(
                            [d.within_A549_same_guide_ceiling, d.within_U2OS_same_guide_ceiling]
                        ).median()
                    ),
                    "within_line_other_guide_cosine_median": float(
                        pd.concat([d.within_A549_other_guide, d.within_U2OS_other_guide]).median()
                    ),
                    "cross_line_same_guide_median": float(d.cross_line_same_guide.median()),
                    "cross_line_other_guide_median": float(d.cross_line_other_guide.median()),
                    "H16_paired_diff_same_minus_other": est,
                    "ci_low": lo,
                    "ci_high": hi,
                    "fraction_p<0.05_same_guide": float((d.p_same_guide < 0.05).mean()),
                    "fraction_p<0.05_other_guide": float((d.p_other_guide < 0.05).mean()),
                }
            )
    summ = pd.DataFrame(summary)
    summ.to_csv(TABLES / f"stage_d_guide_level_summary{tag}.csv", index=False)
    pd.set_option("display.width", 220)
    print(summ.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
