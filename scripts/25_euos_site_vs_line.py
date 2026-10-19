"""Stage C part 3 (prereg C8): replication of the site-versus-line result in EU-OPENSCREEN.

usage: uv run scripts/25_euos_site_vs_line.py [--quick]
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

from morphology_transfer import concordance as cc

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
TABLES = ROOT / "results" / "tables"
FIGS = ROOT / "results" / "figures"
SEED = 20261018
REP_THRESHOLD = 0.2


def feats_of(df):
    return [c for c in df.columns if not c.startswith("Metadata_")]


def consensus(df, feats):
    t = df[df.Metadata_ik14.notna() & ~df.Metadata_is_negcon]
    return cc.consensus(t[feats].to_numpy(), t.Metadata_ik14.to_numpy())


def ceiling(df, feats):
    t = df[df.Metadata_ik14.notna() & ~df.Metadata_is_negcon]
    return cc.replicate_ceiling(
        t[feats].to_numpy(), t.Metadata_ik14.to_numpy(), t.Metadata_Plate.to_numpy(), seed=SEED
    ).ceiling_cosine


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--polished", action="store_true")
    args = ap.parse_args()
    import os

    tag = ("_polished" if args.polished else "") + (
        "_ctrlpolish" if os.environ.get("MT_POLISH") == "control" else ""
    )
    n_boot = 300 if args.quick else 2000
    euos = pd.read_parquet(PROC / "stage_c" / "euos_wells.parquet")
    euos = euos.dropna(subset=feats_of(euos)).reset_index(drop=True)
    ef = feats_of(euos)
    euos[ef] = euos[ef].clip(-50, 50)
    if args.polished:
        euos = cc.polish_wells(euos, ef)
        print("position effects removed by per-plate median polish")
    key = pd.read_csv(PROC / "stage_b" / "compounds.csv").set_index("ik14")
    cmp = pd.read_csv(
        ROOT / "data" / "raw" / "euos" / "annotations" / "pd_export_04_2022_2464_compounds_standardized.csv"
    )
    cmp["ik14"] = cmp.inchikey.str[:14]
    scaf_e = cc.murcko_scaffolds(cmp.drop_duplicates("ik14").set_index("ik14").smiles)
    scaffold = pd.concat([key.scaffold, scaf_e[~scaf_e.index.isin(key.index)]])

    ctx = {s: consensus(g, ef) for s, g in euos.groupby("Metadata_Source")}
    ceil = {s: ceiling(g, ef) for s, g in euos.groupby("Metadata_Source")}
    for s in ctx:
        print(
            f"{s}: {len(ctx[s][0])} compounds, replicate ceiling median {ceil[s].median():.3f}, "
            f"reproducible (>= {REP_THRESHOLD}) {(ceil[s] >= REP_THRESHOLD).mean():.2f}"
        )

    summary = []
    per = []

    def add(name, v, blocks, stat=np.nanmedian, extra=None):
        v = np.asarray(v, float)
        if np.isfinite(v).sum() < 3:
            return
        est, lo, hi = cc.bootstrap_ci(v, np.asarray(blocks), stat=stat, n_boot=n_boot, seed=SEED)
        summary.append(
            {
                "statistic": name,
                "value": est,
                "ci_low": lo,
                "ci_high": hi,
                "n": int(np.isfinite(v).sum()),
                **(extra or {}),
            }
        )

    # position diagnostic: DMSO wells at the same position across the two FMP lines
    negU = euos[(euos.Metadata_Source == "FMP_U2OS") & euos.Metadata_is_negcon]
    negH = euos[(euos.Metadata_Source == "FMP_HepG2") & euos.Metadata_is_negcon]
    dg = cc.cross_context(
        *cc.consensus(negU[ef].to_numpy(), negU.Metadata_Well.to_numpy()),
        *cc.consensus(negH[ef].to_numpy(), negH.Metadata_Well.to_numpy()),
    )
    summary.append(
        {
            "statistic": "DMSO_same_position_cross_line_cosine_median",
            "value": float(dg.cosine.median()),
            "n": len(dg),
        }
    )
    summary.append(
        {
            "statistic": "DMSO_same_position_cross_line_fraction_p<0.05",
            "value": float((dg.p_empirical < 0.05).mean()),
            "n": len(dg),
        }
    )
    # E_line
    line = cc.cross_context(*ctx["FMP_U2OS"], *ctx["FMP_HepG2"])
    line["comparison"] = "E_line:FMP_U2OS|FMP_HepG2"
    line["ceil_a"], line["ceil_b"] = (
        ceil["FMP_U2OS"].reindex(line.index),
        ceil["FMP_HepG2"].reindex(line.index),
    )
    line["both_rep"] = (line.ceil_a >= REP_THRESHOLD) & (line.ceil_b >= REP_THRESHOLD)
    line["nc"] = cc.noise_corrected(line.cosine.to_numpy(), line.ceil_a.to_numpy(), line.ceil_b.to_numpy())
    per.append(line.reset_index())
    bl = scaffold.reindex(line.index).fillna(pd.Series(line.index, index=line.index)).to_numpy()
    add("E_line_cosine_median", line.cosine, bl)
    k_line, chance_line = cc.match_rule(int(line.n_candidates.iloc[0]))
    add("E_line_fraction_p<0.05", (line.rank_a_to_b <= k_line).astype(float), bl, np.nanmean)
    summary.append(
        {"statistic": "E_line_criterion", "value": chance_line, "n": int(line.n_candidates.iloc[0])}
    )
    add("E_line_cosine_median_both_reproducible", line.cosine[line.both_rep], bl[line.both_rep.to_numpy()])
    add(
        "E_line_fraction_p<0.05_both_reproducible",
        (line.p_empirical[line.both_rep] < 0.05).astype(float),
        bl[line.both_rep.to_numpy()],
        np.nanmean,
    )
    add(
        "E_line_noise_corrected_median_both_reproducible",
        line.nc[line.both_rep],
        bl[line.both_rep.to_numpy()],
    )
    rs = cc.retrieval_summary(line.rank_a_to_b.to_numpy(), int(line.n_candidates.iloc[0]))
    summary.append({"statistic": "E_line_top10", "value": rs["top10"], "n": len(line)})
    summary.append(
        {"statistic": "E_line_chance_top10", "value": 10 / int(line.n_candidates.iloc[0]), "n": len(line)}
    )

    # E_site: HepG2 across four sites
    hep = [s for s in ctx if s.endswith("HepG2")]
    rows = []
    for a, b in itertools.combinations(sorted(hep), 2):
        r = cc.cross_context(*ctx[a], *ctx[b])
        r["comparison"] = f"E_site:{a}|{b}"
        r["ceil_a"], r["ceil_b"] = ceil[a].reindex(r.index), ceil[b].reindex(r.index)
        rows.append(r)
        per.append(r.reset_index())
    site = pd.concat(rows)
    site_per = site.groupby("group").agg(
        cosine=("cosine", "median"),
        frac_p=("p_empirical", lambda p: (p < 0.05).mean()),
        ceil_min=("ceil_a", "min"),
        ceil_b=("ceil_b", "min"),
    )
    site_per["both_rep"] = (site_per.ceil_min >= REP_THRESHOLD) & (site_per.ceil_b >= REP_THRESHOLD)
    bs = scaffold.reindex(site_per.index).fillna(pd.Series(site_per.index, index=site_per.index)).to_numpy()
    add("E_site_cosine_median", site_per.cosine, bs)
    add("E_site_fraction_p<0.05", site_per.frac_p, bs, np.nanmean)
    add(
        "E_site_cosine_median_both_reproducible",
        site_per.cosine[site_per.both_rep],
        bs[site_per.both_rep.to_numpy()],
    )
    add(
        "E_site_fraction_p<0.05_both_reproducible",
        site_per.frac_p[site_per.both_rep],
        bs[site_per.both_rep.to_numpy()],
        np.nanmean,
    )
    # H14: paired difference on compounds in both analyses, reproducible in all relevant contexts
    both = line.index.intersection(site_per.index)
    rep_both = line.both_rep.reindex(both) & site_per.both_rep.reindex(both)
    d = line.cosine.reindex(both) - site_per.cosine.reindex(both)
    bb = scaffold.reindex(both).fillna(pd.Series(both, index=both)).to_numpy()
    add("H14_paired_diff_line_minus_site_all", d, bb)
    add("H14_paired_diff_line_minus_site_both_reproducible", d[rep_both], bb[rep_both.to_numpy()])

    # E_lab_sameline and E_lab_x_line against the JUMP Target-2 panel (named feature intersection)
    panel = pd.read_parquet(PROC / "stage_c" / "jump_target2_wells.parquet")
    jf = [f for f in feats_of(panel) if f in ef]
    print(f"{len(jf)} named features shared by EU-OS and the JUMP Target-2 panel")
    panel = panel.dropna(subset=jf).reset_index(drop=True)
    panel[jf] = panel[jf].clip(-50, 50)
    if args.polished:
        panel = cc.polish_wells(panel, jf)
    sources = {
        s: consensus(g, jf) for s, g in panel.groupby("Metadata_Source") if g.Metadata_ik14.nunique() >= 250
    }
    e_u2os = consensus(euos[euos.Metadata_Source == "FMP_U2OS"], jf)
    e_hep = consensus(euos[euos.Metadata_Source == "FMP_HepG2"], jf)
    lab_rows, lxl_rows = [], []
    for s in sorted(sources):
        r = cc.cross_context(*e_u2os, *sources[s])
        r["comparison"] = f"E_lab_sameline:FMP_U2OS|{s}"
        lab_rows.append(r)
        per.append(r.reset_index())
        r = cc.cross_context(*e_hep, *sources[s])
        r["comparison"] = f"E_lab_x_line:FMP_HepG2|{s}"
        lxl_rows.append(r)
        per.append(r.reset_index())
    lab = (
        pd.concat(lab_rows)
        .groupby("group")
        .agg(cosine=("cosine", "median"), frac_p=("p_empirical", lambda p: (p < 0.05).mean()))
    )
    lxl = (
        pd.concat(lxl_rows)
        .groupby("group")
        .agg(cosine=("cosine", "median"), frac_p=("p_empirical", lambda p: (p < 0.05).mean()))
    )
    bl2 = scaffold.reindex(lab.index).fillna(pd.Series(lab.index, index=lab.index)).to_numpy()
    add("E_lab_sameline_cosine_median", lab.cosine, bl2, extra={"n_compounds": len(lab)})
    add("E_lab_sameline_fraction_p<0.05", lab.frac_p, bl2, np.nanmean)
    add("E_lab_x_line_cosine_median", lxl.cosine, bl2)
    add("E_lab_x_line_fraction_p<0.05", lxl.frac_p, bl2, np.nanmean)
    # the same 128 compounds inside EU-OS (line effect) and inside JUMP (site effect) for a matched comparison
    shared = lab.index
    add("E_line_cosine_median_on_shared128", line.cosine.reindex(shared), bl2)
    add(
        "E_line_fraction_p<0.05_on_shared128",
        (line.p_empirical.reindex(shared) < 0.05).astype(float),
        bl2,
        np.nanmean,
    )

    summ = pd.DataFrame(summary)
    summ.to_csv(TABLES / f"stage_c_euos_summary{tag}.csv", index=False)
    pd.concat(per, ignore_index=True).to_csv(TABLES / f"stage_c_euos_all_pairs{tag}.csv", index=False)
    pd.set_option("display.width", 200)
    print(summ.round(3).to_string(index=False))

    plt.rcParams.update({"figure.dpi": 150, "font.size": 9})
    fig, ax = plt.subplots(figsize=(7, 4))
    vals = [line.cosine[line.both_rep], site_per.cosine[site_per.both_rep], lab.cosine, lxl.cosine]
    labels = [
        f"same lab, other line\n(FMP U2OS vs HepG2, n={len(vals[0])})",
        f"same line, other lab\n(HepG2, 4 sites, n={len(vals[1])})",
        f"same line, other lab\n(FMP U2OS vs JUMP, n={len(vals[2])})",
        f"other lab, other line\n(FMP HepG2 vs JUMP, n={len(vals[3])})",
    ]
    ax.boxplot(vals, tick_labels=labels, showfliers=False)
    rng = np.random.default_rng(SEED)
    for i, v in enumerate(vals, start=1):
        ax.scatter(np.full(len(v), i) + rng.uniform(-0.15, 0.15, len(v)), v, s=4, alpha=0.3)
    ax.set_ylabel("matched cosine, same compound")
    ax.set_title("EU-OPENSCREEN replication (reproducible compounds)")
    ax.tick_params(axis="x", labelsize=7)
    fig.tight_layout()
    fig.savefig(FIGS / f"fig15_euos_replication{tag}.png")
    plt.close(fig)
    print("done")


if __name__ == "__main__":
    main()
