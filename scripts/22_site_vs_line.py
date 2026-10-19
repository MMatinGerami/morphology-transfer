"""Stage C part 1 (prereg C1 and C2): site effect versus line effect on the same compounds and the same
named features, plus the first direct named-feature comparison between JUMP (U2OS) and LINCS (A549).

Contexts: JUMP-Target-2 per source (U2OS, 48 h, 11 laboratories), the pilot (Broad 2020; A549 and U2OS,
48 h, parental lines), LINCS (A549, 48 h, dose closest to 10 uM). All profiles robust-standardised per
plate on DMSO wells; features = named intersection.

Outputs: results/tables/stage_c_site_line_*.csv, results/figures/fig12_*.png, fig13_*.png
usage: uv run scripts/22_site_vs_line.py [--quick]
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
MIN_COMPOUNDS_PER_SOURCE = 250


def feats_of(df):
    return [c for c in df.columns if not c.startswith("Metadata_")]


def consensus(df, feats, key="Metadata_ik14"):
    t = df[df[key].notna() & ~df.Metadata_is_negcon]
    return cc.consensus(t[feats].to_numpy(), t[key].to_numpy())


def ceiling(df, feats, key="Metadata_ik14"):
    t = df[df[key].notna() & ~df.Metadata_is_negcon]
    return cc.replicate_ceiling(
        t[feats].to_numpy(), t[key].to_numpy(), t.Metadata_Plate.to_numpy(), seed=SEED
    ).ceiling_cosine


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--polished", action="store_true")
    ap.add_argument(
        "--count-residualised",
        action="store_true",
        help="regress every feature on the cell-count proxy within plate before any statistic",
    )
    ap.add_argument(
        "--depth-matched",
        action="store_true",
        help="subsample every JUMP source to 4 plates (the pilot's depth)",
    )
    args = ap.parse_args()
    import os

    tag = (
        ("_polished" if args.polished else "")
        + ("_depth4" if args.depth_matched else "")
        + ("_ctrlpolish" if os.environ.get("MT_POLISH") == "control" else "")
        + ("_countresid" if args.count_residualised else "")
    )
    n_boot = 300 if args.quick else 2000
    TABLES.mkdir(parents=True, exist_ok=True)
    FIGS.mkdir(parents=True, exist_ok=True)

    panel = pd.read_parquet(PROC / "stage_c" / "jump_target2_wells.parquet")
    feats = feats_of(panel)
    pilot = pd.read_parquet(PROC / "pilot_wells_compound.parquet")
    pilot = pilot[(pilot.Metadata_Cell_line == "Parental") & (pilot.Metadata_Time == 48)].copy()
    pilot["Metadata_ik14"] = pilot.Metadata_InChIKey.str[:14].where(pilot.Metadata_pert_type == "trt")
    pilot["Metadata_is_negcon"] = pilot.Metadata_control_type.eq("negcon")
    feats = [f for f in feats if f in pilot.columns and pilot[f].notna().all()]
    print(f"{len(feats)} named features shared by the Target-2 panel and the pilot")
    panel = panel.dropna(subset=feats).reset_index(drop=True)
    pilot = pilot.reset_index(drop=True)
    if args.polished:
        panel = cc.polish_wells(panel, feats)
        pilot = cc.polish_wells(pilot, feats)
        print("position effects removed by per-plate median polish")
    if args.count_residualised:
        assert "Metadata_cell_count_proxy" in panel, (
            "rebuild the panel with scripts/21 to get the count proxy"
        )
        panel = cc.count_residualise(panel, feats)
        pilot = cc.count_residualise(pilot, feats)
        print("every feature residualised on the cell-count proxy within plate")
    key = pd.read_csv(PROC / "stage_b" / "compounds.csv").set_index("ik14")
    scaf = key.scaffold

    # ---------- consensuses ----------
    if args.depth_matched:
        rng_d = np.random.default_rng(SEED)
        keep = []
        for _src, g in panel.groupby("Metadata_Source"):
            plates = np.unique(g.Metadata_Plate)
            keep.extend(rng_d.permutation(plates)[:4])
        panel = panel[panel.Metadata_Plate.isin(keep)].reset_index(drop=True)
        print(f"depth-matched: {panel.Metadata_Plate.nunique()} plates kept")
    sources = {}
    src_ceil = {}
    for src, g in panel.groupby("Metadata_Source"):
        if g.Metadata_ik14.nunique() < MIN_COMPOUNDS_PER_SOURCE:
            continue
        sources[src] = consensus(g, feats)
        src_ceil[src] = ceiling(g, feats) if g.Metadata_Plate.nunique() >= 2 else None
    pil = {}
    pil_ceil = {}
    for line, g in pilot.groupby("Metadata_Cell_type"):
        pil[line] = consensus(g, feats)
        pil_ceil[line] = ceiling(g, feats)
    print(f"JUMP sources used: {sorted(sources)}; pilot lines: {sorted(pil)}")

    def paired(ctx_a, ctx_b, label):
        r = cc.cross_context(*ctx_a, *ctx_b)
        r["comparison"] = label
        return r

    per = []
    # S_site: all source pairs
    site_rows = [
        paired(sources[a], sources[b], f"site:{a}|{b}") for a, b in itertools.combinations(sorted(sources), 2)
    ]
    site = pd.concat(site_rows)
    per.append(site.reset_index())
    s_site = site.groupby("group").cosine.median()
    k_site, chance_site = cc.match_rule(int(site.n_candidates.iloc[0]))
    s_site_p = site.groupby("group").rank_a_to_b.apply(lambda r: (r <= k_site).mean())
    # S_line
    line = paired(pil["A549"], pil["U2OS"], "line:pilot A549|U2OS")
    per.append(line.reset_index())
    # S_lab_pilot: pilot U2OS vs each source U2OS
    lab_rows = [paired(pil["U2OS"], sources[s], f"lab:pilotU2OS|{s}") for s in sorted(sources)]
    lab = pd.concat(lab_rows)
    per.append(lab.reset_index())
    s_lab = lab.groupby("group").cosine.median()
    s_lab_broad = (
        lab[lab.comparison == "lab:pilotU2OS|source_4"].cosine
        if (lab.comparison == "lab:pilotU2OS|source_4").any()
        else None
    )
    # S_site_x_line: pilot A549 vs each source U2OS
    sxl_rows = [paired(pil["A549"], sources[s], f"site_x_line:pilotA549|{s}") for s in sorted(sources)]
    sxl = pd.concat(sxl_rows)
    per.append(sxl.reset_index())
    s_sxl = sxl.groupby("group").cosine.median()

    # noise-corrected versions
    src_ceil_med = pd.concat([c for c in src_ceil.values() if c is not None], axis=1).median(axis=1)
    nc_site = cc.noise_corrected(
        s_site.to_numpy(),
        src_ceil_med.reindex(s_site.index).to_numpy(),
        src_ceil_med.reindex(s_site.index).to_numpy(),
    )
    nc_line = cc.noise_corrected(
        line.cosine.to_numpy(),
        pil_ceil["A549"].reindex(line.index).to_numpy(),
        pil_ceil["U2OS"].reindex(line.index).to_numpy(),
    )
    nc_sxl = cc.noise_corrected(
        s_sxl.to_numpy(),
        pil_ceil["A549"].reindex(s_sxl.index).to_numpy(),
        src_ceil_med.reindex(s_sxl.index).to_numpy(),
    )
    nc_lab = cc.noise_corrected(
        s_lab.to_numpy(),
        pil_ceil["U2OS"].reindex(s_lab.index).to_numpy(),
        src_ceil_med.reindex(s_lab.index).to_numpy(),
    )

    common = s_site.index.intersection(line.index).intersection(s_lab.index).intersection(s_sxl.index)
    tab = pd.DataFrame(
        {
            "S_site": s_site.reindex(common),
            "S_site_frac_p": s_site_p.reindex(common),
            "S_line": line.cosine.reindex(common),
            "S_line_p": line.p_empirical.reindex(common),
            "S_lab_pilot": s_lab.reindex(common),
            "S_site_x_line": s_sxl.reindex(common),
            "nc_site": pd.Series(nc_site, index=s_site.index).reindex(common),
            "nc_line": pd.Series(nc_line, index=line.index).reindex(common),
            "nc_lab_pilot": pd.Series(nc_lab, index=s_lab.index).reindex(common),
            "nc_site_x_line": pd.Series(nc_sxl, index=s_sxl.index).reindex(common),
            "ceiling_jump_within_source": src_ceil_med.reindex(common),
            "ceiling_pilot_A549": pil_ceil["A549"].reindex(common),
            "ceiling_pilot_U2OS": pil_ceil["U2OS"].reindex(common),
            "scaffold": scaf.reindex(common),
            "pert_iname": pilot.drop_duplicates("Metadata_ik14")
            .set_index("Metadata_ik14")
            .Metadata_pert_iname.reindex(common),
        }
    )
    tab.index.name = "ik14"
    tab.to_csv(TABLES / f"stage_c_site_line_per_compound{tag}.csv")
    blocks = tab.scaffold.fillna(pd.Series(tab.index, index=tab.index)).to_numpy()

    summary = []

    def add(name, v, stat=np.nanmedian, extra=None):
        est, lo, hi = cc.bootstrap_ci(np.asarray(v, float), blocks, stat=stat, n_boot=n_boot, seed=SEED)
        summary.append(
            {
                "statistic": name,
                "value": est,
                "ci_low": lo,
                "ci_high": hi,
                "n": int(np.isfinite(np.asarray(v, float)).sum()),
                **(extra or {}),
            }
        )

    for col in [
        "S_site",
        "S_line",
        "S_lab_pilot",
        "S_site_x_line",
        "nc_site",
        "nc_line",
        "nc_lab_pilot",
        "nc_site_x_line",
        "ceiling_jump_within_source",
        "ceiling_pilot_A549",
        "ceiling_pilot_U2OS",
    ]:
        add(f"{col}_median", tab[col])
    add("H5prime_paired_diff_line_minus_site", tab.S_line - tab.S_site)
    # C9.5: sensitivity without source_9 and a bootstrap over sources
    site_no9 = (
        site[~site.comparison.str.contains("source_9")].groupby("group").cosine.median().reindex(common)
    )
    add("S_site_median_without_source_9", site_no9)
    add("H5prime_paired_diff_line_minus_site_without_source_9", tab.S_line - site_no9)
    deep = [s for s in sources if panel[panel.Metadata_Source == s].Metadata_Plate.nunique() >= 20]
    site_deep = site[
        site.comparison.str.replace("site:", "").str.split("|").map(lambda p: p[0] in deep and p[1] in deep)
    ]
    if len(site_deep):
        sd = site_deep.groupby("group").cosine.median().reindex(common)
        add("S_site_median_sources_with_20plus_plates", sd, extra={"sources": ",".join(deep)})
        add("H5prime_paired_diff_line_minus_site_deep_sources", tab.S_line - sd)
    rng_s = np.random.default_rng(SEED)
    src_list = sorted(sources)
    boots = []
    for _ in range(n_boot):
        pick = rng_s.choice(src_list, size=len(src_list), replace=True)
        pairs = [f"site:{a}|{b}" if a < b else f"site:{b}|{a}" for a in pick for b in pick if a != b]
        sub = site[site.comparison.isin(set(pairs))]
        if len(sub) == 0:
            continue
        boots.append(float(sub.groupby("group").cosine.median().reindex(common).median()))
    summary.append(
        {
            "statistic": "S_site_median_bootstrap_over_sources_ci",
            "value": float(np.median(boots)),
            "ci_low": float(np.percentile(boots, 2.5)),
            "ci_high": float(np.percentile(boots, 97.5)),
            "n": len(src_list),
        }
    )
    add("H10_paired_diff_site_x_line_minus_site", tab.S_site_x_line - tab.S_site)
    add("H10_paired_diff_site_x_line_minus_line", tab.S_site_x_line - tab.S_line)
    add("H10_nc_product_site_times_line_median", tab.nc_site * tab.nc_line)
    k_line, chance_line = cc.match_rule(int(line.n_candidates.iloc[0]))
    add(
        "fraction_S_line_match",
        (line.rank_a_to_b.reindex(common) <= k_line).astype(float),
        np.nanmean,
        extra={"criterion": f"rank<={k_line} of {int(line.n_candidates.iloc[0])}", "chance": chance_line},
    )
    add(
        "fraction_S_site_match_mean_over_pairs",
        tab.S_site_frac_p,
        np.nanmean,
        extra={"criterion": f"rank<={k_site} of {int(site.n_candidates.iloc[0])}", "chance": chance_site},
    )
    # multiplicativity: paired difference on a common compound set with consistent denominators
    both_nc = tab[["nc_site", "nc_line", "nc_site_x_line"]].dropna()
    diff_mult = both_nc.nc_site_x_line - both_nc.nc_site * both_nc.nc_line
    bb = blocks[np.isin(tab.index, both_nc.index)]
    est, lo, hi = cc.bootstrap_ci(diff_mult.to_numpy(), bb, n_boot=n_boot, seed=SEED)
    summary.append(
        {
            "statistic": "H10_paired_diff_nc_both_minus_product",
            "value": est,
            "ci_low": lo,
            "ci_high": hi,
            "n": len(diff_mult),
        }
    )
    diff_min = both_nc.nc_site_x_line - np.minimum(both_nc.nc_site, both_nc.nc_line)
    est, lo, hi = cc.bootstrap_ci(diff_min.to_numpy(), bb, n_boot=n_boot, seed=SEED)
    summary.append(
        {
            "statistic": "H10_paired_diff_nc_both_minus_min",
            "value": est,
            "ci_low": lo,
            "ci_high": hi,
            "n": len(diff_min),
        }
    )
    summary.append(
        {
            "statistic": "noise_corrected_dropped_by_floor",
            "value": int(len(tab) - len(both_nc)),
            "n": len(tab),
        }
    )
    if s_lab_broad is not None:
        summary.append(
            {
                "statistic": "S_lab_pilotU2OS_vs_source_4_Broad_median",
                "value": float(s_lab_broad.median()),
                "n": len(s_lab_broad),
            }
        )
    summary.append({"statistic": "n_sources", "value": len(sources), "n": len(tab)})
    summary.append({"statistic": "n_features", "value": len(feats), "n": len(tab)})
    # per-source table
    per_src = []
    for s in sorted(sources):
        lab_s = lab[lab.comparison == f"lab:pilotU2OS|{s}"]
        x = sxl[sxl.comparison == f"site_x_line:pilotA549|{s}"]
        ss = site[
            (site.comparison.str.contains(f"|{s}", regex=False))
            | (site.comparison.str.contains(f":{s}|", regex=False))
        ]
        per_src.append(
            {
                "source": s,
                "n_plates": int(panel[panel.Metadata_Source == s].Metadata_Plate.nunique()),
                "within_source_ceiling": float(src_ceil[s].median()) if src_ceil[s] is not None else np.nan,
                "site_vs_other_sources_cosine": float(ss.cosine.median()),
                "lab_pilotU2OS_cosine": float(lab_s.cosine.median()),
                "lab_frac_p": float((lab_s.p_empirical < 0.05).mean()),
                "site_x_line_cosine": float(x.cosine.median()),
                "site_x_line_frac_p": float((x.p_empirical < 0.05).mean()),
            }
        )
    per_src = pd.DataFrame(per_src)
    per_src.to_csv(TABLES / f"stage_c_site_line_per_source{tag}.csv", index=False)
    print(per_src.round(3).to_string(index=False))

    # ---------- C2: direct named-feature comparison JUMP-Target-2 vs LINCS ----------
    lincs = pd.read_parquet(PROC / "stage_b" / "lincs_wells.parquet")
    lincs = lincs[
        ~lincs.Metadata_is_negcon & lincs.Metadata_ik14.notna() & lincs.Metadata_dose_uM.notna()
    ].copy()
    lincs["_gap"] = (np.log(lincs.Metadata_dose_uM) - np.log(10)).abs()
    lincs = lincs[lincs._gap == lincs.groupby("Metadata_ik14")._gap.transform("min")]
    lf = [f for f in feats if f in lincs.columns]
    print(f"C2: {len(lf)} named features shared by JUMP-Target-2 and LINCS")
    jump_all = consensus(panel, lf)
    lincs_ids, lincs_cons = cc.consensus(lincs[lf].to_numpy(), lincs.Metadata_ik14.to_numpy())
    lincs_ceil = cc.replicate_ceiling(
        lincs[lf].to_numpy(),
        lincs.Metadata_ik14.to_numpy(),
        lincs.Metadata_Plate.to_numpy(),
        seed=SEED,
    ).ceiling_cosine
    c2 = cc.cross_context(*jump_all, lincs_ids, lincs_cons)
    c2["comparison"] = "C2:JUMP_T2_allsources_U2OS|LINCS_A549_direct"
    c2["ceiling_lincs"] = lincs_ceil.reindex(c2.index)
    c2["ceiling_jump"] = src_ceil_med.reindex(c2.index)
    rsa = cc.rsa_cross_context(*jump_all, lincs_ids, lincs_cons)
    c2["rsa_spearman"] = rsa.rsa_spearman.reindex(c2.index)
    c2["rsa_p"] = rsa.p_empirical.reindex(c2.index)
    # same compounds in the pilot, same features
    pil_lf = cc.cross_context(
        *consensus(pilot[pilot.Metadata_Cell_type == "A549"], lf),
        *consensus(pilot[pilot.Metadata_Cell_type == "U2OS"], lf),
    )
    c2["pilot_line_cosine_same_features"] = pil_lf.cosine.reindex(c2.index)
    c2["pilot_line_p"] = pil_lf.p_empirical.reindex(c2.index)
    # pilot A549 vs LINCS A549: same line, different laboratory and year, named features
    pa = cc.cross_context(*consensus(pilot[pilot.Metadata_Cell_type == "A549"], lf), lincs_ids, lincs_cons)
    c2["pilotA549_vs_LINCS_A549_cosine"] = pa.cosine.reindex(c2.index)
    c2["pilotA549_vs_LINCS_A549_p"] = pa.p_empirical.reindex(c2.index)
    c2["pert_iname"] = tab.pert_iname.reindex(c2.index)
    c2 = c2[c2.pilot_line_cosine_same_features.notna()]  # C9.18: the same compounds in all three comparisons
    c2.to_csv(TABLES / f"stage_c_C2_jump_vs_lincs_direct{tag}.csv")
    for name, col in (
        ("C2_direct_cosine_median", "cosine"),
        ("C2_direct_fraction_p<0.05", "p_empirical"),
        ("C2_rsa_fraction_p<0.05", "rsa_p"),
        ("C2_pilot_line_cosine_same_features_median", "pilot_line_cosine_same_features"),
        ("C2_pilot_line_fraction_p<0.05", "pilot_line_p"),
        ("C2_pilotA549_vs_LINCS_A549_cosine_median", "pilotA549_vs_LINCS_A549_cosine"),
        ("C2_pilotA549_vs_LINCS_A549_fraction_p<0.05", "pilotA549_vs_LINCS_A549_p"),
    ):
        v = (c2[col] < 0.05).astype(float) if "fraction" in name else c2[col]
        summary.append(
            {
                "statistic": name,
                "value": float(v.mean() if "fraction" in name else v.median()),
                "n": int(c2[col].notna().sum()),
            }
        )
    rs = cc.retrieval_summary(c2.rank_a_to_b.to_numpy(), int(c2.n_candidates.iloc[0]))
    summary.append({"statistic": "C2_direct_retrieval_top10", "value": rs["top10"], "n": len(c2)})
    summary.append(
        {
            "statistic": "C2_direct_retrieval_chance_top10",
            "value": 10 / int(c2.n_candidates.iloc[0]),
            "n": len(c2),
        }
    )

    summ = pd.DataFrame(summary)
    summ.to_csv(TABLES / f"stage_c_site_line_summary{tag}.csv", index=False)
    pd.set_option("display.width", 200)
    print(summ.round(3).to_string(index=False))
    pd.concat(per, ignore_index=True).to_csv(TABLES / "stage_c_site_line_all_pairs.csv", index=False)

    # ---------- figures ----------
    plt.rcParams.update({"figure.dpi": 150, "font.size": 9})
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    cols = ["S_site", "S_line", "S_lab_pilot", "S_site_x_line"]
    labels = [
        "same line,\nother lab (JUMP sources)",
        "same lab,\nother line (pilot)",
        "same line, other lab\nand year (pilot vs JUMP)",
        "other lab, other line,\nother year",
    ]
    ax = axes[0]
    ax.boxplot([tab[c].dropna() for c in cols], tick_labels=labels, showfliers=False)
    rng = np.random.default_rng(SEED)
    for i, c in enumerate(cols, start=1):
        v = tab[c].dropna()
        ax.scatter(np.full(len(v), i) + rng.uniform(-0.15, 0.15, len(v)), v, s=5, alpha=0.4)
    ax.set_ylabel("matched cosine, same compound")
    ax.set_title(f"Same {len(tab)} compounds, same {len(feats)} named features")
    ax.tick_params(axis="x", labelsize=7)
    ax = axes[1]
    ncs = ["nc_site", "nc_line", "nc_lab_pilot", "nc_site_x_line"]
    ax.boxplot([tab[c].dropna() for c in ncs], tick_labels=labels, showfliers=False)
    ax.axhline(1, color="k", ls="--", lw=0.8)
    ax.set_ylabel("cosine / replicate ceiling")
    ax.set_title("Noise-corrected")
    ax.tick_params(axis="x", labelsize=7)
    fig.tight_layout()
    fig.savefig(FIGS / f"fig12_site_line_apples_to_apples{tag}.png")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5, 4))
    ax.scatter(c2.pilot_line_cosine_same_features, c2.cosine, s=14, alpha=0.7)
    ax.set_xlabel("pilot: A549 vs U2OS, same lab (cosine)")
    ax.set_ylabel("JUMP U2OS (11 labs) vs LINCS A549 (cosine)")
    ax.set_title(f"Same {len(c2)} compounds, {len(lf)} named features")
    ax.axhline(0, color="grey", lw=0.6)
    ax.axvline(0, color="grey", lw=0.6)
    fig.tight_layout()
    fig.savefig(FIGS / f"fig13_C2_jump_vs_lincs_direct{tag}.png")
    plt.close(fig)
    print("done")


if __name__ == "__main__":
    main()
