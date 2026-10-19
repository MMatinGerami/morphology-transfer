"""Generate paper/tables/numbers.tex: one LaTeX macro per number quoted in the manuscript, read from the
committed result tables, so that the prose cannot drift from the results.

usage: uv run scripts/50_paper_numbers.py
"""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
T = ROOT / "results" / "tables"
OUT = ROOT / "paper" / "tables" / "numbers.tex"


def pct(x: float) -> str:
    return f"{100 * x:.0f}\\%"


def num(x: float, d: int = 2) -> str:
    return f"{x:.{d}f}"


def get(df: pd.DataFrame, **kw) -> float:
    m = df
    for k, v in kw.items():
        m = m[m[k] == v]
    if len(m) == 0:
        raise KeyError(kw)
    return float(m.value.iloc[0])


def main() -> None:
    macros: dict[str, str] = {}
    # Stage A, polished
    pa = pd.read_csv(T / "pilot_summary_polished_ctrlpolish.csv")
    for t in (24, 48):
        ctx = f"A549_vs_U2OS_{t}h"
        macros[f"pilotMatch{t}"] = pct(
            get(pa, perturbation_type="compound", context=ctx, statistic="fraction_p<0.05")
        )
        macros[f"pilotMatchCount{t}"] = pct(
            get(pa, perturbation_type="compound", context=ctx, statistic="fraction_p<0.05_count_matched")
        )
        macros[f"pilotMatchResid{t}"] = pct(
            get(pa, perturbation_type="compound", context=ctx, statistic="count_residualised_fraction_p<0.05")
        )
        macros[f"pilotCos{t}"] = num(
            get(pa, perturbation_type="compound", context=ctx, statistic="cross_line_cosine_median")
        )
        macros[f"pilotActivityRho{t}"] = num(
            get(pa, perturbation_type="compound", context=ctx, statistic="activity_spearman_mAP")
        )
        macros[f"pilotActivityPartial{t}"] = num(
            get(
                pa,
                perturbation_type="compound",
                context=ctx,
                statistic="activity_spearman_mAP_partial_on_count",
            )
        )
    macros["pilotCrisprMatch"] = pct(
        get(pa, perturbation_type="crispr", context="A549_vs_U2OS_96h", statistic="specific_fraction_p<0.05")
    )
    # raw for comparison
    pr = pd.read_csv(T / "pilot_summary.csv")
    macros["pilotMatchRaw48"] = pct(
        get(pr, perturbation_type="compound", context="A549_vs_U2OS_48h", statistic="fraction_p<0.05")
    )
    macros["pilotCrisprTopTenRaw"] = pct(
        get(
            pr,
            perturbation_type="crispr",
            context="A549_vs_U2OS_96h",
            statistic="specific_retrieval_A549_to_U2OS_top10",
        )
    )
    macros["pilotCrisprTopTen"] = pct(
        get(
            pa,
            perturbation_type="crispr",
            context="A549_vs_U2OS_96h",
            statistic="specific_retrieval_A549_to_U2OS_top10",
        )
    )
    # Stage C site vs line, polished
    sc = pd.read_csv(T / "stage_c_site_line_summary_polished_depth4_ctrlpolish.csv").drop_duplicates(
        "statistic"
    )
    g = lambda s: float(sc[sc.statistic == s].value.iloc[0])  # noqa: E731
    macros["siteCos"] = num(g("S_site_median"))
    macros["lineCos"] = num(g("S_line_median"))
    macros["bothCos"] = num(g("S_site_x_line_median"))
    macros["siteNoNine"] = num(g("S_site_median_without_source_9"))
    macros["siteDeep"] = "n/a (depth-matched)"
    macros["lineMinusSite"] = num(g("H5prime_paired_diff_line_minus_site"), 3)
    macros["lineMatch"] = pct(g("fraction_S_line_match"))
    macros["siteMatch"] = pct(g("fraction_S_site_match_mean_over_pairs"))
    macros["lineMinusSiteNoNine"] = num(g("H5prime_paired_diff_line_minus_site_without_source_9"), 3)
    macros["multProduct"] = num(g("H10_paired_diff_nc_both_minus_product"), 3)
    macros["multMin"] = num(g("H10_paired_diff_nc_both_minus_min"), 3)
    macros["broadYear"] = num(g("S_lab_pilotU2OS_vs_source_4_Broad_median"))
    macros["ncSite"] = num(g("nc_site_median"))
    macros["ncLine"] = num(g("nc_line_median"))
    macros["ncBoth"] = num(g("nc_site_x_line_median"))
    macros["ncProduct"] = num(g("H10_nc_product_site_times_line_median"))
    macros["nCompoundsSiteLine"] = str(int(sc[sc.statistic == "S_site_median"].n.iloc[0]))
    macros["nFeaturesSiteLine"] = str(int(g("n_features")))
    macros["cTwoDirect"] = pct(g("C2_direct_fraction_p<0.05"))
    macros["cTwoPilotLine"] = pct(g("C2_pilot_line_fraction_p<0.05"))
    macros["cTwoSameLineOtherLab"] = pct(g("C2_pilotA549_vs_LINCS_A549_fraction_p<0.05"))
    # EU-OS
    eu = pd.read_csv(T / "stage_c_euos_summary_polished_ctrlpolish.csv").set_index("statistic").value
    macros["euLine"] = pct(eu["E_line_fraction_p<0.05"])
    macros["euSite"] = pct(eu["E_site_fraction_p<0.05"])
    macros["euDiff"] = num(eu["H14_paired_diff_line_minus_site_all"], 3)
    # Stage B
    sb = pd.read_csv(T / "stage_b_summary.csv")
    macros["bJumpLincs"] = pct(get(sb, context="JUMP_U2OS_vs_LINCS_A549", statistic="rsa_fraction_p<0.05"))
    macros["bJumpRxrx"] = pct(get(sb, context="JUMP_U2OS_vs_RxRx3_HUVEC", statistic="rsa_fraction_p<0.05"))
    macros["bActivityLincs"] = num(
        get(sb, context="JUMP_U2OS_vs_LINCS_A549", statistic="activity_spearman_consensus_norm")
    )
    macros["bActivityRxrx"] = num(
        get(sb, context="JUMP_U2OS_vs_RxRx3_HUVEC", statistic="activity_spearman_consensus_norm")
    )
    macros["bValidation"] = pct(
        get(sb, context="RSA_validation_JUMP_source_pairs", statistic="rsa_fraction_p<0.05_median_over_pairs")
    )
    # harmonisation, polished
    hs = pd.read_csv(T / "stage_c_harmonisation_summary_polished_depth4_ctrlpolish.csv")
    fr = hs[hs.statistic == "fraction_p<0.05"]
    for m, key in (
        ("U0_none", "hNone"),
        ("U3_harmony", "hHarmony"),
        ("S1_procrustes", "hProcrustes"),
        ("S3_contrastive", "hContrastive"),
        ("U2_sphering_dmso_eps0.1_prenamed", "hSphering"),
    ):
        for pt, suf in (("lab", "Lab"), ("line", "Line"), ("lab_x_line", "Both")):
            macros[key + suf] = pct(float(fr[(fr.method == m) & (fr.pair_type == pt)].value.iloc[0]))
    cf = pd.read_csv(T / "stage_c_harmonisation_ceiling_test_folds_polished_depth4_ctrlpolish.csv")
    per_src = cf[cf.space.str.startswith("contrastive")].groupby("source").fraction_matched.median()
    macros["hCeiling"] = pct(per_src.median())
    macros["hCeilingLo"] = pct(per_src.min())
    macros["hCeilingHi"] = pct(per_src.max())
    feat = cf[cf.space.isna() | (cf.space == "features")]
    macros["hCeilingFeat"] = pct(feat.groupby("source").fraction_matched.median().median())
    h12 = pd.read_csv(T / "stage_c_harmonisation_H12_polished_depth4_ctrlpolish.csv").set_index("pair_type")
    macros["hGainLab"] = f"{100 * h12.loc['lab', 'paired_diff_matching_fraction']:.0f}"
    macros["hGainLabLo"] = f"{100 * h12.loc['lab', 'ci_low']:.0f}"
    macros["hGainLabHi"] = f"{100 * h12.loc['lab', 'ci_high']:.0f}"
    sbs = pd.read_csv(T / "stage_c_harmonisation_source_bootstrap_polished_depth4_ctrlpolish.csv").set_index(
        "method"
    )
    macros["hContrastiveSrcLo"] = pct(sbs.loc["S3_contrastive", "ci_low_over_sources"])
    macros["hContrastiveSrcHi"] = pct(sbs.loc["S3_contrastive", "ci_high_over_sources"])
    dm0 = pd.read_csv(T / "stage_c_harmonisation_dmso_control_polished_depth4_ctrlpolish.csv")
    dm = (
        dm0[dm0.shared_layout]
        .groupby("space")[["dmso_same_position_cosine", "dmso_same_position_matched"]]
        .median()
    )
    macros["hDmsoAlignCos"] = num(dm.loc["contrastive_64d", "dmso_same_position_cosine"])
    macros["hDmsoAlignMatch"] = pct(dm.loc["contrastive_64d", "dmso_same_position_matched"])
    macros["hDmsoFeatCos"] = num(dm.loc["features", "dmso_same_position_cosine"])
    macros["hDmsoFeatMatch"] = pct(dm.loc["features", "dmso_same_position_matched"])
    dmx = pd.read_csv(T / "stage_c_harmonisation_dmso_control_polished_depth4_ctrlpolish.csv")
    dmx = (
        dmx[~dmx.shared_layout]
        .groupby("space")[["dmso_same_position_cosine", "dmso_same_position_matched"]]
        .median()
    )
    macros["hDmsoXAlignMatch"] = pct(dmx.loc["contrastive_64d", "dmso_same_position_matched"])
    macros["hDmsoXFeatMatch"] = pct(dmx.loc["features", "dmso_same_position_matched"])
    macros["hDmsoXAlignCos"] = num(dmx.loc["contrastive_64d", "dmso_same_position_cosine"])
    lp = pd.read_csv(T / "stage_c_harmonisation_line_pairs_by_layout_polished_depth4_ctrlpolish.csv")
    other = lp[(lp.source_b != "pilot_U2OS") & (lp.source_b != "source_9")]
    macros["hContrastiveLineOtherLo"] = pct(other.S3_contrastive.min())
    macros["hContrastiveLineOtherHi"] = pct(other.S3_contrastive.max())
    macros["hNoneLineOtherLo"] = pct(other.U0_none.min())
    macros["hNoneLineOtherHi"] = pct(other.U0_none.max())
    lf = pd.read_csv(T / "stage_c_line_effect_layout_free_polished_depth4_ctrlpolish.csv")
    r = lf[(lf.subset == "all_sources") & (lf.method == "U0_none") & (lf.statistic == "match")].iloc[0]
    macros["lfLabOnly"] = pct(r.lab_only)
    macros["lfLabLine"] = pct(r.lab_and_line)
    macros["lfDiff"] = f"{100 * r.paired_diff_line:.0f}"
    macros["lfDiffLo"] = f"{100 * r.ci_low:.0f}"
    macros["lfDiffHi"] = f"{100 * r.ci_high:.0f}"
    macros["lfKept"] = num(r.fraction_kept_across_line)
    rc = lf[(lf.subset == "all_sources") & (lf.method == "S3_contrastive") & (lf.statistic == "match")].iloc[
        0
    ]
    macros["lfKeptAligned"] = num(rc.fraction_kept_across_line)
    cf_feat = cf[cf.space == "features"]
    pil = (
        cf_feat[cf_feat.source.isin(["pilot_A549", "pilot_U2OS"])].groupby("source").fraction_matched.median()
    )
    line_u0 = float(fr[(fr.method == "U0_none") & (fr.pair_type == "line")].value.iloc[0])
    macros["lfKeptShared"] = num(line_u0 / pil.mean())
    nc_lf = pd.read_csv(
        T / "stage_c_line_effect_layout_free_noise_corrected_polished_depth4_ctrlpolish.csv"
    ).set_index("features")
    macros["lfNcKept"] = num(nc_lf.loc["polished", "fraction_kept_across_line"])
    macros["lfNcKeptShared"] = num(nc_lf.loc["polished", "nc_line_shared_layout"])
    macros["lfNcDiff"] = num(nc_lf.loc["polished", "paired_diff_line"])
    macros["lfNcDiffLo"] = num(nc_lf.loc["polished", "ci_low"])
    macros["lfNcDiffHi"] = num(nc_lf.loc["polished", "ci_high"])
    if "count_residualised" in nc_lf.index:
        macros["lfNcKeptCount"] = num(nc_lf.loc["count_residualised", "fraction_kept_across_line"])
        macros["lfNcKeptSharedCount"] = num(nc_lf.loc["count_residualised", "nc_line_shared_layout"])
    # Stage D
    gl = pd.read_csv(T / "stage_d_guide_level_summary_ctrlpolish.csv")
    r96 = gl[(gl.time_h == 96) & (gl.subset == "all")].iloc[0]
    macros["guideSame"] = num(r96.cross_line_same_guide_median)
    macros["guideOther"] = num(r96.cross_line_other_guide_median)
    macros["guideWithin"] = num(r96.within_line_same_guide_ceiling_median)
    macros["guideDiff"] = num(r96.H16_paired_diff_same_minus_other)
    pr_ = pd.read_csv(T / "stage_d_predict_hepg2_summary.csv")
    gp = lambda p, s, st: float(  # noqa: E731
        pr_[(pr_.predictor == p) & (pr_.subset == s) & (pr_.statistic == st)].value.iloc[0]
    )  # noqa: E731
    macros["predCopy"] = pct(gp("P0_identity", "all", "fraction_p<0.05"))
    macros["predMlp"] = pct(gp("P5_mlp", "all", "fraction_p<0.05"))
    macros["predMlpStrong"] = pct(gp("P5_mlp", "strong_u2os", "fraction_p<0.05"))
    macros["predRidge"] = pct(gp("P3_ridge", "all", "fraction_p<0.05"))
    macros["predCeiling"] = pct(gp("ceiling", "all", "hepg2_split_half_fraction_p<0.05"))
    macros["predGain"] = f"{100 * gp('P5_mlp', 'minus_P0_identity', 'H17_paired_diff_matching'):.0f}"
    macros["predKnnRho"] = num(gp("P5_mlp", "knn_distance", "H18_spearman_signal_vs_error"))
    macros["predCoverage"] = pct(gp("P5_mlp", "conformal", "coverage_on_test"))
    macros["nPredCompounds"] = str(int(pr_[pr_.predictor == "P5_mlp"].n.iloc[0]))
    zs = pd.read_csv(T / "stage_d_zero_shot_line_ctrlpolish.csv")
    site = zs[zs.held_out_target != "pilot_A549"].groupby("predictor").fraction_matched.median()
    macros["zeroSiteCopy"] = pct(site["copy"])
    macros["zeroSiteOwn"] = pct(site["zero_shot_own_descriptor"])
    macros["zeroSiteInContext"] = pct(site["in_context"])
    pil = zs[zs.held_out_target == "pilot_A549"].set_index("predictor").fraction_matched
    macros["zeroCopy"] = pct(pil["pilot_copy"])
    macros["zeroShot"] = pct(pil["pilot_zero_shot_a549_descriptor"])

    # macros added after the second review (control-polish tables)
    pr2 = pd.read_csv(T / "stage_d_predict_hepg2_summary_ctrlpolish.csv")

    def gp2(pred, sub, st):
        return float(pr2[(pr2.predictor == pred) & (pr2.subset == sub) & (pr2.statistic == st)].value.iloc[0])

    macros["predCopy"] = pct(gp2("P0_identity", "all", "fraction_matched"))
    macros["predMlp"] = pct(gp2("P5_mlp", "all", "fraction_matched"))
    macros["predKnn"] = pct(gp2("P2_knn1", "all", "fraction_matched"))
    macros["predMlpStrong"] = pct(gp2("P5_mlp", "strong_u2os", "fraction_matched"))
    macros["predRidge"] = pct(gp2("P3_ridge", "all", "fraction_matched"))
    macros["predPosition"] = pct(gp2("P6_position_only", "all", "fraction_matched"))
    macros["predShuffled"] = pct(gp2("P7_mlp_shuffled_pairs", "all", "fraction_matched"))
    macros["predCeiling"] = pct(gp2("ceiling", "all", "hepg2_split_half_fraction_matched"))
    macros["predCeilingStrong"] = pct(gp2("ceiling", "strong_u2os", "hepg2_split_half_fraction_matched"))
    macros["predGain"] = f"{100 * gp2('P5_mlp', 'minus_P0_identity', 'H17_paired_diff_matching'):.0f}"
    macros["predGainRidge"] = f"{100 * gp2('P5_mlp', 'minus_P3_ridge', 'H17_paired_diff_matching'):.0f}"
    macros["predKnnRho"] = num(gp2("P5_mlp", "knn_distance", "H18_spearman_signal_vs_error"))
    macros["predCoverage"] = pct(gp2("P5_mlp", "conformal_scaffold_blocked", "coverage_on_test"))
    macros["predBound"] = num(gp2("P5_mlp", "conformal_scaffold_blocked", "lower_bound_cosine_90_median"))
    macros["predChance"] = pct(gp2("criterion", "all", "realised_chance"))
    macros["nPredCompounds"] = str(
        int(
            pr2[
                (pr2.predictor == "P5_mlp") & (pr2.subset == "all") & (pr2.statistic == "fraction_matched")
            ].n.iloc[0]
        )
    )
    pdg = pd.read_csv(T / "position_diagnostics.csv")

    def dg(variant, comp):
        return float(pdg[(pdg.variant == variant) & (pdg.comparison == comp)].cosine.iloc[0])

    macros["dmsoRaw"] = num(dg("raw", "same position, A549 vs U2OS"))
    macros["dmsoPolishAll"] = num(dg("polish_all_wells", "same position, A549 vs U2OS"))
    macros["dmsoPolishCtrl"] = num(dg("polish_control_only", "same position, A549 vs U2OS"))
    macros["jumpBetweenRaw"] = num(dg("raw", "between sources (different layouts)"))
    macros["jumpBetweenAll"] = num(dg("polish_all_wells", "between sources (different layouts)"))
    macros["jumpBetweenCtrl"] = num(dg("polish_control_only", "between sources (different layouts)"))
    zs2 = pd.read_csv(T / "stage_d_zero_shot_line_ctrlpolish.csv")
    site = zs2[zs2.held_out_target != "pilot_A549"].groupby("predictor").fraction_matched.median()
    macros["zeroSiteCopy"] = pct(site["copy"])
    macros["zeroSiteOwn"] = pct(site["zero_shot_own_descriptor"])
    macros["zeroSiteInContext"] = pct(site["in_context"])
    pil = zs2[zs2.held_out_target == "pilot_A549"].set_index("predictor").fraction_matched
    macros["zeroCopy"] = pct(pil["pilot_copy"])
    macros["zeroShot"] = pct(pil["pilot_zero_shot_a549_descriptor"])
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w") as f:
        for k, v in macros.items():
            words = {
                "0": "Zero",
                "1": "One",
                "2": "Two",
                "3": "Three",
                "4": "Four",
                "5": "Five",
                "6": "Six",
                "7": "Seven",
                "8": "Eight",
                "9": "Nine",
            }
            name = re.sub(r"[^A-Za-z]", "", "".join(words.get(ch, ch) for ch in k))
            f.write(f"\\newcommand{{\\{name}}}{{{v}}}\n")
    print(f"wrote {len(macros)} macros to {OUT}")


if __name__ == "__main__":
    main()
