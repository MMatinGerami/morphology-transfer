"""Stage A, exploratory biology (pre-specified in prereg amendment A3):
(a) does cross-line transfer depend on whether the compound's target is expressed in both lines?
(b) which mechanism classes transfer?
(c) for CRISPR, does transfer depend on the knocked-out gene being expressed in both lines?

Inputs: results/tables/pilot_per_perturbation.csv, JUMP-Target-1 metadata, HPA rna_celline.tsv.
Outputs: results/tables/pilot_biology_*.csv, results/figures/fig6_*.png, fig7_*.png

usage: uv run scripts/03_pilot_biology.py
"""

from __future__ import annotations

import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

from morphology_transfer import concordance as cc

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
TABLES = ROOT / "results" / "tables"
FIGS = ROOT / "results" / "figures"
SEED = 20261018
HPA_LINES = {"A549": "A-549", "U2OS": "U2OS"}
EXPR_THRESHOLD = 1.0  # nTPM

# keyword rules on annotated target gene symbols; first match wins, in this order
CLASS_RULES = [
    ("tubulin", r"^TUB[AB]"),
    ("HDAC", r"^HDAC"),
    ("proteasome", r"^PSM"),
    ("topoisomerase / DNA", r"^(TOP[12]|POL[ABDE]|PARP|ATR|ATM|CHEK|WEE1|TYMS|DHFR|RRM)"),
    ("mitotic / cell-cycle kinase", r"^(AURK|PLK|CDK|CDC25|BUB|TTK|KIF11|NEK)"),
    ("PI3K / mTOR / AKT", r"^(PIK3|MTOR|AKT|PDPK1|RPS6K)"),
    ("MAPK pathway", r"^(MAP2K|MAPK|RAF1|BRAF|ARAF|KRAS|NRAS|HRAS)"),
    (
        "receptor tyrosine kinase",
        r"^(EGFR|ERBB|KDR|FLT|PDGFR|KIT|MET|RET|FGFR|IGF1R|INSR|ALK|AXL|TEK|NTRK|CSF1R)",
    ),
    (
        "other kinase",
        r"^(SRC|ABL|LCK|LYN|HCK|FYN|YES1|JAK|SYK|BTK|ROCK|PRKC|PRKA|CAMK|GSK3|CSNK|RIPK|IKBK|CHUK|TBK|LRRK|PIM|DYRK|CLK|MAP3K|MAP4K|STK|PAK|LIMK|MARK|SGK|TGFBR|BMPR|ACVR|ITK|TXK|EPH|DDR|PTK|TNK|FER|FES|MST|LATS|ULK|MELK|NUAK|PKN|TLK|HIPK|TAOK|SIK|TNIK|MINK|MLK|ILK)",
    ),
    (
        "GPCR",
        r"^(ADRA|ADRB|DRD|HTR[1-7]|CHRM|HRH|OPR|CNR|AGTR|EDNR|ADORA|P2RY|S1PR|LPAR|PTGER|PTGFR|TBXA2R|GPR|MC[1-5]R|NPY|SSTR|TACR|OXTR|AVPR|BDKRB|CCKBR|GRM|GABBR|CXCR|CCR|HCRTR|MTNR|FFAR|NTSR|PTH1R|GLP|GCGR|CALCR|VIPR|CRHR|F2R|PTAFR|LTB4R|CYSLTR|TAAR|HCAR|CHRM|ADCYAP|GHSR|MLNR|PROKR|KISS1R|QRFPR|NMUR|TRHR|GNRHR|LHCGR|FSHR|TSHR|PRLHR|MCHR|RXFP|OPRL|GALR|NPBWR|NPFFR|NPSR|UTS2R|APLNR|GPER|SUCNR|OXGR|FPR|C3AR|C5AR|CMKLR|GPBAR|LGR)",
    ),
    (
        "ion channel",
        r"^(KCN|CACN|SCN|TRP|GABR|GRI[ANK]|CHRN|GLR|HTR3|ASIC|P2RX|RYR|ITPR|CLCN|CNG|HCN|PIEZO|ANO|BEST|ORAI|TPCN|CFTR)",
    ),
    (
        "nuclear receptor",
        r"^(NR[0-9]|ESR|AR$|PGR|RAR|RXR|PPAR|VDR|THR[AB]|GR$|MR$|ROR|LXR|FXR|HNF4)",
    ),
    ("transporter", r"^(SLC|ATP[0-9]|ABC)"),
    (
        "epigenetic (non-HDAC)",
        r"^(BRD|EZH|DNMT|KDM|KMT|EHMT|PRMT|SETD|DOT1L|CREBBP|EP300|HAT|SIRT|LSD|BAZ|SMARC)",
    ),
    ("enzyme / other", r".*"),
]


def classify_targets(target_list: str) -> str:
    if not isinstance(target_list, str):
        return "unannotated"
    genes = [g for g in target_list.split("|") if g]
    votes = []
    for g in genes:
        for name, pat in CLASS_RULES:
            if re.match(pat, g):
                votes.append(name)
                break
    if not votes:
        return "unannotated"
    # the earliest (most specific) class in CLASS_RULES order that any target matched
    order = [n for n, _ in CLASS_RULES]
    return min(votes, key=order.index)


def load_hpa() -> pd.DataFrame:
    hpa = pd.read_csv(
        RAW / "hpa" / "rna_celline.tsv", sep="\t", usecols=["Gene name", "Cell line", "nTPM"]
    )
    hpa = hpa[hpa["Cell line"].isin(HPA_LINES.values())]
    wide = hpa.pivot_table(index="Gene name", columns="Cell line", values="nTPM", aggfunc="max")
    wide.columns = [k for v in wide.columns for k, vv in HPA_LINES.items() if vv == v]
    return wide


def target_expression(target_list: str, hpa: pd.DataFrame) -> tuple[float, float, int]:
    """Max nTPM over annotated targets in each line, and the number of targets found in HPA."""
    if not isinstance(target_list, str):
        return np.nan, np.nan, 0
    genes = [g for g in target_list.split("|") if g in hpa.index]
    if not genes:
        return np.nan, np.nan, 0
    sub = hpa.loc[genes]
    return float(sub["A549"].max()), float(sub["U2OS"].max()), len(genes)


def group_compare(
    df: pd.DataFrame, group_col: str, value_col: str, blocks_col: str, label: str
) -> dict:
    a = df[df[group_col]]
    b = df[~df[group_col]]
    stat = np.nanmean if value_col.startswith("significant") else np.nanmedian
    est_a, lo_a, hi_a = cc.bootstrap_ci(
        a[value_col].to_numpy(float), a[blocks_col].to_numpy(), stat=stat, seed=SEED
    )
    est_b, lo_b, hi_b = cc.bootstrap_ci(
        b[value_col].to_numpy(float), b[blocks_col].to_numpy(), stat=stat, seed=SEED
    )
    p = mannwhitneyu(a[value_col].dropna(), b[value_col].dropna(), alternative="two-sided").pvalue
    return {
        "comparison": label,
        "value": value_col,
        "n_true": len(a),
        "n_false": len(b),
        "estimate_true": est_a,
        "ci_true": f"{lo_a:.3f} to {hi_a:.3f}",
        "estimate_false": est_b,
        "ci_false": f"{lo_b:.3f} to {hi_b:.3f}",
        "mannwhitney_p": p,
    }


def main() -> None:
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="", help="suffix of the pilot_per_perturbation table to analyse (e.g. _polished)")
    args = ap.parse_args()
    tag = args.tag
    per = pd.read_csv(TABLES / f"pilot_per_perturbation{tag}.csv")
    hpa = load_hpa()
    print(f"HPA genes: {len(hpa)}; lines: {list(hpa.columns)}")

    # ---------- compounds ----------
    meta = pd.read_csv(
        RAW / "cpg0000" / "metadata" / "JUMP-Target-1_compound_metadata.tsv", sep="\t"
    )
    # profiles and metadata differ in the InChIKey stereo layer for some compounds: match on the
    # 14-character connectivity layer
    meta["ik14"] = meta.InChIKey.str[:14]
    meta = meta[meta.pert_type == "trt"].drop_duplicates("ik14").set_index("ik14")
    comp = per[(per.perturbation_type == "compound") & (per.comparison == "A549_vs_U2OS")].copy()
    comp["ik14"] = comp.group.str[:14]
    comp["pert_iname"] = comp.ik14.map(meta.pert_iname)
    comp["target_list"] = comp.ik14.map(meta.target_list)
    print(f"compounds with target annotation: {comp.target_list.notna().sum()} of {len(comp)} rows")
    comp["mechanism_class"] = comp.target_list.map(classify_targets)
    expr = comp.target_list.map(lambda t: target_expression(t, hpa))
    comp["target_max_nTPM_A549"] = [e[0] for e in expr]
    comp["target_max_nTPM_U2OS"] = [e[1] for e in expr]
    comp["n_targets_in_hpa"] = [e[2] for e in expr]
    comp["target_expressed_both"] = (comp.target_max_nTPM_A549 >= EXPR_THRESHOLD) & (
        comp.target_max_nTPM_U2OS >= EXPR_THRESHOLD
    )
    comp["min_line_target_nTPM"] = comp[["target_max_nTPM_A549", "target_max_nTPM_U2OS"]].min(
        axis=1
    )
    comp["significant"] = (comp.p_empirical < 0.05).astype(float)
    comp["rel_count_mean"] = comp[["rel_count_A549", "rel_count_U2OS"]].mean(axis=1)
    comp.to_csv(TABLES / f"pilot_biology_compounds{tag}.csv", index=False)

    rows = []
    for t in (24, 48):
        d = comp[(comp.time_h == t) & (comp.n_targets_in_hpa > 0)]
        for val in ("cosine", "significant", "cosine_noise_corrected"):
            r = group_compare(
                d,
                "target_expressed_both",
                val,
                "scaffold",
                f"compounds {t} h: target expressed in both lines vs not",
            )
            rows.append(r)
        ok = d.min_line_target_nTPM.notna()
        rho = spearmanr(np.log1p(d.min_line_target_nTPM[ok]), d.cosine[ok])
        rows.append(
            {
                "comparison": f"compounds {t} h: spearman(log1p min-line target nTPM, cross-line cosine)",
                "value": "cosine",
                "n_true": int(ok.sum()),
                "estimate_true": rho.statistic,
                "mannwhitney_p": rho.pvalue,
            }
        )
    pd.DataFrame(rows).to_csv(TABLES / f"pilot_biology_target_expression{tag}.csv", index=False)
    print(pd.DataFrame(rows).to_string(index=False))

    # mechanism classes at 48 h (the JUMP production time point) and 24 h
    cls_rows = []
    for t in (24, 48):
        d = comp[comp.time_h == t]
        for name, g in d.groupby("mechanism_class"):
            if len(g) < 4:
                continue
            est, lo, hi = cc.bootstrap_ci(
                g.cosine.to_numpy(float), g.scaffold.to_numpy(), seed=SEED
            )
            cls_rows.append(
                {
                    "time_h": t,
                    "mechanism_class": name,
                    "n": len(g),
                    "median_cosine": est,
                    "ci_low": lo,
                    "ci_high": hi,
                    "fraction_p<0.05": g.significant.mean(),
                    "median_noise_corrected": g.cosine_noise_corrected.median(),
                    "median_rel_count": g.rel_count_mean.median(),
                    "fraction_active_both": (
                        g.active_A549.fillna(False) & g.active_U2OS.fillna(False)
                    ).mean(),
                }
            )
    cls = pd.DataFrame(cls_rows).sort_values(["time_h", "median_cosine"], ascending=[True, False])
    cls.to_csv(TABLES / f"pilot_biology_mechanism_classes{tag}.csv", index=False)
    print(cls[cls.time_h == 48].to_string(index=False))

    # ---------- CRISPR: knocked-out gene expressed in both lines? ----------
    cri = per[(per.perturbation_type == "crispr") & (per.comparison == "A549_vs_U2OS")].copy()
    cri["gene_nTPM_A549"] = cri.group.map(hpa["A549"])
    cri["gene_nTPM_U2OS"] = cri.group.map(hpa["U2OS"])
    cri["gene_expressed_both"] = (cri.gene_nTPM_A549 >= EXPR_THRESHOLD) & (
        cri.gene_nTPM_U2OS >= EXPR_THRESHOLD
    )
    cri["min_line_nTPM"] = cri[["gene_nTPM_A549", "gene_nTPM_U2OS"]].min(axis=1)
    cri["significant_specific"] = (cri.p_empirical_specific < 0.05).astype(float)
    cri["block"] = cri.group
    cri.to_csv(TABLES / f"pilot_biology_crispr{tag}.csv", index=False)
    rows = []
    for t in (96, 144):
        d = cri[(cri.time_h == t) & cri.gene_nTPM_A549.notna()]
        for val in ("cosine_specific", "significant_specific", "cosine"):
            rows.append(
                group_compare(
                    d,
                    "gene_expressed_both",
                    val,
                    "block",
                    f"CRISPR {t} h: gene expressed in both lines vs not",
                )
            )
        ok = d.min_line_nTPM.notna()
        rho = spearmanr(np.log1p(d.min_line_nTPM[ok]), d.cosine_specific[ok])
        rows.append(
            {
                "comparison": f"CRISPR {t} h: spearman(log1p min-line gene nTPM, specific cross-line cosine)",
                "value": "cosine_specific",
                "n_true": int(ok.sum()),
                "estimate_true": rho.statistic,
                "mannwhitney_p": rho.pvalue,
            }
        )
    pd.DataFrame(rows).to_csv(TABLES / f"pilot_biology_crispr_expression{tag}.csv", index=False)
    print(pd.DataFrame(rows).to_string(index=False))

    # ---------- figures ----------
    plt.rcParams.update({"figure.dpi": 150, "font.size": 9})
    d = comp[comp.time_h == 48]
    order = cls[cls.time_h == 48].mechanism_class.tolist()
    fig, ax = plt.subplots(figsize=(7, 4.5))
    data = [d[d.mechanism_class == c].cosine.dropna().to_numpy() for c in order]
    ax.boxplot(
        data,
        vert=False,
        tick_labels=[f"{c} (n={len(x)})" for c, x in zip(order, data, strict=True)],
        showfliers=False,
    )
    for i, x in enumerate(data, start=1):
        ax.scatter(
            x,
            np.full(len(x), i) + np.random.default_rng(SEED).uniform(-0.2, 0.2, len(x)),
            s=8,
            alpha=0.6,
        )
    ax.axvline(
        float(d.null_mean.median()),
        color="grey",
        ls="--",
        lw=0.8,
        label="mismatched-pair null (median)",
    )
    ax.set_xlabel("cross-line cosine, A549 vs U2OS, 48 h")
    ax.set_title("Which mechanisms transfer between cell lines?")
    ax.legend(fontsize=7, loc="lower right")
    fig.tight_layout()
    fig.savefig(FIGS / f"fig6_mechanism_classes{tag}.png")
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(9, 3.8))
    for ax, t in zip(axes, (24, 48), strict=True):
        dd = comp[(comp.time_h == t) & (comp.n_targets_in_hpa > 0)]
        ax.scatter(
            np.log1p(dd.min_line_target_nTPM),
            dd.cosine,
            c=dd.target_expressed_both.map({True: "tab:blue", False: "tab:red"}),
            s=12,
            alpha=0.7,
        )
        ax.axvline(np.log1p(EXPR_THRESHOLD), color="grey", ls="--", lw=0.8)
        ax.set_xlabel("log1p(min over lines of max target nTPM)")
        ax.set_ylabel("cross-line cosine")
        ax.set_title(f"compounds, {t} h (blue: target expressed in both)")
    fig.tight_layout()
    fig.savefig(FIGS / f"fig7_target_expression{tag}.png")
    plt.close(fig)
    print("done")


if __name__ == "__main__":
    main()
