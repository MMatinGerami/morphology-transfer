"""Concordance statistics for perturbation signatures measured in two contexts.

All functions take plain numpy arrays or pandas objects and are independent of file layout, so they can be
reused for Stage B (LINCS, RxRx3-core, JUMP, EU-OS) without change. Conventions:

- A "profile" is a 1-d feature vector already centred on its plate's negative controls.
- A "consensus" is the per-perturbation median over wells.
- Cosine similarity is the primary statistic; Pearson correlation is reported alongside.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

EPS = 1e-12


def cosine(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Row-wise cosine similarity between matched rows of a and b (shape n x d each)."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    num = np.einsum("ij,ij->i", a, b)
    den = np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1)
    return num / np.maximum(den, EPS)


def cosine_matrix(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """All-pairs cosine similarity, shape (n_a, n_b)."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    an = a / np.maximum(np.linalg.norm(a, axis=1, keepdims=True), EPS)
    bn = b / np.maximum(np.linalg.norm(b, axis=1, keepdims=True), EPS)
    return an @ bn.T


def pearson_rows(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Row-wise Pearson correlation between matched rows."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    a = a - a.mean(axis=1, keepdims=True)
    b = b - b.mean(axis=1, keepdims=True)
    return cosine(a, b)


def consensus(features: np.ndarray, groups: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Median profile per group. Returns (group_ids sorted, consensus matrix)."""
    df = pd.DataFrame(features)
    df["_g"] = groups
    med = df.groupby("_g").median()
    return med.index.to_numpy(), med.to_numpy()


def specific_part(cons: np.ndarray) -> np.ndarray:
    """Remove the context-wide generic response from each consensus (leave-one-out mean of the others).

    For perturbation i the generic response is the mean consensus of all other perturbations in the same
    context, so the item itself never contributes to what is subtracted from it.
    """
    cons = np.asarray(cons, dtype=float)
    n = len(cons)
    if n < 3:
        return cons.copy()
    total = cons.sum(axis=0, keepdims=True)
    return cons - (total - cons) / (n - 1)


def replicate_ceiling(
    features: np.ndarray,
    groups: np.ndarray,
    blocks: np.ndarray,
    n_splits: int = 20,
    seed: int = 20261018,
    remove_generic: bool = False,
) -> pd.DataFrame:
    """Within-context replicate ceiling per group.

    For each split, the blocks (plates) are randomly divided into two halves; each group's consensus is
    computed in each half and the two are compared. Groups present in only one half of a split are
    skipped for that split. Returns per-group median cosine and Pearson over splits, and the number of
    splits that contributed.
    """
    rng = np.random.default_rng(seed)
    features = np.asarray(features, dtype=float)
    groups = np.asarray(groups)
    blocks = np.asarray(blocks)
    uniq_blocks = np.unique(blocks)
    if len(uniq_blocks) < 2:
        raise ValueError("replicate ceiling needs at least two blocks (plates)")
    records: dict[object, list[tuple[float, float]]] = {}
    for _ in range(n_splits):
        perm = rng.permutation(uniq_blocks)
        half = set(perm[: len(perm) // 2])
        mask = np.array([b in half for b in blocks])
        g1, c1 = consensus(features[mask], groups[mask])
        g2, c2 = consensus(features[~mask], groups[~mask])
        common, i1, i2 = np.intersect1d(g1, g2, return_indices=True)
        h1, h2 = c1[i1], c2[i2]
        if remove_generic:
            h1, h2 = specific_part(h1), specific_part(h2)
        cos = cosine(h1, h2)
        pear = pearson_rows(h1, h2)
        for g, c, p in zip(common, cos, pear, strict=True):
            records.setdefault(g, []).append((c, p))
    rows = [
        (g, float(np.median([c for c, _ in v])), float(np.median([p for _, p in v])), len(v))
        for g, v in records.items()
    ]
    return pd.DataFrame(rows, columns=["group", "ceiling_cosine", "ceiling_pearson", "n_splits"]).set_index(
        "group"
    )


def cross_context(
    ids_a: np.ndarray, cons_a: np.ndarray, ids_b: np.ndarray, cons_b: np.ndarray
) -> pd.DataFrame:
    """Matched-pair concordance between two contexts, plus per-item empirical null p-values.

    The null for item i is the set of cosines between i's consensus in A and every other item's
    consensus in B (mismatched pairs). p = (1 + number of mismatched cosines >= observed) / (1 + n - 1).
    """
    common, ia, ib = np.intersect1d(ids_a, ids_b, return_indices=True)
    a = np.asarray(cons_a)[ia]
    b = np.asarray(cons_b)[ib]
    sim = cosine_matrix(a, b)
    diag = np.diag(sim)
    n = len(common)
    off = sim.copy()
    np.fill_diagonal(off, np.nan)
    p = (1 + np.nansum(off >= diag[:, None], axis=1)) / n
    # retrieval ranks in both directions (1 = best)
    rank_ab = 1 + np.nansum(off > diag[:, None], axis=1)
    rank_ba = 1 + np.nansum(off > diag[None, :], axis=0)
    return pd.DataFrame(
        {
            "cosine": diag,
            "pearson": pearson_rows(a, b),
            "null_mean": np.nanmean(off, axis=1),
            "p_empirical": p,
            "rank_a_to_b": rank_ab,
            "rank_b_to_a": rank_ba,
            "n_candidates": n,
        },
        index=pd.Index(common, name="group"),
    )


def retrieval_summary(ranks: np.ndarray, n_candidates: int) -> dict[str, float]:
    ranks = np.asarray(ranks, dtype=float)
    return {
        "mAP": float(np.mean(1.0 / ranks)),
        "top1": float(np.mean(ranks <= 1)),
        "top5": float(np.mean(ranks <= 5)),
        "top10": float(np.mean(ranks <= 10)),
        "chance_top1": 1.0 / n_candidates,
        "chance_mAP": float(np.mean(1.0 / np.arange(1, n_candidates + 1))),
    }


def spearman_brown(r_half: np.ndarray) -> np.ndarray:
    """Reliability of the full replicate set from split-half reliability: 2r / (1 + r)."""
    r = np.clip(np.asarray(r_half, dtype=float), -0.999, 1.0)
    return 2 * r / (1 + r)


def noise_corrected(
    cos: np.ndarray,
    ceil_a: np.ndarray,
    ceil_b: np.ndarray,
    floor: float = 0.05,
    brown: bool = True,
) -> np.ndarray:
    """Divide observed cross-context cosine by the geometric mean of the two replicate ceilings.

    Split-half ceilings are first raised to full-set reliability by the Spearman-Brown formula
    (brown=True), because the cross-context cosine uses all replicates while the ceiling compares halves.
    Ceilings below `floor` make the ratio meaningless; those items return NaN. Ratios are clipped to
    [-1, 1.5]; callers report the clipped fraction and the number of items dropped by the floor.
    """
    ca = np.asarray(ceil_a, dtype=float)
    cb = np.asarray(ceil_b, dtype=float)
    if brown:
        ca, cb = spearman_brown(ca), spearman_brown(cb)
    ca = np.clip(ca, 0, 1)
    cb = np.clip(cb, 0, 1)
    denom = np.sqrt(ca * cb)
    out = np.where(denom >= floor, np.asarray(cos) / np.maximum(denom, EPS), np.nan)
    return np.clip(out, -1.0, 1.5)


def activity_map(
    features: np.ndarray,
    groups: np.ndarray,
    is_negcon: np.ndarray,
    plates: np.ndarray,
    n_perm: int = 200,
    seed: int = 20261018,
) -> pd.DataFrame:
    """Phenotypic activity as replicate-retrieval mAP against negative controls (Kalinin et al. 2025 style).

    For each perturbation, every replicate well is a query; the candidates are the other replicates plus the
    negative-control wells from the same plates; AP of retrieving the replicates by cosine. The mean over
    queries is the perturbation's mAP. A permutation p-value shuffles which candidate wells are labelled
    replicates (keeping the count), n_perm times.
    """
    rng = np.random.default_rng(seed)
    features = np.asarray(features, dtype=float)
    groups = np.asarray(groups)
    is_negcon = np.asarray(is_negcon, dtype=bool)
    plates = np.asarray(plates)
    norm = features / np.maximum(np.linalg.norm(features, axis=1, keepdims=True), EPS)
    rows = []
    for g in pd.unique(groups[~is_negcon & pd.notna(groups)]):
        idx = np.where(groups == g)[0]
        if len(idx) < 2:
            continue
        neg = np.where(is_negcon & np.isin(plates, np.unique(plates[idx])))[0]
        cand = np.concatenate([idx, neg])
        labels = np.concatenate([np.ones(len(idx), bool), np.zeros(len(neg), bool)])
        sims = norm[idx] @ norm[cand].T  # queries x candidates

        def mean_ap(lab: np.ndarray) -> float:
            aps = []
            for qi in range(len(idx)):
                s = sims[qi].copy()
                lab_c = lab.copy()
                # drop the query itself (it is candidate position qi)
                s = np.delete(s, qi)
                lab_c = np.delete(lab_c, qi)
                order = np.argsort(-s, kind="stable")
                hits = lab_c[order]
                if hits.sum() == 0:
                    continue
                prec = np.cumsum(hits) / np.arange(1, len(hits) + 1)
                aps.append(prec[hits].mean())
            return float(np.mean(aps)) if aps else np.nan

        observed = mean_ap(labels)
        null = np.empty(n_perm)
        for k in range(n_perm):
            perm_lab = labels.copy()
            # keep the query positions fixed as "replicates" of themselves is not meaningful under the null,
            # so permute the labels over all candidates
            rng.shuffle(perm_lab)
            null[k] = mean_ap(perm_lab)
        p = (1 + np.sum(null >= observed)) / (n_perm + 1)
        rows.append((g, observed, float(np.nanmean(null)), p, len(idx), len(neg)))
    return pd.DataFrame(
        rows, columns=["group", "mAP", "null_mAP", "p_perm", "n_replicates", "n_negcon"]
    ).set_index("group")


def bootstrap_ci(
    values: np.ndarray,
    blocks: np.ndarray | None = None,
    stat=np.nanmedian,
    n_boot: int = 2000,
    seed: int = 20261018,
) -> tuple[float, float, float]:
    """Percentile bootstrap CI of a statistic over items, resampling blocks (e.g. scaffolds) if given."""
    rng = np.random.default_rng(seed)
    values = np.asarray(values, dtype=float)
    if blocks is None:
        blocks = np.arange(len(values))
    blocks = np.asarray(blocks)
    uniq = np.unique(blocks)
    members = {b: np.where(blocks == b)[0] for b in uniq}
    boots = np.empty(n_boot)
    for k in range(n_boot):
        pick = rng.choice(uniq, size=len(uniq), replace=True)
        idx = np.concatenate([members[b] for b in pick])
        boots[k] = stat(values[idx])
    return (
        float(stat(values)),
        float(np.nanpercentile(boots, 2.5)),
        float(np.nanpercentile(boots, 97.5)),
    )


def murcko_scaffolds(smiles: pd.Series) -> pd.Series:
    """Bemis-Murcko scaffold SMILES per molecule; molecules that fail to parse get their own block."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem.Scaffolds import MurckoScaffold

    RDLogger.DisableLog("rdApp.*")
    out = []
    for i, s in enumerate(smiles):
        mol = Chem.MolFromSmiles(s) if isinstance(s, str) else None
        if mol is None:
            out.append(f"unparsed_{i}")
            continue
        scaf = MurckoScaffold.MurckoScaffoldSmiles(mol=mol)
        out.append(scaf if scaf else f"acyclic_{i}")
    return pd.Series(out, index=smiles.index)


def rsa_cross_context(
    ids_a: np.ndarray, cons_a: np.ndarray, ids_b: np.ndarray, cons_b: np.ndarray
) -> pd.DataFrame:
    """Representational similarity across two contexts with different feature spaces.

    Each shared item is represented, within each context, by its cosine similarities to all other shared
    items (self-similarity set to 0 so matched and mismatched pairs are treated alike). The cross-context
    statistic for items (i, j) is the Spearman correlation between i's similarity vector in A and j's in B.
    Returns, per item, the matched Spearman, the mismatched-null mean, an empirical p-value and retrieval
    ranks in both directions, exactly like `cross_context`.
    """
    common, ia, ib = np.intersect1d(ids_a, ids_b, return_indices=True)
    n = len(common)
    if n < 4:
        raise ValueError("RSA needs at least four shared items")
    sa = cosine_matrix(np.asarray(cons_a)[ia], np.asarray(cons_a)[ia])
    sb = cosine_matrix(np.asarray(cons_b)[ib], np.asarray(cons_b)[ib])
    np.fill_diagonal(sa, 0.0)
    np.fill_diagonal(sb, 0.0)
    ra = pd.DataFrame(sa).rank(axis=1).to_numpy()
    rb = pd.DataFrame(sb).rank(axis=1).to_numpy()
    ra = ra - ra.mean(axis=1, keepdims=True)
    rb = rb - rb.mean(axis=1, keepdims=True)
    ra /= np.maximum(np.linalg.norm(ra, axis=1, keepdims=True), EPS)
    rb /= np.maximum(np.linalg.norm(rb, axis=1, keepdims=True), EPS)
    sim = ra @ rb.T  # Spearman between row i of A and row j of B
    diag = np.diag(sim).copy()
    off = sim.copy()
    np.fill_diagonal(off, np.nan)
    p = (1 + np.nansum(off >= diag[:, None], axis=1)) / n
    rank_ab = 1 + np.nansum(off > diag[:, None], axis=1)
    rank_ba = 1 + np.nansum(off > diag[None, :], axis=0)
    return pd.DataFrame(
        {
            "rsa_spearman": diag,
            "null_mean": np.nanmean(off, axis=1),
            "p_empirical": p,
            "rank_a_to_b": rank_ab,
            "rank_b_to_a": rank_ba,
            "n_candidates": n,
        },
        index=pd.Index(common, name="group"),
    )


def ridge_map_cv(
    ids: np.ndarray,
    source: np.ndarray,
    target: np.ndarray,
    blocks: np.ndarray,
    n_folds: int = 5,
    alphas: tuple[float, ...] = (0.1, 1.0, 10.0, 100.0, 1000.0, 10000.0, 100000.0, 1000000.0),
    seed: int = 20261018,
) -> pd.DataFrame:
    """Predict target-context consensus from source-context consensus with a ridge map.

    Folds are blocked by `blocks` (e.g. scaffolds) so no held-out compound shares a scaffold with a
    training compound. For each held-out item, the prediction is ranked by cosine against every item's
    true target consensus; rank 1 means the prediction is closest to the right compound. Returns per-item
    rank, cosine to the truth, and the chosen alpha per fold.
    """
    from sklearn.linear_model import RidgeCV
    from sklearn.model_selection import GroupKFold

    source = np.asarray(source, dtype=float)
    target = np.asarray(target, dtype=float)
    blocks = np.asarray(blocks)
    n = len(ids)
    rng = np.random.default_rng(seed)
    # shuffle block labels' fold assignment by permuting unique blocks
    uniq = np.unique(blocks)
    perm = {b: k for k, b in enumerate(rng.permutation(uniq))}
    groups = np.array([perm[b] for b in blocks])
    pred = np.empty_like(target)
    alpha_used = np.empty(n)
    for train, test in GroupKFold(n_splits=n_folds).split(source, target, groups):
        model = RidgeCV(alphas=alphas).fit(source[train], target[train])
        pred[test] = model.predict(source[test])
        alpha_used[test] = model.alpha_
    sim = cosine_matrix(pred, target)  # predictions x true consensuses
    diag = np.diag(sim).copy()
    off = sim.copy()
    np.fill_diagonal(off, np.nan)
    rank = 1 + np.nansum(off > diag[:, None], axis=1)
    return pd.DataFrame(
        {"cosine_to_truth": diag, "rank": rank, "alpha": alpha_used, "n_candidates": n},
        index=pd.Index(ids, name="group"),
    ), pred


def median_polish(grid: np.ndarray, n_iter: int = 10) -> np.ndarray:
    """Tukey median polish of a 2-d grid (rows x columns) with NaNs allowed; returns the residuals."""
    g = np.array(grid, dtype=float)
    overall = np.nanmedian(g)
    g = g - overall
    for _ in range(n_iter):
        r = np.nanmedian(g, axis=1, keepdims=True)
        r = np.where(np.isfinite(r), r, 0.0)
        g = g - r
        c = np.nanmedian(g, axis=0, keepdims=True)
        c = np.where(np.isfinite(c), c, 0.0)
        g = g - c
    return g


def local_median(grid: np.ndarray, size: int = 5) -> np.ndarray:
    """Median over a size x size neighbourhood (NaN-aware), the well itself excluded."""
    nr, nc = grid.shape
    out = np.full_like(grid, np.nan)
    h = size // 2
    for i in range(nr):
        for j in range(nc):
            block = grid[max(0, i - h) : i + h + 1, max(0, j - h) : j + h + 1].copy()
            block[min(i, h), min(j, h)] = np.nan
            out[i, j] = np.nanmedian(block) if np.isfinite(block).any() else 0.0
    return out


def polish_wells(
    df: pd.DataFrame,
    feats: list[str],
    plate_col: str = "Metadata_Plate",
    well_col: str = "Metadata_Well",
    local_size: int = 0,
    control_only: bool | None = None,
    control_col: str = "Metadata_is_negcon",
) -> pd.DataFrame:
    """Remove per-plate position effects from every feature: Tukey median polish (row and column
    effects), then optionally a local neighbourhood median (size x size, well excluded) for spatial
    artefacts that are not additive in rows and columns.

    Wells are placed on their plate grid (row letter, column number); each feature is corrected
    separately; residuals are written back.
    """
    out = df.copy()
    if control_only is None:
        import os

        control_only = os.environ.get("MT_POLISH", "all") == "control"
    if control_only:
        if control_col not in out.columns and "Metadata_control_type" in out.columns:
            out[control_col] = out["Metadata_control_type"].eq("negcon")
        return _polish_from_controls(out, feats, plate_col, well_col, control_col)
    rows = out[well_col].str.extract(r"^([A-Za-z]+)")[0]
    cols = out[well_col].str.extract(r"(\d+)$")[0].astype(int)
    row_idx = rows.map(lambda s: sum((ord(ch.upper()) - 64) * 26**k for k, ch in enumerate(reversed(s))) - 1)
    X = np.array(out[feats].to_numpy(float), copy=True)
    for idx in out.groupby(plate_col).indices.values():
        r = row_idx.to_numpy()[idx]
        c = cols.to_numpy()[idx] - 1
        nr, nc = int(r.max()) + 1, int(c.max()) + 1
        for j in range(len(feats)):
            grid = np.full((nr, nc), np.nan)
            grid[r, c] = X[idx, j]
            res = median_polish(grid)
            if local_size:
                res = res - local_median(res, local_size)
            X[idx, j] = res[r, c]
    out[feats] = X
    return out


def _polish_from_controls(out, feats, plate_col, well_col, control_col):
    """Row and column effects estimated from control (DMSO) wells only, so that no treated well
    contributes to what is subtracted from it. Rows or columns without control wells get the median of
    the estimated effects of the others (zero when none exist)."""
    rows = out[well_col].str.extract(r"^([A-Za-z]+)")[0]
    cols = out[well_col].str.extract(r"(\d+)$")[0].astype(int)
    row_idx = rows.map(
        lambda s: sum((ord(ch.upper()) - 64) * 26**k for k, ch in enumerate(reversed(s))) - 1
    ).to_numpy()
    col_idx = (cols - 1).to_numpy()
    X = np.array(out[feats].to_numpy(float), copy=True)
    ctrl = out[control_col].to_numpy(bool)
    for idx in out.groupby(plate_col).indices.values():
        c_idx = idx[ctrl[idx]]
        if len(c_idx) < 4:
            continue
        Xc = X[c_idx]
        overall = np.median(Xc, axis=0)
        Xc = Xc - overall
        r_eff = {}
        for r in np.unique(row_idx[c_idx]):
            r_eff[r] = np.median(Xc[row_idx[c_idx] == r], axis=0)
        r_fill = np.median(np.array(list(r_eff.values())), axis=0) if r_eff else np.zeros(len(feats))
        Xc2 = Xc - np.array([r_eff.get(r, r_fill) for r in row_idx[c_idx]])
        c_eff = {}
        for c in np.unique(col_idx[c_idx]):
            c_eff[c] = np.median(Xc2[col_idx[c_idx] == c], axis=0)
        c_fill = np.median(np.array(list(c_eff.values())), axis=0) if c_eff else np.zeros(len(feats))
        R = np.array([r_eff.get(r, r_fill) for r in row_idx[idx]])
        C = np.array([c_eff.get(c, c_fill) for c in col_idx[idx]])
        X[idx] = X[idx] - overall - R - C
    out[feats] = X
    return out


def match_rule(n_candidates: int, rate: float = 0.05) -> tuple[int, float]:
    """One criterion for "matching beyond chance" across the project: rank <= ceil(rate * n).
    Returns (max_rank, realised chance rate = max_rank / n)."""
    k = int(np.ceil(rate * n_candidates))
    return k, k / n_candidates


def matches(rank: np.ndarray, n_candidates: int, rate: float = 0.05) -> np.ndarray:
    k, _ = match_rule(n_candidates, rate)
    return np.asarray(rank) <= k


def count_residualise(
    df: pd.DataFrame,
    feats: list[str],
    count_col: str = "Metadata_cell_count_proxy",
    plate_col: str = "Metadata_Plate",
    negcon_col: str | None = "Metadata_is_negcon",
    min_wells: int = 10,
) -> pd.DataFrame:
    """Remove, within each plate, the part of every feature that is linear in the cell-count proxy.

    The slope is fitted on all wells of the plate; what is subtracted is slope * (count - count0), where
    count0 is the median count of the plate's negative-control wells (plate median if there are none).
    Anchoring at the control count keeps the control wells near zero and adds no plate-wide constant, so
    the residual signatures stay comparable across plates and contexts. Plates with fewer than
    `min_wells` finite counts are left unchanged."""
    out = df.copy()
    X = np.array(out[feats].to_numpy(float), copy=True)
    cnt = out[count_col].to_numpy(float)
    neg = out[negcon_col].to_numpy(bool) if negcon_col and negcon_col in out else np.zeros(len(out), bool)
    for _, idx in out.groupby(plate_col).indices.items():
        c = cnt[idx]
        ok = np.isfinite(c)
        if ok.sum() < min_wells:
            continue
        c0 = np.nanmedian(c[neg[idx] & ok]) if (neg[idx] & ok).sum() >= 3 else np.nanmedian(c[ok])
        Xd = np.c_[np.ones(ok.sum()), c[ok]]
        beta = np.linalg.lstsq(Xd, X[idx][ok], rcond=None)[0]
        X[idx[ok]] = X[idx][ok] - np.outer(c[ok] - c0, beta[1])
    out[feats] = X
    return out
