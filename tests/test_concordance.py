import numpy as np
import pandas as pd

from morphology_transfer import concordance as cc


def test_cosine_and_pearson_basic():
    a = np.array([[1.0, 0.0], [1.0, 1.0]])
    b = np.array([[1.0, 0.0], [-1.0, -1.0]])
    assert np.allclose(cc.cosine(a, b), [1.0, -1.0])
    x = np.array([[1.0, 2.0, 3.0]])
    y = np.array([[2.0, 4.0, 6.5]])
    assert cc.pearson_rows(x, y)[0] > 0.99


def test_consensus_is_median_per_group():
    f = np.array([[0.0], [2.0], [10.0], [5.0], [7.0]])
    g = np.array(["a", "a", "a", "b", "b"])
    ids, cons = cc.consensus(f, g)
    assert list(ids) == ["a", "b"]
    assert cons[0, 0] == 2.0 and cons[1, 0] == 6.0


def test_replicate_ceiling_high_for_consistent_groups():
    rng = np.random.default_rng(0)
    n_groups, d = 10, 50
    truth = rng.normal(size=(n_groups, d))
    rows, groups, plates = [], [], []
    for p in range(4):
        for g in range(n_groups):
            rows.append(truth[g] + 0.1 * rng.normal(size=d))
            groups.append(g)
            plates.append(p)
    ceil = cc.replicate_ceiling(np.array(rows), np.array(groups), np.array(plates), n_splits=5)
    assert len(ceil) == n_groups
    assert ceil.ceiling_cosine.min() > 0.95


def test_cross_context_identity_gives_rank_one_and_small_p():
    rng = np.random.default_rng(1)
    cons = rng.normal(size=(30, 20))
    ids = np.arange(30)
    res = cc.cross_context(ids, cons, ids, cons + 0.01 * rng.normal(size=cons.shape))
    assert (res.rank_a_to_b == 1).all()
    assert (res.p_empirical <= 1 / 30 + 1e-9).all()
    summ = cc.retrieval_summary(res.rank_a_to_b.to_numpy(), 30)
    assert summ["mAP"] == 1.0 and summ["top1"] == 1.0


def test_cross_context_random_is_near_chance():
    rng = np.random.default_rng(2)
    ids = np.arange(200)
    res = cc.cross_context(ids, rng.normal(size=(200, 40)), ids, rng.normal(size=(200, 40)))
    summ = cc.retrieval_summary(res.rank_a_to_b.to_numpy(), 200)
    assert abs(summ["top1"] - 1 / 200) < 0.03
    assert abs(res.cosine.mean()) < 0.05


def test_noise_corrected_handles_floor():
    out = cc.noise_corrected(np.array([0.5, 0.5]), np.array([1.0, 0.001]), np.array([0.25, 1.0]), brown=False)
    assert np.isclose(out[0], 1.0) and np.isnan(out[1])


def test_activity_map_detects_strong_perturbation():
    rng = np.random.default_rng(3)
    d = 30
    neg = rng.normal(size=(40, d))
    strong = np.tile(np.r_[5.0, np.zeros(d - 1)], (4, 1)) + 0.1 * rng.normal(size=(4, d))
    weak = rng.normal(size=(4, d))
    feats = np.vstack([neg, strong, weak])
    groups = np.array([None] * 40 + ["strong"] * 4 + ["weak"] * 4, dtype=object)
    negcon = np.array([True] * 40 + [False] * 8)
    plates = np.array(([0] * 20 + [1] * 20) + [0, 0, 1, 1] + [0, 0, 1, 1])
    res = cc.activity_map(feats, groups, negcon, plates, n_perm=50)
    assert res.loc["strong", "mAP"] > 0.9 and res.loc["strong", "p_perm"] < 0.05
    assert res.loc["weak", "mAP"] < 0.6


def test_bootstrap_ci_contains_point():
    v = np.arange(100, dtype=float)
    est, lo, hi = cc.bootstrap_ci(v, n_boot=200)
    assert lo <= est <= hi


def test_murcko_scaffolds():
    s = pd.Series(["CCc1ccccc1", "c1ccccc1O", "CCCC", "not_a_smiles"])
    scaf = cc.murcko_scaffolds(s)
    assert scaf.iloc[0] == scaf.iloc[1] == "c1ccccc1"
    assert scaf.iloc[2].startswith("acyclic_") and scaf.iloc[3].startswith("unparsed_")


def test_rsa_recovers_matched_items_under_a_rotation():
    rng = np.random.default_rng(5)
    n, d = 60, 30
    cons_a = rng.normal(size=(n, d))
    rot, _ = np.linalg.qr(rng.normal(size=(d, d)))
    cons_b = cons_a @ rot + 0.05 * rng.normal(size=(n, d))  # different feature space, same geometry
    ids = np.arange(n)
    res = cc.rsa_cross_context(ids, cons_a, ids, cons_b)
    assert (res.rank_a_to_b == 1).mean() > 0.9
    assert abs(res.null_mean.mean()) < 0.1


def test_rsa_random_is_chance():
    rng = np.random.default_rng(6)
    ids = np.arange(80)
    res = cc.rsa_cross_context(ids, rng.normal(size=(80, 20)), ids, rng.normal(size=(80, 20)))
    assert abs((res.rank_a_to_b == 1).mean() - 1 / 80) < 0.05


def test_ridge_map_cv_learns_linear_relation():
    rng = np.random.default_rng(7)
    n, d = 120, 15
    src = rng.normal(size=(n, d))
    W = rng.normal(size=(d, 10))
    tgt = src @ W + 0.1 * rng.normal(size=(n, 10))
    blocks = np.arange(n) % 17
    res, pred = cc.ridge_map_cv(np.arange(n), src, tgt, blocks)
    assert (res["rank"] == 1).mean() > 0.8
    assert pred.shape == tgt.shape


def test_median_polish_removes_row_and_column_effects():
    rng = np.random.default_rng(8)
    row = rng.normal(size=(16, 1)) * 3
    col = rng.normal(size=(1, 24)) * 3
    signal = np.zeros((16, 24))
    signal[3, 5] = 10.0  # one strong well
    grid = row + col + signal + 0.1 * rng.normal(size=(16, 24))
    res = cc.median_polish(grid)
    assert abs(np.nanmedian(res, axis=1)).max() < 0.3
    assert abs(np.nanmedian(res, axis=0)).max() < 0.3
    assert res[3, 5] > 8.0


def test_polish_wells_runs_on_frame():
    rng = np.random.default_rng(9)
    wells = [f"{chr(65 + r)}{c + 1:02d}" for r in range(16) for c in range(24)]
    df = pd.DataFrame(
        {
            "Metadata_Plate": "P1",
            "Metadata_Well": wells,
            "f1": rng.normal(size=384),
            "f2": rng.normal(size=384),
        }
    )
    df.loc[df.Metadata_Well.str.startswith("A"), "f1"] += 5
    out = cc.polish_wells(df, ["f1", "f2"], control_only=False)  # all-well polish, independent of MT_POLISH
    assert abs(out.loc[out.Metadata_Well.str.startswith("A"), "f1"].median() - out.f1.median()) < 0.5


def test_spearman_brown_raises_split_half_reliability():
    r = cc.spearman_brown(np.array([0.5, 0.8]))
    assert np.allclose(r, [2 * 0.5 / 1.5, 2 * 0.8 / 1.8])


def test_control_only_polish_uses_controls_and_removes_row_effect():
    rng = np.random.default_rng(11)
    wells = [f"{chr(65 + r)}{c + 1:02d}" for r in range(16) for c in range(24)]
    df = pd.DataFrame(
        {
            "Metadata_Plate": "P1",
            "Metadata_Well": wells,
            "Metadata_is_negcon": [c < 4 for r in range(16) for c in range(24)],
            "f1": 0.3 * rng.normal(size=384),
        }
    )
    df.loc[df.Metadata_Well.str.startswith("A"), "f1"] += 5
    out = cc.polish_wells(df, ["f1"], control_only=True)
    # with four control wells per row the row estimate is noisy (about 0.3 / sqrt(4) * 1.25), so the test
    # allows a residual of that order rather than exact removal
    assert abs(out.loc[out.Metadata_Well.str.startswith("A"), "f1"].median() - out.f1.median()) < 0.6


def test_count_residualise_removes_linear_count_dependence_and_keeps_controls_at_zero():
    rng = np.random.default_rng(3)
    n = 200
    cnt = rng.normal(100, 20, size=n)
    neg = np.arange(n) % 5 == 0
    f1 = 0.05 * (cnt - 100) + rng.normal(scale=0.1, size=n)
    df = pd.DataFrame(
        {
            "Metadata_Plate": np.where(np.arange(n) < n // 2, "P1", "P2"),
            "Metadata_is_negcon": neg,
            "Metadata_cell_count_proxy": cnt,
            "f1": f1 + 3.0,  # a plate-wide offset must not leak into the residual as a shared constant
            "f2": rng.normal(size=n),
        }
    )
    out = cc.count_residualise(df, ["f1", "f2"])
    for plate in ("P1", "P2"):
        m = (out.Metadata_Plate == plate).to_numpy()
        assert abs(np.corrcoef(out.loc[m, "f1"], cnt[m])[0, 1]) < 0.1
        # controls stay where they were (their median count is the anchor), up to noise
        assert abs(out.loc[m & neg, "f1"].median() - df.loc[m & neg, "f1"].median()) < 0.3
    assert np.allclose(out.f2.std(), df.f2.std(), rtol=0.1)
