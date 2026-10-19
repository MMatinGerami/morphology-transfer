import numpy as np
import pandas as pd

from morphology_transfer import concordance as cc
from morphology_transfer.simulator import SimConfig, simulate, standardise_per_plate


def _consensus_pair(df, feats, line_a="line0", line_b="line1", lab="lab0"):
    a = df[(df.Metadata_Line == line_a) & (df.Metadata_Lab == lab) & ~df.Metadata_is_negcon]
    b = df[(df.Metadata_Line == line_b) & (df.Metadata_Lab == lab) & ~df.Metadata_is_negcon]
    return cc.cross_context(
        *cc.consensus(a[feats].to_numpy(), a.Metadata_ik14.to_numpy()),
        *cc.consensus(b[feats].to_numpy(), b.Metadata_ik14.to_numpy()),
    )


def test_simulator_shapes_and_truth():
    df, truth = simulate(SimConfig(n_compounds=50, n_features=20, n_plates=2))
    feats = [c for c in df.columns if c.startswith("f")]
    assert len(feats) == 20
    assert df.Metadata_Plate.nunique() == 4
    assert truth["S"][0].shape == (50, 20)


def test_planted_line_transfer_is_recovered_after_noise_correction():
    cfg = SimConfig(n_compounds=150, n_features=80, n_plates=4, rho_line=0.6, inactive_frac=0.0, noise_sd=1.0)
    df, truth = simulate(cfg)
    feats = [c for c in df.columns if c.startswith("f")]
    df = standardise_per_plate(df, feats)
    r = _consensus_pair(df, feats)
    a = df[(df.Metadata_Line == "line0") & ~df.Metadata_is_negcon]
    b = df[(df.Metadata_Line == "line1") & ~df.Metadata_is_negcon]
    ca = cc.replicate_ceiling(
        a[feats].to_numpy(), a.Metadata_ik14.to_numpy(), a.Metadata_Plate.to_numpy(), n_splits=10
    ).ceiling_cosine
    cb = cc.replicate_ceiling(
        b[feats].to_numpy(), b.Metadata_ik14.to_numpy(), b.Metadata_Plate.to_numpy(), n_splits=10
    ).ceiling_cosine
    nc = cc.noise_corrected(
        r.cosine.to_numpy(), ca.reindex(r.index).to_numpy(), cb.reindex(r.index).to_numpy()
    )
    assert abs(np.nanmedian(nc) - cfg.rho_line) < 0.12
    assert r.cosine.median() < cfg.rho_line  # raw is attenuated by noise


def test_mismatched_null_is_calibrated_when_nothing_transfers():
    df, _ = simulate(SimConfig(n_compounds=150, n_features=60, n_plates=3, rho_line=0.0, inactive_frac=0.0))
    feats = [c for c in df.columns if c.startswith("f")]
    r = _consensus_pair(standardise_per_plate(df, feats), feats)
    assert abs((r.p_empirical < 0.05).mean() - 0.05) < 0.04


def test_shared_layout_position_artefact_inflates_and_polish_reduces():
    cfg = SimConfig(
        n_compounds=150,
        n_features=60,
        n_plates=4,
        rho_line=0.0,
        inactive_frac=0.0,
        position_sd=1.5,
        shared_layout=True,
        position_structured_frac=1.0,
    )
    df, _ = simulate(cfg)
    feats = [c for c in df.columns if c.startswith("f")]
    df = standardise_per_plate(df, feats)
    raw = _consensus_pair(df, feats)
    pol = _consensus_pair(cc.polish_wells(df, feats, control_only=False), feats)
    assert raw.cosine.median() > 0.15  # nothing transfers, yet shared positions create matched cosine
    assert pol.cosine.median() < 0.1  # a row-and-column artefact is removed by median polish
    cfg2 = SimConfig(
        n_compounds=150,
        n_features=60,
        n_plates=4,
        rho_line=0.0,
        inactive_frac=0.0,
        position_sd=1.5,
        shared_layout=True,
        position_structured_frac=0.0,
    )
    df2, _ = simulate(cfg2)
    pol2 = _consensus_pair(cc.polish_wells(standardise_per_plate(df2, feats), feats), feats)
    assert pol2.cosine.median() > 0.15  # a per-well artefact is not removed by median polish


def test_randomised_layout_has_no_position_inflation():
    cfg = SimConfig(
        n_compounds=150,
        n_features=60,
        n_plates=4,
        rho_line=0.0,
        inactive_frac=0.0,
        position_sd=1.5,
        shared_layout=False,
    )
    df, _ = simulate(cfg)
    feats = [c for c in df.columns if c.startswith("f")]
    r = _consensus_pair(standardise_per_plate(df, feats), feats)
    # DMSO wells sit at fixed positions, so a shared offset can raise every cosine alike; identity
    # (matching beyond the mismatched null) must stay at chance when layouts are randomised
    assert (r.p_empirical < 0.05).mean() < 0.10


def test_cell_count_component_creates_transfer_that_count_matching_removes():
    cfg = SimConfig(
        n_compounds=200,
        n_features=60,
        n_plates=3,
        rho_line=0.0,
        inactive_frac=0.0,
        count_sd=0.3,
        count_effect=3.0,
    )
    df, truth = simulate(cfg)
    feats = [c for c in df.columns if c.startswith("f")]
    r = _consensus_pair(standardise_per_plate(df, feats), feats)
    dev = pd.Series(np.abs(truth["count"] - 1), index=truth["ids"]).reindex(r.index).to_numpy()
    toxic, matched = dev > 0.3, dev < 0.1
    # a shared toxicity axis raises the matched cosine of toxic compounds (not their identity, since
    # cosine ignores magnitude); count matching removes that inflation
    assert r.cosine[toxic].median() > r.cosine[matched].median() + 0.1
    assert abs(r.cosine[matched].median()) < 0.1
