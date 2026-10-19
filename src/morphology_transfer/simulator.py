"""Ground-truth simulator for cross-context morphological profiling.

Well-level profiles are generated for a set of compounds measured in several contexts (cell lines,
laboratories, plates) with planted components whose sizes are known, so that the project's statistics
(matched cosine, mismatched null, replicate ceiling, noise correction, position polish, harmonisation)
can be scored against the truth instead of against each other.

Profile of well w (compound c, context k = (line l, lab b), plate p, position q), feature vector:

    x_w = S_c(l) + G(l) + L_b * (.) + P_q(l, b) + eta_c * d + eps_w

- S_c(l): the compound's specific effect in line l. For line 1 it is a random vector; for line 2 it is
  rho_line * S_c(1) + sqrt(1 - rho_line^2) * (independent vector), so the planted cross-line cosine of
  the noise-free effects is rho_line in expectation.
- G(l): a generic response shared by all compounds in a line (a fraction `generic_frac` of compounds
  carry it, scaled by their activity).
- L_b: a laboratory transform applied feature-wise (per-feature scale and offset drawn per lab); labs
  also differ by a feature-wise noise level.
- P_q(l, b): a well-position artefact, one vector per position, shared by every plate of the same
  layout within a lab and, with weight `position_shared_across_lines`, across lines in the same lab.
- eta_c * d: a cell-count component: compounds have a planted relative cell count; a fixed direction d
  is added proportionally to (count - 1) so that toxicity is a shared axis across lines.
- eps_w: well noise.

Inactive compounds (fraction `inactive_frac`) have S_c = 0 in both lines.

Nothing in this module shares code with `concordance.py`; agreement is a test, not a tautology.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd


@dataclass
class SimConfig:
    n_compounds: int = 200
    n_features: int = 100
    n_plates: int = 4
    wells_per_plate: int = 384
    n_dmso_per_plate: int = 64
    rho_line: float = 0.5  # planted cosine between the two lines' noise-free specific effects
    inactive_frac: float = 0.25
    effect_sd: float = 1.0
    generic_frac: float = 0.0  # fraction of compounds carrying the line-wide generic response
    generic_sd: float = 0.0
    position_sd: float = 0.0  # size of the per-position artefact
    position_shared_across_lines: float = 1.0  # 1 = identical artefact in both lines (same layout, same lab)
    position_structured_frac: float = 0.7  # share of the artefact that is additive in rows and columns
    shared_layout: bool = True  # same compound at the same position on every plate (and in both lines)
    count_sd: float = 0.0  # spread of planted relative cell counts around 1
    count_effect: float = 0.0  # size of the shared toxicity direction per unit count deviation
    lab_scale_sd: float = 0.0  # per-feature multiplicative lab effect (log-normal sd)
    lab_offset_sd: float = 0.0  # per-feature additive lab effect
    lab_warp: float = 0.0  # non-linear per-feature warp in labs other than lab 0: x -> x + warp * tanh(x)
    feature_rank: int = (
        0  # 0 = i.i.d. features; otherwise effects live in a feature_rank-dimensional subspace
    )
    layout_by_activity: bool = (
        False  # active compounds fill plate rows in order (compound-position confounding)
    )
    lab_mixing: float = (
        0.0  # feature mixing by a random rotation in labs other than lab 0 (0 = none, 1 = full)
    )
    noise_sd: float = 1.0
    seed: int = 20261018


def _row_col(q: int) -> str:
    return f"{chr(65 + q // 24)}{q % 24 + 1:02d}"


def simulate(cfg: SimConfig, n_lines: int = 2, n_labs: int = 1) -> tuple[pd.DataFrame, dict]:
    """Return a well table (Metadata_* columns plus features f0..f{n-1}) and the planted truth."""
    rng = np.random.default_rng(cfg.seed)
    nC, nF = cfg.n_compounds, cfg.n_features
    feats = [f"f{i}" for i in range(nF)]
    active = rng.random(nC) >= cfg.inactive_frac
    if cfg.feature_rank and cfg.feature_rank < nF:
        basis, _ = np.linalg.qr(rng.normal(size=(nF, cfg.feature_rank)))
        basis = basis.T * np.sqrt(nF / cfg.feature_rank)

        def draw(n):
            return rng.normal(0, cfg.effect_sd, size=(n, cfg.feature_rank)) @ basis
    else:

        def draw(n):
            return rng.normal(0, cfg.effect_sd, size=(n, nF))

    S1 = draw(nC) * active[:, None]
    indep = draw(nC) * active[:, None]
    S = {0: S1, 1: cfg.rho_line * S1 + np.sqrt(max(0.0, 1 - cfg.rho_line**2)) * indep}
    for l in range(2, n_lines):
        S[l] = cfg.rho_line * S1 + np.sqrt(max(0.0, 1 - cfg.rho_line**2)) * draw(nC) * active[:, None]
    generic = {l: rng.normal(0, cfg.generic_sd, size=nF) for l in range(n_lines)}
    carries_generic = rng.random(nC) < cfg.generic_frac
    count = 1 + rng.normal(0, cfg.count_sd, size=nC) * active
    count = np.clip(count, 0.05, 2.0)
    tox_dir = rng.normal(size=nF)
    tox_dir /= np.linalg.norm(tox_dir)
    lab_scale = {b: np.exp(rng.normal(0, cfg.lab_scale_sd, size=nF)) for b in range(n_labs)}
    lab_offset = {b: rng.normal(0, cfg.lab_offset_sd, size=nF) for b in range(n_labs)}
    lab_mix = {}
    for b in range(n_labs):
        if b == 0 or cfg.lab_mixing <= 0:
            lab_mix[b] = np.eye(nF)
        else:
            Q, _ = np.linalg.qr(rng.normal(size=(nF, nF)))
            lab_mix[b] = (1 - cfg.lab_mixing) * np.eye(nF) + cfg.lab_mixing * Q
    # position artefacts: one base pattern per lab; each line gets base * shared + own * sqrt(1 - shared^2)
    n_pos = cfg.wells_per_plate
    n_rows, n_cols = 16, n_pos // 16

    def position_pattern() -> np.ndarray:
        """Row effect + column effect (structured) plus a per-well residual, scaled to position_sd."""
        f = cfg.position_structured_frac
        row = rng.normal(0, 1, size=(n_rows, 1, nF))
        col = rng.normal(0, 1, size=(1, n_cols, nF))
        structured = (row + col) / np.sqrt(2)
        resid = rng.normal(0, 1, size=(n_rows, n_cols, nF))
        pat = np.sqrt(f) * structured + np.sqrt(1 - f) * resid
        return cfg.position_sd * pat.reshape(n_pos, nF)

    pos_art = {}
    for b in range(n_labs):
        base = position_pattern()
        for l in range(n_lines):
            own = position_pattern()
            w = cfg.position_shared_across_lines
            pos_art[(l, b)] = w * base + np.sqrt(max(0.0, 1 - w**2)) * own
    # layouts: compounds occupy positions n_dmso.. ; DMSO occupies the first n_dmso positions
    n_cmp_pos = n_pos - cfg.n_dmso_per_plate
    if nC > n_cmp_pos:
        raise ValueError("more compounds than non-DMSO positions on a plate")
    rows = []
    X = []
    for b in range(n_labs):
        for l in range(n_lines):
            for p in range(cfg.n_plates):
                layout_seed = cfg.seed if cfg.shared_layout else rng.integers(1 << 30)
                if cfg.layout_by_activity:
                    order = np.argsort(-np.linalg.norm(S1, axis=1))
                    lay = np.empty(nC, dtype=int)
                    lay[order] = np.arange(nC) + cfg.n_dmso_per_plate
                else:
                    lay = (
                        np.random.default_rng(layout_seed).permutation(n_cmp_pos)[:nC] + cfg.n_dmso_per_plate
                    )
                plate = f"lab{b}_line{l}_plate{p}"
                for q in range(cfg.n_dmso_per_plate):
                    x = generic[l] * 0 + pos_art[(l, b)][q] + rng.normal(0, cfg.noise_sd, size=nF)
                    x = (x @ lab_mix[b]) * lab_scale[b] + lab_offset[b]
                    if b > 0 and cfg.lab_warp:
                        x = x + cfg.lab_warp * np.tanh(x)
                    rows.append(
                        {
                            "Metadata_Source": f"lab{b}_line{l}",
                            "Metadata_Line": f"line{l}",
                            "Metadata_Lab": f"lab{b}",
                            "Metadata_Plate": plate,
                            "Metadata_Well": _row_col(q),
                            "Metadata_ik14": None,
                            "Metadata_is_negcon": True,
                            "Metadata_cell_count_proxy": 100.0,
                        }
                    )
                    X.append(x)
                for c in range(nC):
                    q = int(lay[c])
                    x = (
                        S[l][c]
                        + (generic[l] if carries_generic[c] else 0)
                        + pos_art[(l, b)][q]
                        + cfg.count_effect * (count[c] - 1) * tox_dir * 10
                        + rng.normal(0, cfg.noise_sd, size=nF)
                    )
                    x = (x @ lab_mix[b]) * lab_scale[b] + lab_offset[b]
                    if b > 0 and cfg.lab_warp:
                        x = x + cfg.lab_warp * np.tanh(x)
                    rows.append(
                        {
                            "Metadata_Source": f"lab{b}_line{l}",
                            "Metadata_Line": f"line{l}",
                            "Metadata_Lab": f"lab{b}",
                            "Metadata_Plate": plate,
                            "Metadata_Well": _row_col(q),
                            "Metadata_ik14": f"C{c:04d}",
                            "Metadata_is_negcon": False,
                            "Metadata_cell_count_proxy": 100.0 * count[c],
                        }
                    )
                    X.append(x)
    df = pd.DataFrame(rows)
    df[feats] = np.asarray(X)
    truth = {
        "S": S,
        "active": active,
        "count": count,
        "carries_generic": carries_generic,
        "rho_line": cfg.rho_line,
        "ids": np.array([f"C{c:04d}" for c in range(nC)]),
    }
    return df, truth


def standardise_per_plate(df: pd.DataFrame, feats: list[str]) -> pd.DataFrame:
    """Robust standardisation on each plate's DMSO wells (median, MAD), as in the real pipeline."""
    out = df.copy()
    X = np.array(out[feats].to_numpy(float), copy=True)
    for idx in out.groupby("Metadata_Plate").indices.values():
        neg = idx[out.Metadata_is_negcon.to_numpy()[idx]]
        med = np.median(X[neg], axis=0)
        mad = 1.4826 * np.median(np.abs(X[neg] - med), axis=0) + 1e-9
        X[idx] = (X[idx] - med) / mad
    out[feats] = X
    return out
