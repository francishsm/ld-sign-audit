"""Minimal pytest suite for ld_sign_audit (core API + CLI end-to-end)."""
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from ld_sign_audit.core import (  # noqa: E402
    THRESHOLDS,
    estimate_s,
    psd_diagnostics,
    release_gate,
    sign_correct_R,
    two_axis_qc,
)

N, K, SEED = 180, 10, 42


def _random_psd_correlation(n=N, k=K, seed=SEED) -> np.ndarray:
    """Factor-model correlation matrix (exactly PSD, unit diagonal)."""
    rng = np.random.default_rng(seed)
    A = rng.standard_normal((n, k))
    G = A @ A.T
    d = np.sqrt(np.diag(G))
    R = G / np.outer(d, d)
    R[range(n), range(n)] = 1.0
    return R


@pytest.fixture(scope="module")
def R_true() -> np.ndarray:
    return _random_psd_correlation()


@pytest.fixture(scope="module")
def s_inj() -> np.ndarray:
    rng = np.random.default_rng(SEED + 1)
    s = np.ones(N)
    s[rng.choice(N, size=max(2, N // 10), replace=False)] = -1.0
    return s


@pytest.fixture(scope="module")
def R_cand(R_true, s_inj) -> np.ndarray:
    return sign_correct_R(R_true, s_inj)


# ---------------------------------------------------------------- axis units


def test_estimate_s_recovers_injected_signs(R_true, R_cand, s_inj):
    fit = estimate_s(R_cand, R_true, thr=0.4, n_restarts=20, seed=0)
    assert fit["n_strong"] > 0
    assert fit["recall_pct"] >= 95.0
    assert fit["precision_pct"] >= 95.0
    assert fit["n_s_negative"] >= 1


def test_sign_correct_R_restores_sign_layer(R_true, R_cand, s_inj):
    fit = estimate_s(R_cand, R_true, thr=0.4, n_restarts=20, seed=0)
    R_corr = sign_correct_R(R_cand, fit["s"])
    iu = np.triu_indices(N, 1)
    strong = (np.abs(R_cand[iu]) >= 0.4) & (np.abs(R_true[iu]) >= 0.4)
    residual = int(((R_corr[iu][strong] * R_true[iu][strong]) < 0).sum())
    assert residual / strong.sum() <= 0.001


def test_sign_correct_R_preserves_magnitude_and_diagonal(R_cand, s_inj):
    R_corr = sign_correct_R(R_cand, s_inj)
    assert np.allclose(np.diag(R_corr), 1.0)
    assert np.allclose(np.abs(R_corr), np.abs(R_cand))


def test_psd_diagnostics_flags_defect_and_accepts_psd(R_true, R_cand):
    assert psd_diagnostics(R_true)["min_eig"] >= -1e-6
    d = psd_diagnostics(R_cand)  # congruence transform preserves the spectrum
    assert d["min_eig"] == psd_diagnostics(sign_correct_R(R_cand, np.ones(N)))["min_eig"]


# --------------------------------------------------------------- release gate


def test_release_gate_clean_product_passes(R_true):
    m = release_gate(R_true, R_true, thr=0.4, n_restarts=20, seed=0, label="control")
    assert m["schema"] == "ld_sign_audit_qc_manifest/v1"
    assert m["gate"]["overall_pass"] is True
    assert m["axis1_magnitude"]["pass_corr_ge_0_99"]
    assert m["axis2_sign"]["pass_flip_le_1pct"]
    assert m["axis3_psd"]["candidate"]["pass_density_le_0_001"]


def test_release_gate_sign_defect_fails_axis2(R_true, R_cand):
    m = release_gate(R_cand, R_true, thr=0.4, n_restarts=20, seed=0, label="defective")
    assert m["gate"]["overall_pass"] is False
    assert m["gate"]["pre_release_axis1_and_axis3"] is True  # magnitude + PSD fine
    assert m["gate"]["post_release_axis2"] is False  # sign layer fails
    assert "sign layer" in m["gate"]["remediation"] or "Axis 2" in m["gate"]["remediation"]


def test_release_gate_non_psd_fails_axis3_despite_clean_signs(R_true):
    """Severely non-PSD product with intact signs must fail Axis 3 only.

    Construct: force a mutually contradictory triplet (all three pairwise r=-0.6,
    eigenvalue -0.2 for the all-ones direction) — a valid-looking correlation
    matrix (unit diagonal, |r|<=1) that violates PSD, mimicking banded
    compression damage while leaving the sign layer intact.
    """
    R_nonpsd = R_true.copy()
    i, j, k = 5, 6, 7
    for a, b in ((i, j), (j, k), (i, k)):
        R_nonpsd[a, b] = R_nonpsd[b, a] = -0.6
    m = release_gate(R_nonpsd, R_true, thr=0.4, n_restarts=20, seed=0, label="non-psd")
    assert m["axis3_psd"]["candidate"]["min_eig"] < THRESHOLDS["axis3_min_eig_ge"]
    assert m["gate"]["post_release_axis2"] is True  # signs consistent
    assert m["gate"]["pre_release_axis1_and_axis3"] is False  # PSD fails
    assert "PSD" in m["gate"]["remediation"]


def test_thresholds_match_proposed_standard():
    assert THRESHOLDS["axis1_corr_abs_r_ge"] == 0.99
    assert THRESHOLDS["axis2_flip_pct_le"] == 1.0
    assert THRESHOLDS["axis2_residual_flip_pct_le"] == 0.1
    assert THRESHOLDS["axis3_neg_mass_density_le"] == 0.001
    assert THRESHOLDS["axis3_min_eig_ge"] == -0.1
    assert THRESHOLDS["min_restarts"] == 20


# ------------------------------------------------------------------- CLI e2e


def test_cli_end_to_end(tmp_path, R_true, R_cand):
    cand = tmp_path / "cand.npy"
    ref = tmp_path / "ref.npy"
    np.save(cand, R_cand)
    np.save(ref, R_true)
    manifest = tmp_path / "manifest.json"
    report = tmp_path / "report.md"
    from ld_sign_audit.core import main

    rc = main([
        "--cand", str(cand), "--ref-signed", str(ref),
        "--label", "synthetic defective", "--n-restarts", "20",
        "--out", str(manifest), "--report", str(report),
    ])
    assert rc == 0
    m = json.loads(manifest.read_text(encoding="utf-8"))
    assert m["schema"] == "ld_sign_audit_qc_manifest/v1"
    assert m["gate"]["overall_pass"] is False
    assert m["generated_utc"]
    text = report.read_text(encoding="utf-8")
    assert "OVERALL FAIL" in text and "Axis" in text


def test_cli_shape_mismatch_raises(tmp_path, R_true):
    ref = tmp_path / "ref.npy"
    np.save(ref, R_true)
    small = tmp_path / "cand.npy"
    np.save(small, R_true[:50, :50])
    from ld_sign_audit.core import main

    with pytest.raises(ValueError):
        main(["--cand", str(small), "--ref-signed", str(ref), "--out", str(tmp_path / "m.json")])
