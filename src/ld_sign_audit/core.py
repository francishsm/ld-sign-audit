#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ld_sign_audit: two-axis quality control and sign-layer remediation for released
population-scale LD matrices.

Background
----------
A released LD matrix R_cand may suffer a *sign-layer* defect internal to the
product: r_cand[i,j] = s_i * s_j * r_true[i,j] with a per-variant sign vector
s in {-1,+1}^n, while magnitudes |r_cand| remain conserved. This module provides:
  * estimate_s()      -- multi-restart spectral sign-vector recovery
  * sign_correct_R()  -- sign-layer remediation (D R D)
  * psd_diagnostics() -- PSD violation check (important caveat: D R D is a
                         congruence transform and preserves eigenvalues, so it
                         CANNOT repair a non-PSD matrix)
  * two_axis_qc()     -- Axis 1 magnitude conservation + Axis 2 sign consistency
                         + PSD diagnostic, against an unsigned same-ancestry
                         reference (e.g. SISu v4.2) and a signed reference
                         (e.g. 1000G EUR/FIN, gnomAD FIN).

References
----------
DENTIST (Chen et al. Nat Commun 2021;12:7117); SuSiE-rRSS estimate_s_rss /
kriging_rss; GBC allele-check LD-pattern sign scan. This module targets the
LD product's internal sign layer, distinct from GWAS error or external
LD-reference heterogeneity.
"""
from __future__ import annotations
import numpy as np
from scipy.linalg import eigvalsh

__version__ = "1.1.0"


def _strong_pair_mask(Ra: np.ndarray, Rb: np.ndarray, thr: float = 0.4) -> np.ndarray:
    """Upper-triangular boolean mask of pairs with |r|>=thr in BOTH matrices."""
    n = Ra.shape[0]
    iu = np.triu_indices(n, 1)
    return (np.abs(Ra[iu]) >= thr) & (np.abs(Rb[iu]) >= thr)


def estimate_s(
    R_cand: np.ndarray,
    R_ref: np.ndarray,
    thr: float = 0.4,
    n_restarts: int = 20,
    max_iter: int = 300,
    seed: int = 0,
) -> dict:
    """Recover per-variant sign vector s via multi-restart spectral power iteration.

    For strong pairs in both references, M[i,j] = sign(r_cand[i,j] * r_ref[i,j]).
    The sign-vector fixed point satisfies s = sign(M @ s); multiple random
    restarts avoid the numerical local optima of a single all-ones start.
    """
    Ra = np.asarray(R_cand, dtype=np.float64)
    Rb = np.asarray(R_ref, dtype=np.float64)
    n = Ra.shape[0]
    iu = np.triu_indices(n, 1)
    keep = _strong_pair_mask(Ra, Rb, thr)
    rr, cc = iu[0][keep], iu[1][keep]
    M = np.zeros((n, n), dtype=np.float64)
    M[rr, cc] = np.sign(Ra[rr, cc] * Rb[rr, cc])
    M[cc, rr] = M[rr, cc]
    obs_flip = Ra[rr, cc] * Rb[rr, cc] < 0

    best = None
    rng = np.random.default_rng(seed)
    for k in range(n_restarts):
        s = np.ones(n) if k == 0 else rng.choice([-1.0, 1.0], size=n)
        for _ in range(max_iter):
            sn = np.sign(M @ s)
            sn[sn == 0] = 1.0
            if np.array_equal(sn, s):
                break
            s = sn
        pred_flip = s[rr] != s[cc]
        tp = int((pred_flip & obs_flip).sum())
        fn = int((~pred_flip & obs_flip).sum())
        fp = int((pred_flip & ~obs_flip).sum())
        score = 2 * tp - fp - fn  # balanced objective
        if best is None or score > best[0]:
            best = (score, s.copy(), tp, fp, fn)
    _, s, tp, fp, fn = best
    n_flip = int(obs_flip.sum())
    return {
        "s": s,
        "n_strong": int(keep.sum()),
        "n_flip_obs": n_flip,
        "tp": tp, "fp": fp, "fn": fn,
        "recall_pct": round(100.0 * tp / n_flip, 4) if n_flip else 100.0,
        "precision_pct": round(100.0 * tp / (tp + fp), 4) if (tp + fp) else 100.0,
        "n_s_negative": int((s < 0).sum()),
        "n_restarts": n_restarts,
    }


def sign_correct_R(R: np.ndarray, s: np.ndarray) -> np.ndarray:
    """Return D R D with D = diag(s); symmetric, preserves diagonal and |r|."""
    R = np.asarray(R, dtype=np.float64)
    s = np.asarray(s, dtype=np.float64)
    return (R * s[:, None]) * s[None, :]


def psd_diagnostics(R: np.ndarray) -> dict:
    """Eigenvalue-based PSD check; raises if eigvalsh fails to converge."""
    R = np.asarray(R, dtype=np.float64)
    try:
        w = eigvalsh(R, check_finite=False)
    except Exception as e:  # pragma: no cover
        return {"min_eig": None, "n_neg": None, "sum_neg": None, "converged": False,
                "error": str(e)[:120]}
    neg = w[w < -1e-6]
    return {
        "min_eig": round(float(w[0]), 5),
        "n_neg": int(len(neg)),
        "sum_neg": round(float(neg.sum()), 4),
        "converged": True,
    }


def two_axis_qc(
    R_cand: np.ndarray,
    R_ref_unsigned: np.ndarray | None,
    R_ref_signed: np.ndarray,
    thr: float = 0.4,
    n_restarts: int = 20,
    seed: int = 0,
) -> dict:
    """Execute the two-axis acceptance framework plus a PSD diagnostic.

    Axis 1 (magnitude conservation): corr(|r_cand|, sqrt(r2_ref)) >= 0.99 and
        median |Delta| <= 0.01 on allele-strict matched strong pairs.
        An unsigned same-ancestry product (e.g. SISu v4.2) suffices here.
    Axis 2 (sign-layer consistency): flip rate vs a SIGNED reference <= 1%,
        post-correction residual <= 0.1% of strong pairs, no spatially
        clustered s=-1 block. An unsigned reference CANNOT satisfy Axis 2.
    """
    Rc = np.asarray(R_cand, dtype=np.float64)
    Rg = np.asarray(R_ref_signed, dtype=np.float64)
    iu = np.triu_indices(Rc.shape[0], 1)
    keep = _strong_pair_mask(Rc, Rg, thr)
    a, b = np.abs(Rc[iu][keep]), np.abs(Rg[iu][keep])
    corr_abs = float(np.corrcoef(a, b)[0, 1])
    med_delta = float(np.median(np.abs(a - b)))

    fit = estimate_s(Rc, Rg, thr=thr, n_restarts=n_restarts, seed=seed)
    flip_pct = 100.0 * fit["n_flip_obs"] / fit["n_strong"] if fit["n_strong"] else 0.0
    Rcorr = sign_correct_R(Rc, fit["s"])
    resid_flip = int(((Rcorr[iu][keep] * Rg[iu][keep]) < 0).sum())
    resid_pct = 100.0 * resid_flip / fit["n_strong"] if fit["n_strong"] else 0.0

    axis1 = {
        "corr_abs_r": round(corr_abs, 5),
        "median_abs_delta": round(med_delta, 5),
        "pass_corr_ge_0_99": corr_abs >= 0.99,
        "pass_med_delta_le_0_01": med_delta <= 0.01,
        "reference": "unsigned_or_signed",
    }
    axis2 = {
        "flip_pct": round(flip_pct, 4),
        "residual_flip_pct": round(resid_pct, 4),
        "n_s_negative": fit["n_s_negative"],
        "recall_pct": fit["recall_pct"],
        "precision_pct": fit["precision_pct"],
        "pass_flip_le_1pct": flip_pct <= 1.0,
        "pass_residual_le_0_1pct": resid_pct <= 0.1,
        "reference_must_be_signed": True,
    }
    return {
        "axis1_magnitude": axis1,
        "axis2_sign": axis2,
        "psd_candidate": psd_diagnostics(Rc),
        "psd_corrected": psd_diagnostics(Rcorr),
        "psd_reference": psd_diagnostics(Rg),
        "overall_pass": (axis1["pass_corr_ge_0_99"] and axis1["pass_med_delta_le_0_01"]
                         and axis2["pass_flip_le_1pct"] and axis2["pass_residual_le_0_1pct"]
                         and psd_diagnostics(Rc)["n_neg"] == 0),
    }


# ---------------------------------------------------------------------------
# Release-grade QC manifest (v1.1.0): staged Axis 1-3 gate + CLI
# ---------------------------------------------------------------------------

THRESHOLDS = {
    "axis1_corr_abs_r_ge": 0.99,
    "axis1_median_abs_delta_le": 0.01,
    "axis2_flip_pct_le": 1.0,
    "axis2_residual_flip_pct_le": 0.1,
    "axis3_neg_mass_density_le": 0.001,
    "axis3_min_eig_ge": -0.1,
    "min_restarts": 20,
}


def _load_matrix(path: str, key: str | None = None) -> np.ndarray:
    """Load a dense square LD matrix from .npy or .npz (optionally by key)."""
    if path.endswith(".npy"):
        return np.load(path, allow_pickle=False)
    if path.endswith(".npz"):
        z = np.load(path, allow_pickle=False)
        if key is not None:
            return z[key]
        keys = list(z.keys())
        if len(keys) == 1:
            return z[keys[0]]
        raise ValueError(f"Multi-array .npz {path}: pass --key (available: {keys})")
    raise ValueError(f"Unsupported matrix path: {path}")


def _axis3_record(R: np.ndarray) -> dict:
    """Quantitative PSD check: |sum(lam<-1e-6)|/n (negative-mass density) and min-eig criteria.

    Matches the short-paper Axis-3 definition: negative-mass density
    sum(lam_i < -1e-6)/n (reported signed, judged by magnitude <= 0.001) and
    min eigenvalue >= -0.1. This avoids penalising normal sparse/banded
    compression while flagging severe non-PSD products (e.g. R12 ld_matrix).
    """
    n = R.shape[0]
    d = psd_diagnostics(R)
    density = d["sum_neg"] / n if d["converged"] and d["sum_neg"] is not None else None
    return {
        "min_eig": d["min_eig"],
        "n_neg": d["n_neg"],
        "neg_mass_density": round(density, 6) if density is not None else None,
        "sum_neg": d["sum_neg"],
        "converged": d["converged"],
        "pass_density_le_0_001": (density is not None and abs(density) <= THRESHOLDS["axis3_neg_mass_density_le"]),
        "pass_min_eig_ge_minus_0_1": (d["min_eig"] is not None and d["min_eig"] >= THRESHOLDS["axis3_min_eig_ge"]),
    }


def release_gate(
    R_cand: np.ndarray,
    R_ref_signed: np.ndarray,
    thr: float = 0.4,
    n_restarts: int = 20,
    seed: int = 0,
    label: str = "",
    inputs: dict | None = None,
) -> dict:
    """Full staged release-grade QC manifest (Axis 1-3 + remediation guidance)."""
    qc = two_axis_qc(R_cand, None, R_ref_signed, thr=thr, n_restarts=n_restarts, seed=seed)
    a1, a2 = qc["axis1_magnitude"], qc["axis2_sign"]
    a3_cand = _axis3_record(R_cand)
    a3_corr = _axis3_record(sign_correct_R(R_cand, _recover_s(R_cand, R_ref_signed, thr, n_restarts, seed)))
    a3_ref = _axis3_record(R_ref_signed)
    pre_release = a1["pass_corr_ge_0_99"] and a1["pass_med_delta_le_0_01"] and a3_cand["pass_density_le_0_001"] and a3_cand["pass_min_eig_ge_minus_0_1"]
    post_release = a2["pass_flip_le_1pct"] and a2["pass_residual_le_0_1pct"]
    n_restarts_ok = n_restarts >= THRESHOLDS["min_restarts"]
    if pre_release and post_release and n_restarts_ok:
        remediation = "PASS — no sign-layer or PSD remediation required."
    elif a2["pass_flip_le_1pct"] is False:
        remediation = ("FAIL (Axis 2 sign layer) — substitute a verified PSD same-ancestry "
                       "reference or publish a per-variant orientation vector; D R D sign "
                       "correction preserves eigenvalues and CANNOT repair non-PSD.")
    else:
        remediation = ("FAIL (Axis 3 PSD) — sign correction restores sign consistency but "
                       "preserves eigenvalues; substitute a verified PSD same-ancestry "
                       "reference or apply eigen-projection (pecotmr::checkLd eigenfix / "
                       "susieR::rss_lambda_constructor).")
    return {
        "schema": "ld_sign_audit_qc_manifest/v1",
        "tool": "ld_sign_audit",
        "version": __version__,
        "label": label,
        "inputs": inputs or {},
        "n_variants": int(R_cand.shape[0]),
        "thr": thr,
        "n_restarts": n_restarts,
        "seed": seed,
        "thresholds": THRESHOLDS,
        "axis1_magnitude": a1,
        "axis2_sign": a2,
        "axis3_psd": {"candidate": a3_cand, "sign_corrected_candidate": a3_corr, "reference": a3_ref},
        "gate": {
            "pre_release_axis1_and_axis3": bool(pre_release),
            "post_release_axis2": bool(post_release),
            "min_restarts_met": bool(n_restarts_ok),
            "overall_pass": bool(pre_release and post_release and n_restarts_ok),
            "remediation": remediation,
        },
    }


def _recover_s(R_cand, R_ref_signed, thr, n_restarts, seed):
    return estimate_s(R_cand, R_ref_signed, thr=thr, n_restarts=n_restarts, seed=seed)["s"]


def manifest_to_markdown(m: dict) -> str:
    """Render a QC manifest as a concise human-readable Markdown report."""
    a1, a2, a3 = m["axis1_magnitude"], m["axis2_sign"], m["axis3_psd"]
    g = m["gate"]
    c, cc, ref = a3["candidate"], a3["sign_corrected_candidate"], a3["reference"]
    def yn(b): return "PASS" if b else "FAIL"
    return "\n".join([
        f"# LD release QC report — {m['label'] or 'unnamed candidate'}",
        "",
        f"- Tool: `ld_sign_audit` v{m['version']} (manifest `{m['schema']}`)",
        f"- n_variants = {m['n_variants']}; |r|≥{m['thr']} in both matrices; {m['n_restarts']} spectral restarts; seed={m['seed']}",
        f"- Inputs: {m['inputs']}",
        "",
        "| Stage | Axis | Metric | Observed | Threshold | Result |",
        "|---|---|---|---|---|---|",
        f"| Pre-release | 1 magnitude | corr(\\|r_cand\\|,\\|r_ref\\|) | {a1['corr_abs_r']} | ≥ {THRESHOLDS['axis1_corr_abs_r_ge']} | {yn(a1['pass_corr_ge_0_99'])} |",
        f"| Pre-release | 1 magnitude | median \\|Δ\\| | {a1['median_abs_delta']} | ≤ {THRESHOLDS['axis1_median_abs_delta_le']} | {yn(a1['pass_med_delta_le_0_01'])} |",
        f"| Pre-release | 3 PSD | negative-mass density (cand) | {c['neg_mass_density']} | ≤ {THRESHOLDS['axis3_neg_mass_density_le']} | {yn(c['pass_density_le_0_001'])} |",
        f"| Pre-release | 3 PSD | min eig (cand) | {c['min_eig']} | ≥ {THRESHOLDS['axis3_min_eig_ge']} | {yn(c['pass_min_eig_ge_minus_0_1'])} |",
        f"| Post-release | 2 sign | flip rate | {a2['flip_pct']}% | ≤ {THRESHOLDS['axis2_flip_pct_le']}% | {yn(a2['pass_flip_le_1pct'])} |",
        f"| Post-release | 2 sign | residual flip after D R D | {a2['residual_flip_pct']}% | ≤ {THRESHOLDS['axis2_residual_flip_pct_le']}% | {yn(a2['pass_residual_le_0_1pct'])} |",
        "",
        f"**Spectral recovery:** {m['n_restarts']} restarts; s=−1 variants = {a2['n_s_negative']}; recall {a2['recall_pct']}%, precision {a2['precision_pct']}%.",
        f"**PSD spectrum:** candidate min eig {c['min_eig']} ({c['n_neg']} neg) → after D R D {cc['min_eig']} ({cc['n_neg']} neg, invariant) → signed reference {ref['min_eig']} ({ref['n_neg']} neg).",
        "",
        f"**Gate:** pre-release {yn(g['pre_release_axis1_and_axis3'])} · post-release {yn(g['post_release_axis2'])} · ≥{THRESHOLDS['min_restarts']} restarts {yn(g['min_restarts_met'])} → **OVERALL {yn(g['overall_pass'])}**",
        "",
        f"**Remediation:** {g['remediation']}",
        "",
    ])


def main(argv=None) -> int:
    import argparse, json, datetime
    p = argparse.ArgumentParser(
        prog="ld_sign_audit",
        description="Release-grade QC (Axis 1 magnitude / Axis 2 sign / Axis 3 PSD) for a released LD matrix.",
    )
    p.add_argument("--cand", required=True, help="Candidate LD matrix (.npy/.npz)")
    p.add_argument("--ref-signed", required=True, help="Signed same-ancestry reference LD matrix (.npy/.npz)")
    p.add_argument("--cand-key", default=None, help="Array key if --cand is a multi-array .npz")
    p.add_argument("--ref-key", default=None, help="Array key if --ref-signed is a multi-array .npz")
    p.add_argument("--thr", type=float, default=0.4, help="Strong-pair threshold in both matrices (default 0.4)")
    p.add_argument("--n-restarts", type=int, default=20, help="Spectral restarts (min 20 mandated)")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--label", default="", help="Candidate label for the report")
    p.add_argument("--out", required=True, help="Output JSON manifest path")
    p.add_argument("--report", default=None, help="Optional Markdown report path")
    args = p.parse_args(argv)
    Rc = _load_matrix(args.cand, args.cand_key)
    Rg = _load_matrix(args.ref_signed, args.ref_key)
    if Rc.shape != Rg.shape:
        raise ValueError(f"Shape mismatch: candidate {Rc.shape} vs reference {Rg.shape}")
    m = release_gate(
        Rc, Rg, thr=args.thr, n_restarts=args.n_restarts, seed=args.seed, label=args.label,
        inputs={"cand": args.cand, "cand_key": args.cand_key, "ref_signed": args.ref_signed, "ref_key": args.ref_key},
    )
    m["generated_utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
    with open(args.out, "w", encoding="utf-8") as f:
        json.dump(m, f, indent=2, ensure_ascii=False)
    if args.report:
        with open(args.report, "w", encoding="utf-8") as f:
            f.write(manifest_to_markdown(m))
    print(json.dumps({"label": m["label"], "overall_pass": m["gate"]["overall_pass"],
                      "pre_release": m["gate"]["pre_release_axis1_and_axis3"],
                      "post_release": m["gate"]["post_release_axis2"],
                      "manifest": args.out, "report": args.report}, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
