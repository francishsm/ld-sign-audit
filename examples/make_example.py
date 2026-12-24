#!/usr/bin/env python3
"""Generate a self-contained synthetic example reproducing the discrimination
pattern of the release gate: a clean PSD control (PASS), a sign-defective
product (Axis 2 FAIL), and a sign-corrected product whose PSD defect remains
(Axis 3 FAIL, spectrum invariant under D R D).

Outputs (written next to this script):
    example_reference.npy          PSD signed reference (surrogate truth)
    example_candidate_raw.npy      sign-defective candidate
    example_candidate_corrected.npy D R D-corrected candidate
    example_manifest_control.json / .md
    example_manifest_raw.json / .md
    example_manifest_corrected.json / .md
"""
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from ld_sign_audit.core import manifest_to_markdown, release_gate, sign_correct_R  # noqa: E402

HERE = Path(__file__).resolve().parent
N, K, SEED = 300, 12, 7


def psd_correlation(n=N, k=K, seed=SEED):
    rng = np.random.default_rng(seed)
    A = rng.standard_normal((n, k))
    G = A @ A.T
    d = np.sqrt(np.diag(G))
    R = G / np.outer(d, d)
    R[range(n), range(n)] = 1.0
    return R


def main():
    ref = psd_correlation()
    rng = np.random.default_rng(SEED + 1)
    s = np.ones(N)
    s[rng.choice(N, size=N // 8, replace=False)] = -1.0  # ~12.5% injected defect
    raw = sign_correct_R(ref, s)

    np.save(HERE / "example_reference.npy", ref)
    np.save(HERE / "example_candidate_raw.npy", raw)

    from ld_sign_audit.core import estimate_s
    fit = estimate_s(raw, ref, thr=0.4, n_restarts=20, seed=0)
    corrected = sign_correct_R(raw, fit["s"])
    np.save(HERE / "example_candidate_corrected.npy", corrected)

    cases = [
        ("control", ref, "synthetic PSD control"),
        ("raw", raw, "synthetic sign-defective product"),
        ("corrected", corrected, "synthetic D R D sign-corrected product"),
    ]
    for tag, R, label in cases:
        m = release_gate(R, ref, thr=0.4, n_restarts=20, seed=0, label=label,
                         inputs={"generator": f"psd_correlation(N={N},K={K},seed={SEED})"})
        (HERE / f"example_manifest_{tag}.json").write_text(
            __import__("json").dumps(m, indent=2), encoding="utf-8")
        (HERE / f"example_report_{tag}.md").write_text(manifest_to_markdown(m), encoding="utf-8")
        print(f"{tag:10s} overall_pass={m['gate']['overall_pass']} "
              f"(pre={m['gate']['pre_release_axis1_and_axis3']}, "
              f"post={m['gate']['post_release_axis2']})")


if __name__ == "__main__":
    main()
