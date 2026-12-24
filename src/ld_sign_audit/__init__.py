"""ld_sign_audit: release-grade QC and sign-layer remediation for LD matrices.

Public API re-exports the core functions; the CLI entry point is
``ld_sign_audit.core:main`` (console script ``ld-sign-audit``).
"""
from .core import (
    THRESHOLDS,
    __version__,
    estimate_s,
    manifest_to_markdown,
    psd_diagnostics,
    release_gate,
    sign_correct_R,
    two_axis_qc,
)

__all__ = [
    "THRESHOLDS",
    "__version__",
    "estimate_s",
    "manifest_to_markdown",
    "psd_diagnostics",
    "release_gate",
    "sign_correct_R",
    "two_axis_qc",
]
