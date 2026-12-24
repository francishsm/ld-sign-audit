# LD release QC report — synthetic D R D sign-corrected product

- Tool: `ld_sign_audit` v1.1.0 (manifest `ld_sign_audit_qc_manifest/v1`)
- n_variants = 300; |r|≥0.4 in both matrices; 20 spectral restarts; seed=0
- Inputs: {'generator': 'psd_correlation(N=300,K=12,seed=7)'}

| Stage | Axis | Metric | Observed | Threshold | Result |
|---|---|---|---|---|---|
| Pre-release | 1 magnitude | corr(\|r_cand\|,\|r_ref\|) | 1.0 | ≥ 0.99 | PASS |
| Pre-release | 1 magnitude | median \|Δ\| | 0.0 | ≤ 0.01 | PASS |
| Pre-release | 3 PSD | negative-mass density (cand) | 0.0 | ≤ 0.001 | PASS |
| Pre-release | 3 PSD | min eig (cand) | -0.0 | ≥ -0.1 | PASS |
| Post-release | 2 sign | flip rate | 0.0% | ≤ 1.0% | PASS |
| Post-release | 2 sign | residual flip after D R D | 0.0% | ≤ 0.1% | PASS |

**Spectral recovery:** 20 restarts; s=−1 variants = 0; recall 100.0%, precision 100.0%.
**PSD spectrum:** candidate min eig -0.0 (0 neg) → after D R D -0.0 (0 neg, invariant) → signed reference -0.0 (0 neg).

**Gate:** pre-release PASS · post-release PASS · ≥20 restarts PASS → **OVERALL PASS**

**Remediation:** PASS — no sign-layer or PSD remediation required.
