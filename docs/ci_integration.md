# Integrating `ld_sign_audit` into an LD release pipeline (CI gate)

This guide shows how a biobank or LD-product distributor can make the Axis 1–3
release gate a **blocking pre-publication check**, so a sign-corrupted or
non-PSD LD matrix cannot be released silently. It is the operational counterpart
of `docs/release_qc_sop.md` and of the companion EJHG short communication.

## 1. Prerequisites

1. **A signed same-ancestry reference LD matrix** (e.g. 1000G EUR/FIN, gnomAD v2
   FIN BlockMatrix, or an in-house verified signed in-sample LD). An unsigned
   reference (`r²`/`|D'|` only) can satisfy **Axis 1** but **cannot** satisfy
   **Axis 2**; do not substitute one.
2. **Allele-strict matched variant sets** between candidate and reference
   (`(A1, A2) ≡ (ref, alt)` on a shared genome build). Matching must be done
   before calling the tool; the tool assumes rows/columns correspond.
3. **Candidate stored as a dense `.npy` or `.npz`** (symmetric correlation
   matrix, unit diagonal), same shape as the reference.

## 2. Local pre-flight (recommended before CI)

```bash
pip install "ld-sign-audit==1.1.0"
ld-sign-audit \
  --cand candidate_ld.npy \
  --ref-signed reference_signed.npy \
  --label "release-R13-chr6" \
  --n-restarts 20 \
  --out qc_manifest.json --report qc_report.md
```

The CLI exits 0 on both PASS and FAIL (it emits a versioned manifest); the gate
result is `qc_manifest.json["gate"]["overall_pass"]`. Enforce the gate in CI.

## 3. GitHub Actions (reusable workflow)

`.github/workflows/release_gate.yml` is a `workflow_call` reusable workflow that
fails the job when `overall_pass=false` and uploads the JSON manifest + Markdown
report as an audit artifact. Call it from your LD-release repository:

```yaml
jobs:
  ld_qc:
    uses: francishsm/ld-sign-audit/.github/workflows/release_gate.yml@v1.1.0
    with:
      candidate: release/chr6_ld.npy
      reference_signed: refs/1000g_eur_chr6_signed.npy
      label: "R13 in-sample LD, chr6"
      n_restarts: 20
```

For a matrix of windows/chromosomes, add a `strategy.matrix` over `chrom` and
pass the per-chromosome paths. Set `n_restarts >= 20` (mandated): a single-start
power iteration yields false-negative sign-recovery rates up to 46.8% in dense
windows.

## 4. Reading the gate

| Stage | Axis | Metric | Threshold |
|---|---|---|---|
| Pre-release | 1 magnitude | `corr(|r_cand|, |r_ref|)` | ≥ 0.99 |
| Pre-release | 1 magnitude | `median |Δ|` | ≤ 0.01 |
| Pre-release | 3 PSD | negative-mass density | ≤ 0.001 |
| Pre-release | 3 PSD | `min eig` | ≥ −0.1 |
| Post-release | 2 sign | flip rate vs signed reference | ≤ 1% |
| Post-release | 2 sign | residual flip after `D R D` | ≤ 0.1% |

**Remediation on FAIL:** `D R D` sign correction is a congruence transform and
**preserves eigenvalues** — it fixes Axis 2 but cannot repair Axis 3. A
non-PSD candidate must be replaced with a verified PSD same-ancestry reference
or eigen-projected (`pecotmr::checkLd` eigenfix / `susieR::rss_lambda_constructor`).
A sign-defective but PSD candidate can be repaired with the fitted per-variant
sign vector `s` or by substituting a verified signed reference.

## 5. Thresholds status

These thresholds are **proposed, calibrated criteria** (320 in-silico
replicates on two European PSD skeletons: FPR 0.00%, power ≥ 0.90 at 1% injected
defect; discriminative against a second released product lineage), **not an
endorsed community standard**. External replication across ancestries, panel
densities and window sizes is in progress (see companion short communication).

## 6. Reference

- Companion short communication: *Structural sign inconsistency in a
  population-scale in-sample LD matrix: a genome-wide audit and remediation
  framework* (Draft v18, 2026-12-25).
- Open-source tool: `ld_sign_audit` v1.1.0, MIT,
  https://github.com/francishsm/ld-sign-audit (Zenodo
  doi:10.5281/zenodo.25625559); public disclosure case `FINNGEN/ld_server#13`.
