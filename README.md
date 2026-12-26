# ld_sign_audit

**Release-grade quality control (magnitude / sign layer / PSD) and sign-layer remediation for population-scale LD matrices.**

A released LD reference matrix can carry a *sign-layer* defect internal to the product: `r_cand[i,j] = s_i·s_j·r_true[i,j]` with a per-variant sign vector `s ∈ {−1,+1}ⁿ`. Magnitudes `|r|` are fully conserved, so every standard check that inspects magnitudes, allele labels, or `r²` passes — while every sign-dependent downstream operation (conditional z-residuals, conditional colocalization, haplotype-aware fine-mapping) is silently corrupted. This package detects, quantifies, and remediates that failure mode, and packages the checks into a staged **pre-release / at-release / post-release gate** suitable for release CI.

The motivating real-world case is a product-wide sign defect in FinnGen R12 `ld_matrix` (~11% of strong CD109 pairs and 19.47% across 44 pre-registered 500kb windows, magnitudes conserved at `corr=0.9988` to FinnGen's own SISu v4.2 panel, severe cross-chromosome non-PSD), disclosed as [`FINNGEN/ld_server#13`](https://github.com/FINNGEN/ld_server/issues/13).

---

## Why existing QC does not catch this

| Prior approach | Treats LD as | Misses |
|---|---|---|
| DENTIST (`T_d`) | correct; flags GWAS error / LD heterogeneity | a *pure sign* defect with conserved magnitude |
| SuSiE-rRSS kriging | correct; attributes z–LD discordance to GWAS | can misdiagnose a sign defect as GWAS allele flips |
| GBC `allele-check` | per-variant label alignment between two genotype batches | a *within-product* spatially clustered `s=−1` block |
| Eigen-projection repairs (`pecotmr::checkLd`, `susieR::rss_lambda_constructor`) | generic banded PSD loss | targeted sign-layer diagnosis and product-level gating |

## Install

```bash
pip install .            # from a clone of this repository
# runtime deps: numpy, scipy only
```

## Quick start (CLI)

```bash
ld-sign-audit \
  --cand candidate_chr6.npy \
  --ref-signed 1000G_EUR_chr6.npy \
  --label "MyLD R1 chr6" \
  --n-restarts 20 \
  --out qc_manifest.json \
  --report qc_report.md
```

Inputs are dense square matrices (`.npy`, or `.npz` with `--cand-key`/`--ref-key`), allele-strict matched and identically ordered. Outputs a versioned, timestamped manifest (`ld_sign_audit_qc_manifest/v1`) plus a human-readable Markdown report. `overall_pass=false` is designed to block a release pipeline.

## Quick start (Python)

```python
from ld_sign_audit import release_gate

manifest = release_gate(R_cand, R_ref_signed, thr=0.4, n_restarts=20, seed=0,
                        label="MyLD R1 chr6")
print(manifest["gate"]["overall_pass"], manifest["gate"]["remediation"])
```

## The three axes (proposed standard)

Prerequisite: allele-strict matching — `(A1,A2) ≡ (ref,alt)` orientation, strong pairs = `|r|≥0.4` in both matrices.

| Axis | Metric | Threshold | Reference requirement |
|---|---|---|---|
| **1 · magnitude conservation** | `corr(|r_cand|, |r_ref|)` and `median \|Δ\|` | ≥ 0.99 and ≤ 0.01 | unsigned same-ancestry reference permitted (e.g. SISu v4.2 `√r²`) |
| **2 · sign-layer consistency** | flip rate; post-`D R D` residual; spatially clustered `s=−1` blocks | ≤ 1%; ≤ 0.1%; none | **signed** reference required (1000G FIN/EUR, gnomAD FIN, …) |
| **3 · PSD validity** | `\|sum(λ<−10⁻⁶)\|/n` and `min eig` | ≤ 0.001 and ≥ −0.1 | candidate matrix alone |

Spectral recovery mandates **≥ 20 random restarts** (a single all-ones start drops recall to 53–89% in dense windows; multi-restart restores 97.96–100%).

> **Important:** `D R D` sign correction is a congruence transform — it preserves eigenvalues and **cannot** repair a non-PSD matrix. A failing Axis 3 requires a verified PSD same-ancestry reference or eigen-projection, not in-place flipping.

See [`docs/release_qc_sop.md`](docs/release_qc_sop.md) for the full staged SOP/checklist, failure-decision tree, and worked examples.

## Worked examples (real data, chr6 CD109 window, n=1,218)

| Candidate | Axis 1 | Axis 2 | Axis 3 | Gate |
|---|---|---|---|---|
| FinnGen R12 `ld_matrix` raw | corr 0.965 / Δ 0.017 **FAIL** | flip 11.16% **FAIL** | min eig −6.63 / density 0.043 **FAIL** | **FAIL** |
| R12 `D R D` sign-corrected | FAIL | flip 0.20% PASS | min eig −6.63 (spectrum invariant) **FAIL** | **FAIL** |
| 1000G EUR (PSD control) | PASS | PASS | PASS | **PASS** |

`examples/` contains a self-contained synthetic demonstration of the gate's discrimination (PSD control PASS; sign-defective product FAIL on Axis 2; the same product PASS after multi-restart sign repair — the full at-release recovery path on an otherwise-PSD product). The real-data table above additionally shows the R12 case where a `D R D`-corrected product still fails Axis 3 because sign correction preserves eigenvalues.

## CI integration

To make the Axis 1–3 gate a blocking pre-publication check in an LD release
pipeline, see [`docs/ci_integration.md`](docs/ci_integration.md) and the reusable
GitHub Actions workflow [`.github/workflows/release_gate.yml`](.github/workflows/release_gate.yml),
which fails the job when `overall_pass=false` and archives the versioned QC
manifest and report.

## Testing

```bash
pip install -e ".[dev]"
pytest tests/ -q
```

## Citation

If you use this tool or the acceptance framework, please cite the companion methods short paper (draft: *"Structural sign inconsistency in a population-scale in-sample LD matrix: a genome-wide audit and remediation framework"*), the archived release [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25625559.svg)](https://doi.org/10.5281/zenodo.25625559), and the disclosure case [`FINNGEN/ld_server#13`](https://github.com/FINNGEN/ld_server/issues/13). A `CITATION.cff` is included.

## Status & scope

The Axis 1–3 thresholds are a **proposed** standard — calibrated on two independent PSD skeletons (320 in-silico simulations) and shown discriminative against a second released product lineage (PolyFun UKBB British LD) — **not** an endorsed community norm pending external replication across products and ancestries. The tool audits the LD product itself and complements (does not replace) GWAS-side QC.

## License

MIT — see [LICENSE](LICENSE).
