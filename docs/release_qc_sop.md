# LD Reference Product Release-QC SOP & Checklist (v1.0, English)

**Audience**: maintainers of population-scale LD reference products (consortia, databases, pipelines).
**Tooling**: `ld_sign_audit` v1.1.0 (`release_gate`, `two_axis_qc`, `estimate_s`, `sign_correct_R`, `psd_diagnostics`, CLI).
**Real-world case**: [`FINNGEN/ld_server#13`](https://github.com/FINNGEN/ld_server/issues/13) (opened 2026-12-24T10:03:20Z).
**Status**: **proposed standard** — calibrated on two PSD skeletons (320 simulations) and discriminated against a second released product lineage; *not* an endorsed community norm (§7).

---

## 1. Why this checklist exists

LD reference matrices have a failure mode invisible to routine QC: a **product-internal sign-layer defect** (`r_cand[i,j] = s_i·s_j·r_true[i,j]`, spatially clustered `s=−1` blocks) with fully conserved magnitudes. Such a defect:

- passes standard allele-consistency checks (variant IDs and A1/A2 labels match the GWAS);
- can be misdiagnosed as GWAS allele flips by kriging checks that trust the LD;
- causes real FinnGen GWAS to fail in `susieR::susie_rss` ("estimated prior variance is unreasonably large").

**Structural root cause**: an official LD endpoint that is sign-blind by design (returns only `{d_prime, r2}`) coexists with a downloadable signed product that carries no sign-layer or PSD release check. Distributors that publish neither signed `r` nor an explicit per-variant orientation vector are silently exposed to the same failure mode.

## 2. Staged release gate

| Stage | Axes | Action | Blocking condition |
|---|---|---|---|
| **Pre-release** | Axis 1 (magnitude) + Axis 3 (PSD) | run on every submatrix scheduled for release | any axis fails → do not release |
| **At-release** | artefacts | publish signed `r` **or** an explicit per-variant orientation vector; attach an Axis 1–3 QC manifest; declare the ≥20-restart spectral protocol | missing signed/orientation artefact or manifest → do not release |
| **Post-release** | Axis 2 (sign layer) | monitor flip rate vs a signed reference; watch for clustered `s=−1` blocks | flip >1% / residual >0.1% / clustered block / z–LD contradiction → block release, start correction |

> **Orthogonality**: this audits the **LD product itself**; it complements GWAS-side QC (DENTIST, SuSiE-rRSS) and must never be "satisfied" by flipping GWAS z-scores — that inverts real effects.

## 3. Axis definitions and thresholds

Prerequisite: **allele-strict matching** — `(A1,A2) ≡ (ref,alt)`; strong pairs = `|r|≥0.4` in both matrices.

| Axis | Metric | Threshold | Reference | Calibration |
|---|---|---|---|---|
| **1 magnitude** | `corr(|r_cand|,|r_ref|)` ≥ 0.99 and `median \|Δ\|` ≤ 0.01 | both | unsigned same-ancestry permitted (e.g. SISu v4.2 `√r²`) | R12 vs SISu v4.2 = 0.9988 / 0.0025 |
| **2 sign layer** | flip ≤ 1%; post-correction residual ≤ 0.1%; no clustered `s=−1` block | all three | **signed** required (1000G FIN/EUR, gnomAD FIN) | 320 simulations on two PSD skeletons: FPR 0.00%; power 0.90/0.95 @1%, 1.00 @≥2% |
| **3 PSD** | `\|sum(λ<−10⁻⁶)\|/n` ≤ 0.001 and `min eig` ≥ −0.1 | both | candidate only | R12: 0.043/0.055/0.129 (negative-mass density |sum(λ<−10⁻⁶)|/n) and −6.63/−10.54/−23.31 (min eig); 1000G EUR: 0; PolyFun UKBB: 0.00013 |

**Protocol mandate**: ≥20 random restarts (single all-ones start: 53–89% recall in dense windows; multi-restart: 97.96–100%).
**Why quantitative Axis 3**: sparse/banded compression produces mild negative eigenvalues (Bercovich, Zabad & Gravel, bioRxiv 2025.09.16.676478); a strict zero-negative rule would penalise normal products.

## 4. CLI usage

```bash
ld-sign-audit --cand candidate.npy --ref-signed reference.npy \
  --label "MyLD R1 chr6" --n-restarts 20 --thr 0.4 \
  --out qc_manifest.json --report qc_report.md
```

Manifest schema `ld_sign_audit_qc_manifest/v1` keys: `axis1_magnitude`, `axis2_sign`, `axis3_psd`, `gate.{pre_release_axis1_and_axis3, post_release_axis2, min_restarts_met, overall_pass, remediation}`, plus `tool`, `version`, `generated_utc`.

## 5. Worked examples (real data)

chr6 CD109 window, n=1,218 allele-strict matched variants:

| Candidate | Axis 1 | Axis 2 | Axis 3 | Gate |
|---|---|---|---|---|
| FinnGen R12 `ld_matrix` raw | corr 0.965 / Δ 0.017 FAIL | flip 11.16% FAIL; residual 0.019% | min eig −6.63 / density 0.043 FAIL | **FAIL** |
| R12 `D R D` sign-corrected | FAIL | flip 0.20% PASS; residual 0.06% | min eig −6.63 invariant FAIL | **FAIL** |
| 1000G EUR control | PASS | PASS | PASS | **PASS** |

The middle row is the key demonstration: sign correction restores Axis 2 but leaves the spectrum untouched, proving in-place flipping cannot certify a product.

## 6. Failure decision tree

```
overall_pass = false
├── Axis 2 FAIL (flip >1% or clustered s=−1 block)
│     → inspect allele/haplotype orientation consistency in the LD pipeline;
│       correct the product or publish a verified per-variant sign vector;
│       do NOT certify a D R D-flipped matrix (Axis 3 may still fail)
└── Axis 3 FAIL (non-PSD)
      → substitute a verified PSD same-ancestry reference, or eigen-project:
        pecotmr::checkLd(method="eigenfix") / susieR::rss_lambda_constructor
      → re-run the full Axis 1–3 gate after repair
```

**Responsible disclosure** (for users who find a defect): organisation-wide priority search → timestamped issue with allele-strict matched-pair tables and a reproducible script → explicit offer to coordinate disclosure timing → keep the maintainer-response record. Case: `FINNGEN/ld_server#13`.

## 7. Boundaries

1. **Proposed, not endorsed**: thresholds await external replication across products and ancestries.
2. **Sampling**: genome-wide aggregate rates come from a pre-registered 44-window sample (~22 Mb, ~0.7% of the genome; rule-generated, no locus selection).
3. **Category**: targets *within-product* clustered `s=−1` orientation blocks; distinct from GBC `allele-check` (label alignment between batches), MRCIEU client-side reordering (`ieugwasr#32`, `TwoSampleMR#420`), DENTIST/SuSiE-rRSS (GWAS-side error), and generic banded PSD loss.
4. **Does not replace**: GWAS-side QC, phasing, or individual-level genotype verification.

## 8. References

- Companion short paper: *"Structural sign inconsistency in a population-scale in-sample LD matrix: a genome-wide audit and remediation framework"* (Draft v18; EJHG Article format conversion 2026-12-25).
- Chen et al., *Nat Commun* 2021;12:7117 (DENTIST); Zou et al., *PLoS Genet* 2022;18:e1010299 (SuSiE-rRSS); Zhang et al., *Genome Biol* 2023;24:76 (GBC allele-check); Bercovich, Zabad & Gravel, *bioRxiv* 2025.09.16.676478.
- Disclosure case: [`FINNGEN/ld_server#13`](https://github.com/FINNGEN/ld_server/issues/13).
