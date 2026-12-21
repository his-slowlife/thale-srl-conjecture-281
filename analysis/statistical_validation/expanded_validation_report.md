# Expanded Pre-Host R/lmerTest Kenward–Roger Validation & Calibration

**Status:** pre-host computational calibration (`pre_host_computational_calibration_not_host_approved_final_layout`). **Not host-approved final-layout calibration.** Does not alter archived PREREG v1.2 or activate the proposed statistical addendum.

**Environment:** R 4.5.0, `lme4` 1.1-37, `lmerTest` 3.1-3, `pbkrtest` 0.5.4, `jsonlite` 1.9.1.
**Reproduction script:** [`run_expanded_kr_validation.R`](run_expanded_kr_validation.R) (not rerun in GitHub Actions CI because R is not installed in CI; committed outputs are hash-checked in `analysis/consistency_tests.py`).

## 1. Boundary and edge-case fixtures (8 synthetic fixtures)

Full table: [`expanded_fixtures_results.csv`](expanded_fixtures_results.csv)

| Fixture | Rows / Clones | Singular | Normal p | Satterthwaite df / p | Kenward–Roger df / p | Key observation |
|---|---:|---|---:|---:|---:|---|
| `F1_balanced_baseline` | 48 / 12 | No | 0.0472 | 8.000 / 0.0824 | 8.000 / 0.0824 | Normal p < 0.05 while exact small-sample df = 8 gives p = 0.0824 |
| `F2_singular_zero_batch_var` | 48 / 12 | No | 0.000282 | 8.000 / 0.00667 | 8.000 / 0.00667 | Zero batch variance preserves df = 8 |
| `F3_singular_zero_clone_var` | 48 / 12 | **Yes** | 3.40e-7 | **20.000** / 5.46e-5 | **8.000** / 0.000930 | **Under singular clone variance, Satterthwaite inflates df to 20 while Kenward–Roger stays protected at df = 8** |
| `F4_unbalanced_clones_3_3_3_2` | 44 / 11 | No | 0.3559 | 7.000 / 0.3866 | 7.000 / 0.3866 | Unbalanced clone count drops KR df cleanly from 8 to 7 |
| `F5_missing_technical_wells` | 44 / 12 | No | 0.00144 | 7.967 / 0.0129 | 8.000 / 0.0129 | 4 dropped technical wells keep KR df ≈ 8.00 |
| `F6a_shared_batch_naive_nested` | 48 / 12 | No | 0.1930 | 8.000 / 0.2292 | 8.000 / 0.2292 | Cross-genotype balanced shared batch (orthogonal to genotype) |
| `F6b_shared_batch_crossed_model` | 48 / 12 | No | 0.1930 | 8.000 / 0.2292 | 8.000 / 0.2292 | Identical estimate/df when shared batch is balanced across genotypes |
| `F7_paired_H3_within_batch_diff` | 24 / 12 | No | 0.0169 | 8.000 / 0.0439 | 8.000 / 0.0439 | Paired 3 Hz − 1 Hz within-batch difference gives KR df = 8 |

## 2. Pre-host Monte Carlo Type-I error and power calibration (400 REML+KR fits/scenario)

Full table: [`expanded_kr_calibration.csv`](expanded_kr_calibration.csv); machine-readable summary: [`expanded_validation_summary.json`](expanded_validation_summary.json).

*Note on effect scale:* `effect = 0.20` below is a **0.20-unit additive shift** (corresponding to ~18.1% reduction on a natural-log scale, slightly smaller than `-ln(0.80) = 0.2231` used for a 20% multiplicative reduction in `power_calibration_v2`).

| Scenario | Clones | Effect | SD (clone/batch) | Singular rate | Median KR df | KR reject rate (95% CI) | Satt reject | Normal reject |
|---|---|---:|---|---:|---:|---:|---:|---:|
| `H1_c3_null_sd010` | 3-3-3-3 | 0.00 | 0.10 / 0.10 | 0.0700 | 8 | 0.0675 (0.0468–0.0964) | 0.0725 | **0.1075** |
| `H1_c3_eff020_sd010` | 3-3-3-3 | 0.20 | 0.10 / 0.10 | 0.0550 | 8 | 0.6850 (0.6379–0.7286) | 0.6850 | 0.7975 |
| `H1_c3_eff020_sd020` | 3-3-3-3 | 0.20 | 0.20 / 0.20 | 0.0500 | 8 | 0.2275 (0.1891–0.2711) | 0.2350 | 0.3500 |
| `H1_c4_null_sd010` | 4-4-4-4 | 0.00 | 0.10 / 0.10 | 0.0325 | 12 | 0.0550 (0.0366–0.0819) | 0.0550 | 0.0675 |
| `H1_c4_eff020_sd010` | 4-4-4-4 | 0.20 | 0.10 / 0.10 | 0.0500 | 12 | 0.8375 (0.7982–0.8704) | 0.8375 | 0.8650 |
| `H1_c3_unbalanced_null` | 3-3-3-2 | 0.00 | 0.10 / 0.10 | 0.1175 | 7 | 0.0750 (0.0530–0.1050) | 0.0800 | **0.1150** |
| `H1_c3_shared_batch_naive_null` | 3-3-3-3 | 0.00 | 0.10 / 0.10 | 0.2050 | 8 | 0.0350 (0.0210–0.0579) | 0.0375 | 0.0625 |
| `H3_paired_c3_null_sd010` | 3-3-3-3 | 0.00 | 0.10 / 0.10 | 0.0650 | 8 | 0.0475 (0.0306–0.0730) | 0.0475 | 0.0825 |
| `H3_paired_c3_eff020_sd010` | 3-3-3-3 | 0.20 | 0.10 / 0.10 | 0.0525 | 8 | 0.6950 (0.6482–0.7381) | 0.6950 | 0.7925 |
| `H3_paired_c4_eff020_sd010` | 4-4-4-4 | 0.20 | 0.10 / 0.10 | 0.0225 | 12 | 0.8625 (0.8253–0.8928) | 0.8625 | 0.9000 |

### Methodological takeaways

1. **Kenward–Roger protects against singular clone-variance df inflation.** Under `F3_singular_zero_clone_var`, Satterthwaite inflates denominator df to 20 while KR remains at 8. This supports locking either clone-level `t` inference (as proposed in `protocol/statistical_analysis_addendum_v1_0.md`) or Kenward–Roger df, never normal-reference Wald tests (which reject 10.75%–11.50% under the 3-clone null).
2. **Crossed vs within-cell shared batches behave oppositely.** In `H1_c3_shared_batch_naive_null`, batches were shared symmetrically across both genotypes within each background (a randomized block design), so the batch effect cancels from the genotype contrast and the naive nested model is conservative (0.035). By contrast, when clones of the *same* genotype share a batch (confounded within-cell batching, tested in `power_calibration_v2`), naive inference is severely anti-conservative (0.1696). Prospective batch randomization in `protocol/batch_manifest_template.csv` is therefore critical.
3. **Still required before confirmatory unblinding:** actual host clone/batch/plate layout, blinded pilot variance estimates, final-layout simulation under the host layout, and written PI + biostatistician approval.
