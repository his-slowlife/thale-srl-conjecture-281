# Power sensitivity v3 — effect/variance grid and paired H3

**Run date:** 18 December 2026  
**Status:** completed exploratory statistical sensitivity analysis; no PREREG change  
**Scope:** H1/H2 homogeneous effects and a hypothetical paired 1-Hz/3-Hz H3 interaction

This package replaces a single optimistic planning point with **64 scenarios × 20,000 simulations**. It does not estimate real laboratory variances, activate the proposed statistical addendum, authorize four clones, or replace final-layout calibration.

## Methods

For H1/H2, clone and batch SDs vary together over **0.10, 0.15, 0.20, and 0.25** on the log scale. Technical SD remains **0.05**, with two batches per clone and two technical measurements per batch. The variance of an independent clone mean is:

`v = clone_SD² + batch_SD²/2 + technical_SD²/(2×2)`.

The four-cell equal-weight contrast and Student t inference are identical to calibration v2: df = **8** for three clones per cell and **12** for four. Effects are homogeneous across backgrounds and equal `−log(1 − reduction)` for 20%, 35%, and 50% reductions.

For H3, each differentiation batch is split into paired 1-Hz and 3-Hz fractions. The clone-level response is the mean within-batch **3-Hz minus 1-Hz** difference. Clone and batch intercepts cancel in this paired contrast. Independent clone-by-condition and batch-by-condition response SDs both vary over the same grid; technical SD remains 0.05. Thus:

`v_delta = 2×clone_response_SD² + 2×batch_response_SD²/2 + 2×technical_SD²/(2×2)`.

The H3 estimand is the equal-weight average of the two background-specific **genotype differences in stress response**. This is a marginal interaction-power analysis; Holm adjustment across the mechanistic family can only reduce family-wise rejection power.

## Calibration and numerical checks

Across the H1/H2 grid, null rejection ranged from **4.80% to 5.15%** and 95% interval coverage from **94.725% to 95.265%**. For paired H3, null rejection ranged from **4.885% to 5.165%** and coverage from **94.835% to 95.310%**.

Every simulated power estimate agreed with its noncentral-t reference within four Monte Carlo standard errors plus a 0.003 numerical tolerance. Effect, clone-count, and SD monotonicity were checked using theoretical values and Monte Carlo-aware tolerances. Exact seed sequences and full-precision results are in the two CSV tables; software versions, configuration, interpretation limits, and output hashes are in `provenance.json`.

## H1/H2 sensitivity

Entries are simulated rejection percentages under each homogeneous alternative.

| Reduction | Clone SD = batch SD | 3 clones, t(8) | 4 clones, t(12) |
|---|---:|---:|---:|
| 20% | 0.10 | 76.86% | 90.73% |
| 20% | 0.15 | 44.97% | 60.19% |
| 20% | 0.20 | 28.27% | 38.52% |
| 20% | 0.25 | 19.78% | 26.87% |
| 35% | 0.10 | 99.91% | 100.00% |
| 35% | 0.15 | 94.00% | 99.02% |
| 35% | 0.20 | 75.13% | 89.30% |
| 35% | 0.25 | 56.94% | 73.29% |
| 50% | 0.10 | 100.00% | 100.00% |
| 50% | 0.15 | 99.99% | 100.00% |
| 50% | 0.20 | 98.88% | 99.90% |
| 50% | 0.25 | 92.49% | 98.53% |

The 20% effect is adequately powered only near the original low-variance assumptions. At SD 0.15, three-clone power falls below 50%; at SD 0.20–0.25, even four clones do not approach 80%. Larger effects remain detectable over a wider variance range. The conjecture's larger reported RNA associations are not treated as guaranteed protein effects.

## Paired H3 interaction sensitivity

Entries are simulated rejection percentages for the equal-weight genotype-by-stress contrast. The grid value is both the clone-response and batch-response SD per condition, not a directly measured calcium phenotype variance.

| Stress-associated reduction | Response SD grid | 3 clones, t(8) | 4 clones, t(12) |
|---|---:|---:|---:|
| 20% | 0.10 | 48.74% | 63.70% |
| 20% | 0.15 | 25.88% | 35.01% |
| 20% | 0.20 | 16.60% | 22.31% |
| 20% | 0.25 | 12.55% | 15.43% |
| 35% | 0.10 | 95.76% | 99.39% |
| 35% | 0.15 | 70.05% | 85.10% |
| 35% | 0.20 | 46.87% | 61.68% |
| 35% | 0.25 | 32.73% | 44.87% |
| 50% | 0.10 | 99.995% | 100.00% |
| 50% | 0.15 | 97.73% | 99.79% |
| 50% | 0.20 | 85.52% | 95.39% |
| 50% | 0.25 | 68.43% | 83.29% |

Pairing removes clone and batch intercept variation, but it does **not** remove heterogeneity of the stress response. A 20% H3 interaction is underpowered throughout this grid. With response SD 0.20, a 35% interaction has only 46.87%/61.68% power; a 50% interaction reaches 85.52%/95.39%. H3 therefore remains a conditional stage requiring blinded response-variance estimates and a final paired-layout simulation.

## Interpretation limits

1. These are normal-component simulations on an assumed log scale, not empirical assay or calcium-response distributions.
2. The H3 grid specifies response heterogeneity; it is not interchangeable with the H1/H2 clone/batch intercept SD.
3. Shared plates, failed differentiations, unequal QC exclusions, capture failure, and nonspecific injury are not modeled here.
4. Background heterogeneity and sign reversal are covered in calibration v2, not replaced by these homogeneous-effect scenarios.
5. No result changes H1–H4, the 20% registered minimum effect, the three-to-four-clone rule, or the proposed addendum's activation requirements.
6. Actual blinded variances and the final batch/plate manifest remain mandatory before confirmatory unblinding.

## Reproduction

```bash
python3 -m pip install -r analysis/power_sensitivity_v3/requirements.txt
python3 analysis/power_sensitivity_v3/calibrate_sensitivity.py
```

The deterministic generator writes both complete CSV tables and SHA-256 provenance. Rerunning the validation rewrites those outputs byte-identically in the locked software environment.
