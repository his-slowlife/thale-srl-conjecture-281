# Power calibration v2 — small-sample and shared-batch audit

**Status:** exploratory statistical calibration; completed 18 December 2026.  
**Protocol constraint:** PREREG v1.2, H1–H4, endpoints, sample-size rules, and decision rules are unchanged. These simulations cannot authorize expansion to four clones or replace blinded pilot variance estimation.

## Executive result

The original normal-reference mixed-model inference remains anti-conservative under the planning hierarchy. With three clones per background–genotype cell, 5,000 actual REML fits gave an **8.00% null rejection rate** and **92.00% coverage**. Four clones did not repair the normal approximation: the corresponding values were **8.10%** and **91.90%**.

The balanced clone-mean analysis with a Student t reference was calibrated near its nominal level. At three clones per cell, 10,000 simulations gave **5.10% null rejection** and **94.90% coverage** with 8 denominator df. At four clones, the values were **4.97%** and **95.03%** with 12 df. However, calibrated power for the homogeneous 20% reduction was **77.84%** for three clones and **90.23%** for four clones, rather than the original 85% normal-reference estimate for three clones.

These are planning simulations under specified normal variance components, not empirical guarantees or biological results.

## Design and estimand

The simulated hierarchy is:

`background → genotype → clone → differentiation batch → technical measurement`.

The balanced nested design has two backgrounds, two genotypes, three or four clones per background–genotype cell, two batches per clone, and two technical measurements per batch. The estimand is the frozen equal-weight average of the two background-specific genotype effects:

`beta_genotype + 0.5 × beta_genotype_by_background`.

The current mixed fit uses fixed genotype, background, and interaction, random clone intercepts, and batch-within-clone variance components with REML. Its p-values and intervals use the normal reference, as in the original `analysis/power_planning.py`.

The clone-level analysis averages batch and technical observations within each clone, fits the same fixed factorial model to the 12 or 16 independent clone means, and uses a t reference. For the balanced independent-clone design, the between-clone contrast has `4 × (clones_per_cell − 1)` denominator df: **8** for three clones and **12** for four. This is also the balanced Satterthwaite-equivalent inference for the between-clone mean-square contrast. Batch and technical variance contribute to the variance of clone means but do not create additional genetic replication.

The clone-level parametric bootstrap resamples the studentized equal-weight contrast under a fitted null satisfying a zero cross-background average. It uses 2,000 outer experiments and 499 inner bootstrap replicates. It is **not** a mixed-model bootstrap and is not applied to shared batches.

## Nested-design results

“Rejection” means the two-sided p < 0.05 for the average effect. Under the null it is a false-positive rate; under alternatives it is power. “Interaction rejection” is a false-positive rate in the null and homogeneous scenarios. Mixed-model summaries condition on converged valid fits; failure rates and boundary rates are retained in the JSON.

| Scenario | Design | Mixed normal N / valid | Normal rejection | Normal coverage | Clone t N | Clone rejection | Clone coverage | Clone interaction rejection |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Null | nested, 3 clones | 5,000 / 4,997 | 8.00% | 92.00% | 10,000 | 5.10% | 94.90% | 5.06% |
| Homogeneous 20% reduction | nested, 3 clones | 5,000 / 4,994 | 85.14% | 91.53% | 10,000 | 77.84% | 95.01% | 5.32% |
| 30% versus 10% reduction | nested, 3 clones | 5,000 / 4,991 | 87.60% | 91.91% | 10,000 | 80.05% | 95.19% | 34.40% |
| 40% reduction versus 0% | nested, 3 clones | 5,000 / 4,992 | 93.25% | 90.87% | 10,000 | 87.16% | 94.80% | 87.10% |
| 30% reduction versus 10% increase | nested, 3 clones | 5,000 / 4,995 | 46.41% | 92.05% | 10,000 | 36.58% | 95.14% | 78.33% |
| Null | nested, 4 clones | 5,000 / 4,999 | 8.10% | 91.90% | 10,000 | 4.97% | 95.03% | 4.51% |
| Homogeneous 20% reduction | nested, 4 clones | 5,000 / 4,999 | 94.18% | 93.30% | 10,000 | 90.23% | 95.04% | 5.02% |

For the three-clone null, the clone-level Monte Carlo SE is approximately 0.22 percentage points for both rejection and coverage. The observed 5.10% and 94.90% are therefore compatible with nominal 5%/95% targets. The four-clone null gives the same interpretation.

## Parametric-bootstrap sensitivity

| Scenario | Design | Outer × inner | Bootstrap rejection | Bootstrap interval coverage |
|---|---|---:|---:|---:|
| Null | nested, 3 clones | 2,000 × 499 | 5.10% | 94.30% |
| Homogeneous 20% reduction | nested, 3 clones | 2,000 × 499 | 74.60% | 94.70% |
| 30% versus 10% reduction | nested, 3 clones | 2,000 × 499 | 78.35% | 94.30% |
| 40% reduction versus 0% | nested, 3 clones | 2,000 × 499 | 84.95% | 93.95% |
| Sign reversal scenario | nested, 3 clones | 2,000 × 499 | 33.10% | 94.10% |
| Null | nested, 4 clones | 2,000 × 499 | 5.75% | 94.20% |
| Homogeneous 20% reduction | nested, 4 clones | 2,000 × 499 | 90.00% | 94.95% |

Bootstrap estimates include both outer Monte Carlo error and finite inner-resampling error. They are sensitivity results, not substitutes for the exact balanced t reference or a future mixed-model parametric bootstrap.

## Heterogeneity and sign reversal

A statistically significant average effect is not sufficient for a unified claim. Under the frozen rule, opposite background-specific directions preclude a unified cross-background conclusion regardless of the average.

| Scenario, three nested clones | Sign-reversal frequency | Material-heterogeneity frequency |
|---|---:|---:|
| Homogeneous 20% reduction | 2.94% | 12.78% |
| 30% versus 10% reduction | 15.64% | 59.70% |
| 40% reduction versus 0% | 50.48% | 97.83% |
| 30% reduction versus 10% increase | 82.42% | 94.58% |

These frequencies describe simulated scenarios. In particular, the 40%-versus-0 scenario has a zero true effect in one background, so sampling variation often changes the sign of that background-specific estimate. They reinforce the need to report both background-specific estimates and interaction rather than interpreting only the average.

## Shared-batch sensitivity

A separate scenario assigns the same two differentiation batches to all three clones within each background–genotype cell. This creates within-cell correlation and violates the independent nested-clone approximation.

| Method | Scenario | N / valid | Rejection | Coverage |
|---|---|---:|---:|---:|
| Crossed REML, normal reference | Null, shared batches | 2,000 / 1,997 | 9.61% | 90.39% |
| Naive independent-clone t | Null, shared batches | 10,000 | 16.96% | 83.04% |
| Crossed REML, normal reference | Homogeneous 20%, shared batches | 2,000 / 1,997 | 68.65% | 91.89% |
| Naive independent-clone t | Homogeneous 20%, shared batches | 10,000 | 81.81% | 82.62% |

The naive clone analysis is intentionally labeled invalid here. Shared or crossed batches must be represented explicitly in the laboratory metadata and statistical model. The balanced Satterthwaite equivalence and clone-level bootstrap are not claimed for this scenario. Even the crossed normal fit remains anti-conservative and needs finite-sample calibration.

## Consequences and remaining blockers

1. The original 85% estimate is retained as a historical normal-reference scenario, not final calibrated power.
2. Clone-level t inference is the only method in this package that approached nominal null rejection and 95% coverage under the balanced independent-clone hierarchy.
3. Four clones per cell produced 90.23% clone-level power under the same hypothetical variances, but this does **not** modify the frozen rule allowing expansion only after blinded variance review.
4. Final submission still requires blinded pilot variance estimates, actual missing/shared-batch structure, convergence and boundary reporting, and a locked analysis that reconciles the frozen normal-reference primary rule with clone-level sensitivity.
5. Kenward–Roger inference was **not run** in the Python environment. `run_lmerTest_validation.R`, a 48-row fixture, and the corresponding statsmodels output are supplied for external R/lmerTest/pbkrtest validation. No KR numerical result is claimed.
6. No simulation can establish empirical assay precision, biological effect size, or laboratory feasibility.

## Reproduction

```bash
python3 -m pip install -r analysis/power_calibration_v2/requirements.txt

# Example: one complete nested scenario.
python3 analysis/power_calibration_v2/calibrate_power.py \
  --scenario null --design nested_c3 --seed 10281 \
  --mixed-simulations 5000 --fast-simulations 10000 \
  --bootstrap-outer 2000 --bootstrap-inner 499 \
  --output-dir analysis/power_calibration_v2/results

# Validate all nine committed outputs and regenerate the summary/checksums.
python3 analysis/power_calibration_v2/validate_and_summarize.py

# External, not executed here:
Rscript analysis/power_calibration_v2/run_lmerTest_validation.R \
  analysis/power_calibration_v2/validation_fixture.csv \
  analysis/power_calibration_v2/validation_fixture_lmerTest.json
```

Exact per-scenario seeds, software versions, failure/boundary diagnostics, and output hashes are stored in `results/*.json` and `provenance.json`.
