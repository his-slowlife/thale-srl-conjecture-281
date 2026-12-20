# Statistical Analysis Addendum v1.0 — prospective draft

**Date:** 18 December 2026  
**Status:** **PROPOSED — NOT ACTIVE; prospective approval required before confirmatory unblinding**  
**Active plan:** modular `2.0-pre-host`, summarized in `protocol/study.yml`  
**Archived baseline:** [PREREG v1.2](../paper/archive/preregistered_protocol_v1.2.md), preserved at Git blob SHA-1 `c7109b913c9294ac8b27ae7d123817f64ae1dd32`  
**Evidence used for this proposal:** computational calibration only; no confirmatory biological outcome was inspected.

## 1. Regulatory relationship and activation

This addendum is a prospective module of the active pre-host plan and leaves the archived v1.2 bytes unchanged. It becomes effective only after all of the following are complete:

1. written approval by the responsible PI and an independent biostatistician;
2. a dated public or immutable repository timestamp before genotype-linked confirmatory outcomes are unblinded;
3. a frozen batch/plate manifest and documented randomization;
4. a blinded variance review recorded without background- or genotype-specific effect estimates.

Until then, this document is a draft, not authorization to switch tests after seeing results. If the addendum is not activated before unblinding, the original normal-reference analysis and its demonstrated calibration limitation must both be reported; the clone-level result may not be substituted silently.

H1–H4, the primary molecular endpoint, effect scale, minimum clear effect, multiplicity families, and biological interpretation rules are not changed.

## 2. Unchanged estimand and replication unit

The primary estimand remains the equal-weight arithmetic mean of the two background-specific INS/INS-versus-DEL/DEL effects on the log scale:

`beta_genotype + 0.5 × beta_genotype_by_background`.

The independent genetic replication unit is the independently edited clone within a donor background. Differentiation batches and technical measurements improve within-clone precision but are not additional genetic replicates.

For each clone, compute an equally weighted summary on the analysis scale: first average technical measurements within each batch, then average the clone's batch summaries. Neither observed precision nor outcome may determine the weights. The same fixed factorial model is then fitted to clone summaries with fixed genotype, donor background, and genotype-by-background interaction.

## 3. Proposed confirmatory primary inference

The proposed primary test is a two-sided Student t test of the frozen contrast from the clone-level factorial model, with a two-sided 95% t interval and α = 0.05.

- With complete balanced data and three clones per background–genotype cell, residual denominator df = **8**.
- With complete balanced data and four clones per cell, denominator df = **12**.
- With unequal clone counts caused by prespecified QC exclusions, use the actual full-rank clone-level design matrix and residual df = `number of included independent clones − 4`; do not claim df 8 or 12 automatically.
- Fewer than three valid independent clones in any cell, a rank-deficient factorial design, or a confounded batch structure makes the primary confirmatory result **not evaluable/inconclusive**, not negative.

The original measurement-level REML mixed model with normal-reference p-values is demoted to a sensitivity analysis if this addendum is activated. Calibration v2 found 8.00% null rejection and 92.00% coverage for that normal-reference method at three clones, versus 5.10% and 94.90% for balanced clone-level t(8). These simulation results motivate the proposal but are not empirical evidence from the experiment.

## 4. Effect interpretation and sensitivity analyses

The primary p-value is never interpreted without the effect estimate and interval.

- Predicted-direction support requires the registered molecular evidence and a primary interval excluding zero in the predicted direction.
- Refutation requires the primary interval to exclude the registered minimum 20% reduction under adequately validated assays. Non-significance alone is not refutation.
- Background-specific estimates and the genotype-by-background interaction are always reported. Opposite background-specific directions preclude a unified cross-background claim regardless of the average effect. The existing material-heterogeneity rule remains unchanged.
- Discordance affecting refutation is inconclusive, as required by the parent protocol.

Mandatory sensitivity analyses, none of which may replace the primary test because of a preferred result:

1. the original measurement-level nested REML model with normal-reference output and convergence/boundary diagnostics;
2. leave-one-clone-out analyses within each background and for the equal-weight contrast;
3. clone-level HC3 or another prespecified heteroscedasticity/robustness check if residual diagnostics indicate unequal variances;
4. the clone-level studentized parametric bootstrap as a secondary finite-resampling check;
5. Kenward–Roger and general Satterthwaite mixed-model inference only after external implementation validation on the actual design.

A single-fixture R/lmerTest run is an implementation check, not calibration. If KR is used later, null rejection, coverage, convergence, and power must be evaluated in thousands of simulations of the final design before it can support a confirmatory claim.

## 5. Batch, plate, and randomization lock

The default design is independent differentiation batches nested within clone. The existing within-cell shared-batch simulation is a stress test, not a representation of the eventual laboratory layout.

Before activation, the laboratory must freeze `batch_manifest.csv` from the supplied template. Each record maps a clone to its differentiation date, batch, plate, shared-batch group, technical wells, inclusion status, and exclusion reason. Genotype fields may remain coded for blinding, but the mapping must be complete and immutable.

Randomization must:

- prevent genotype or donor background from being confounded with plate, differentiation day, operator, or assay run;
- distribute clone positions and processing order within documented stratified blocks where feasible;
- preserve coded genotype labels during acquisition and primary computational preparation;
- record all deviations before outcome unblinding.

Any sharing of a batch, plate, differentiation day, or assay run across clones triggers a contrast-specific review:

1. within-cell sharing cannot be analyzed with naive independent-clone inference; calibration v2 produced 16.96% null rejection for that misuse;
2. balanced sharing across genotypes or backgrounds may cancel in a particular contrast, but cancellation must be demonstrated algebraically and by simulation of the exact layout rather than assumed;
3. unequal sharing, missing batches, or partial crossing requires a model representing the actual variance structure and prospective calibration;
4. if the actual structure is not identifiable or calibrated, the corresponding confirmatory result is inconclusive.

The analysis may not choose between nested and shared/crossed models by inspecting which gives a smaller p-value.

## 6. Blinded choice of three versus four clones

The initial minimum remains three independent clones per cell. The maximum remains four after blinded variance review.

The review uses coded cell labels and only within-cell clone-level residuals, assay QC, convergence, and missing/shared-batch structure. It must not expose cell means, background-specific effects, genotype effects, interaction, or outcome direction.

The prospective decision rule is:

1. Estimate the clone-summary residual variance from coded within-cell residuals and lock the estimate with its software, metadata hash, date, and reviewer signatures.
2. Using the registered 20% minimum effect and the final batch layout, simulate the clone-level primary test with 10,000 datasets for three and four clones per cell.
3. Retain three clones if estimated power is at least 80% and the calibration QC below is met.
4. Expand to four clones if estimated power is below 80% with three and the four-clone simulation reaches at least 80%, subject to feasible independent editing and the same calibration QC.
5. For the selected design, a matched set of 10,000 null simulations must produce rejection between **4.5% and 5.5%** and 95% interval coverage between **94.5% and 95.5%**, with Monte Carlo errors reported. Failure of this simulation QC blocks confirmatory use even if estimated power reaches 80%.
6. If acceptable power cannot be reached within four clones, report the experiment as underpowered or inconclusive; do not exceed the cap or change the minimum effect to obtain a favorable result.
7. A failed or uninterpretable variance review blocks a confirmatory readiness claim. It does not authorize outcome-driven expansion.

Calibration v2 provides scenario context only: under the original hypothetical variances, clone-level power was 77.84% with three clones and 90.23% with four. Those values cannot replace the blinded experimental variance estimate.

## 7. Missing data, QC, and reporting

No outcome imputation is allowed in the primary analysis. Exclusions follow prespecified assay, identity, structural-editing, differentiation, capture, viability, and nonspecific-injury QC. All excluded clones and batches remain in the manifest with reasons.

The locked report must include the clone-level dataset, design matrix, df, contrast estimate, SE, t statistic, p-value, interval, background-specific results, interaction, residual diagnostics, sensitivity results, and the complete batch manifest. Null, negative, and inconclusive outcomes receive equal reporting.

## 8. Activation record

| Required field | Value |
|---|---|
| PI name and written approval | Pending |
| Independent biostatistician and written approval | Pending |
| Final batch/plate manifest SHA-256 | Pending |
| Blinded variance-review report SHA-256 | Pending |
| Final-layout simulation report SHA-256 | Pending |
| Approval date before unblinding | Pending |
| Immutable public timestamp | Pending |

Until every field is complete, this addendum remains **PROPOSED — NOT ACTIVE**.
