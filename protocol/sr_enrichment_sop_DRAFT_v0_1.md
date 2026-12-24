# SR-Enriched Fraction Proteomics SOP (DRAFT v0.1)

> **Status: DRAFT v0.1 — pending proteomics facility, host-lab PI, and independent biostatistician sign-off.**
>
> This is an operational skeleton created to unblock the proposed `H2` primary estimand (`fmol SRL-932 / µg total protein` in the same SR-enriched fraction, defined in [`protocol/h2_primary_estimand_addendum_v1_0.md`](h2_primary_estimand_addendum_v1_0.md)). All centrifugation speeds, buffer volumes, detergent concentrations, yields, and QC acceptance cutoffs are explicitly marked **`TBD`** and must be established empirically with the host proteomics facility during **Stage 0** before confirmatory lock. No unverified laboratory parameters or vendor prices are assumed here.

---

## 1. Purpose and Scope

- **Estimand served:** Primary `H2` readout = `fmol SRL-932 / µg total protein` measured in the **same SR-enriched (sarcoplasmic reticulum / microsomal) membrane fraction** per clone/batch, with key secondary readout `SRL-857 / (SRL-932 + SRL-857)` (intact or middle-down MS / qualified protease assay per [`protocol/proteoform_assay_feasibility_v1_0.md`](proteoform_assay_feasibility_v1_0.md)).
- **Why an explicit SOP is required:** Because `H2` normalizes `SRL-932` molar abundance to total protein inside the SR-enriched pellet, prep-to-prep differences in fractionation efficiency, luminal leakage, or non-SR contamination could bias the denominator or create genotype-dependent extraction artifacts.

---

## 2. Candidate Fractionation Workflows (Select One in Stage 0)

The host lab and proteomics core will benchmark and lock **one** primary fractionation route during Stage 0 using unedited reference hiPSC-CMs:

| Option | Method Overview | Key Parameters to Lock in Stage 0 | Pros / Risks |
|---|---|---|---|
| **Option A (Primary candidate)** | **Differential centrifugation (crude SR / microsomal pellet):** hypotonic or isotonic homogenization in protease/phosphatase-inhibited buffer → low-speed nuclear/debris spin → intermediate mitochondrial spin → high-speed ultracentrifugation pellet (microsomal / SR-enriched fraction). | Cell input (`TBD`), lysis buffer & protease inhibitors (`TBD`), homogenization stroke count/method (`TBD`), spin speeds (`×g`) and times (`TBD`), wash step (`TBD`), solubilization detergent (`TBD`). | Standard, scalable across blinded clone batches; requires rigorous mitochondrial/sarcolemmal contamination QC. |
| **Option B (Backup)** | **Sucrose density-gradient subfractionation** of the crude microsomal pellet (light vs heavy SR). | Gradient step densities (`TBD`), rotor/time (`TBD`), fraction collection window (`TBD`). | Higher SR purity, but lower yield and higher inter-prep variability / throughput burden on hiPSC-CMs. |
| **Option C (Backup)** | **Validated commercial ER/SR membrane enrichment kit** compatible with downstream LC-MS (detergent-cleanable). | Kit identity (`TBD`), input cell mass (`TBD`), MS-compatibility cleanup (`TBD`). | Potentially lower operator CV; requires verification that luminal soluble proteins (`SRL`, `CASQ2`) are retained inside intact vesicles rather than lost to supernatant. |

**Mandatory paired aliquots collected from every sample:**
1. **Whole-cell lysate (WCL) backup aliquot** taken immediately after homogenization (prior to differential spins) for total-lysate sensitivity analysis and mass-balance accounting.
2. **Post-microsomal supernatant (S-cytosol)** retained for every Stage 0 prep (and subset of Stage 1/2 preps, `TBD`) to verify luminal `SRL` retention.
3. **Final SR-enriched pellet** resuspended in MS-compatible solubilization buffer (`TBD`), split for: (a) total protein assay (`BCA` or `TBD` detergent-compatible assay, in technical duplicate), (b) enrichment/contamination marker QC, and (c) `SRL-932` / `SRL-857` LC-MS quantification.

---

## 3. Orthogonal Enrichment & Contamination Marker Panel

Every Stage 0 qualification prep — and blinded QC monitoring across Stage 1/2 batches — must quantify SR enrichment relative to whole-cell lysate (`SR / WCL` ratio) alongside off-target organelle contamination markers (via targeted PRM-MS or quantitative Western blot; exact modality `TBD`):

| Compartment | Recommended Markers | QC Role | Stage 0 Target / Acceptance Cutoff |
|---|---|---|---|
| **SR / ER membrane & lumen (target)** | `SERCA2a (ATP2A2)`, `RYR2`, `CASQ2`, `PLN`, `CANX` | Confirm membrane (`SERCA2a`, `RYR2`, `PLN`, `CANX`) **and** luminal (`CASQ2`) enrichment; `CASQ2` specifically guards against vesicle rupture and luminal protein leakage. | `TBD` fold-enrichment over WCL; `TBD` max CV across replicates |
| **Cytosol (depletion control)** | `GAPDH`, `ACTB` | Verify removal of soluble cytosolic bulk protein from the pellet denominator. | `TBD` max residual fraction vs WCL |
| **Mitochondria (contamination control)** | `TOMM20`, `VDAC1`, `CS` (citrate synthase) | Detect mitochondrial co-pelleting (major risk in hiPSC-CMs). | `TBD` max enrichment ratio vs WCL |
| **Nucleus (contamination control)** | `LMNA`, `H3` (Histone H3) | Verify complete removal of nuclei/chromatin in low-speed spin. | `TBD` max residual fraction vs WCL |
| **Sarcolemma / Plasma membrane** | `ATP1A1` (Na⁺/K⁺-ATPase) | Track plasma membrane co-fractionation and batch consistency. | `TBD` max CV / ratio |

---

## 4. SRL-932 Recovery, Mass-Balance & Matrix Controls

1. **Heavy internal standard placement:**
   - For tryptic/targeted `SRL-932` quantification (e.g., locked anchor `AEEPEEGHQGR` and junction peptide `ESPIIVAQEETEDANEEAPLR`), spike heavy stable-isotope-labeled (SIL) peptide or intact recombinant `SRL-932` standard (`TBD` spike stage: pre-digestion vs pre-solubilization) at known molar amounts across a multipoint calibration curve in SR-enriched matrix (`TBD` concentration range).
   - Explicitly document recovery (%) of spiked standard in SR-enriched matrix vs neat buffer (`TBD` acceptance window).
2. **Supernatant vs pellet mass-balance check (Stage 0 mandatory):**
   - Quantify `SRL-932` (and `CASQ2`) in WCL, intermediate pellets, high-speed supernatant, and final SR-enriched pellet across both `INS` and `DEL` genotypes (when available in Stage 1 pilot) to rule out genotype-dependent extraction loss or selective vesicle leakage.
3. **Carryover, blank, and negative-control gates:**
   - Directly address the synthetic LC-MS robustness failure mode documented in [`analysis/prehost_design/lcms/lcms_robustness_summary.json`](../analysis/prehost_design/lcms/lcms_robustness_summary.json): require solvent blanks after high standards, matrix-matched negative controls, and explicit false-positive / carryover limits (`TBD`) before locking the SOP.
4. **Total-lysate paired sensitivity control:**
   - Retain the paired WCL aliquot for every confirmatory clone/batch so that any `H2` effect observed in the SR-enriched fraction can be cross-checked against total-lysate `SRL-932` (ruling out fractionation artifacts).

---

## 5. Inter-Prep Variation, Blinding, and Batching Plan

- **Metadata & randomization:** All fractionations must be logged in [`protocol/batch_manifest_template.csv`](batch_manifest_template.csv) using `genotype_blinded_code`, `batch_id`, `shared_batch_group`, `operator_code`, `randomization_block`, and `processing_order`.
- **Balanced batching:** Every fractionation batch must balance `INS/INS`, `INS/DEL`, and `DEL/DEL` (Stage 1) or paired edited/unedited isogenic clones from the same genetic background (Stage 2) within the same `shared_batch_group` and single operator session.
- **Operator blinding:** Personnel performing homogenization, ultracentrifugation, BCA protein assay, and LC-MS injection must remain blinded to genotype until database lock.
- **Inter-prep reproducibility targets (Stage 0 qualification):**
  - Intra-prep technical CV (protein assay + LC-MS injection): `TBD` (to be set prior to Stage 0 lock).
  - Inter-prep biological/fractionation CV on split aliquots of the same hiPSC-CM pool: `TBD` (to be set prior to Stage 0 lock).
  - Cross-batch QC pool (pooled reference SR-enriched extract injected across every LC-MS run): `TBD` drift tolerance.

---

## 6. Pre-Lock Sign-Off Checklist (Required Before Confirmatory Stage 1/2)

| Requirement | Responsible Party | Status |
|---|---|---|
| Fractionation workflow (Option A / B / C) selected & locked with exact buffer/spin/detergent parameters | Host-lab PI + Proteomics Facility | **Pending (Stage 0)** |
| Marker panel enrichment/depletion cutoffs (`SERCA2a`, `CASQ2`, `GAPDH`, `TOMM20`, `LMNA`, `ATP1A1`) locked | Proteomics Facility + Host-lab PI | **Pending (Stage 0)** |
| `SRL-932` LoD / LoQ, matrix recovery, blank/carryover, and supernatant mass-balance report generated | Proteomics Facility | **Pending (Stage 0)** |
| Inter-prep CV and blinded batching variance incorporated into final-layout power check | Independent Biostatistician | **Pending (Stage 0)** |
| SOP promoted from `DRAFT v0.1` to frozen `v1.0` with SHA-256 recorded in [`h2_primary_estimand_addendum_v1_0.md`](h2_primary_estimand_addendum_v1_0.md) | Host-lab PI | **Pending** |
