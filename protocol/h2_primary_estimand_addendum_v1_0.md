# H2 Primary Estimand Addendum v1.0 — prospective baseline

**Date:** 24 December 2026  
**Status:** `proposed_owner_selected_pending_pi_and_stage0` — **PROPOSED, NOT ACTIVE.** On 24 December 2026 Sergio (project owner) selected the single-primary baseline in this document (Option 1 of the 24 December 2026 H2 audit) as the pre-host working baseline. It is **not** signed off by a host-laboratory PI, **not** reviewed by the proteomics facility or an independent biostatistician, and **not** a confirmatory lock. Activation requires written approval by the host PI, the proteomics facility and an independent biostatistician, Stage 0 proteomics validation (including 932 LoQ and SR-enrichment recovery), and an immutable public timestamp before confirmatory unblinding.  
**Active plan:** modular `2.0-pre-host`, summarized in [`study.yml`](study.yml). The active `primary_endpoint.name` in `study.yml` is left unchanged until that approval.  
**Archived baseline:** [`paper/archive/preregistered_protocol_v1.2.md`](../paper/archive/preregistered_protocol_v1.2.md), preserved unchanged at Git blob SHA-1 `c7109b913c9294ac8b27ae7d123817f64ae1dd32`. This addendum does not modify the archived v1.2 bytes, H1–H4, the equal-weight background estimand, the log scale, the 20% minimum clear effect, or the interpretation rules.

## 1. Purpose

The machine-readable plan names the primary endpoint "Orthogonally confirmed full-length long SRL abundance normalized to total SRL" ([`study.yml`](study.yml), `primary_endpoint.name`). That label has been present in `protocol/study.yml` since its first commit (`678e4bc`) and took its current wording in v1.1 (`61190e5`). "Total SRL" has no approved operational definition. The phrase does not appear in archived v1.2; the only use of "total SRL" in archived v1.2 (v1.2 line 82) refers to transcripts measured by digital PCR, not to protein.

Three candidate protein readouts were in circulation:

| Candidate | Where it appears | Main limitation |
|---|---|---|
| `932 / total SRL` | `study.yml` primary-endpoint name | "total SRL" undefined; on the RNA level the 473-aa short-isoform transcript dominates (GTEx v10 left ventricle 116.17 vs 3.39 TPM for the long transcript), so a protein total would be poorly interpretable |
| `fmol_SRL_932 / µg total protein` in the SR-enriched fraction | `study.yml` `operational_clarifications.proposed_primary_readout` (`proposed_not_active`) | depends on SR-enrichment recovery, calibrator accuracy and loading |
| `857/(932+857)` | [`proteoform_assay_feasibility_v1_0.md`](proteoform_assay_feasibility_v1_0.md) primary-candidate modality; RFQ P1 gate | depends on the least validated measurement (857) and on 932/857 response factors; moves opposite to a "reduction" rule |

This addendum records the owner-selected prospective baseline that resolves the choice, pending the approvals above.

## 2. Prospective baseline hierarchy (Option 1: single primary)

1. **Primary readout — absolute intact SRL-932.**
   `fmol_SRL_932 / microgram_total_protein_in_the_same_assayed_SR_enriched_fraction`,
   using haplotype-matched calibrators (matched to the donor haplotype at residues 294 and 296). Intactness of the quantified 932-aa species is confirmed by a separate intact or size-resolved analysis. If that confirmation fails, the protein endpoint is not evaluable; RNA is not substituted.  
   *Question answered:* whether INS/INS reduces the amount of intact full-length 932-aa sarcalumenin per unit protein in the assayed fraction, relative to DEL/DEL.
2. **Key secondary readout — within-long-form `932/(932+857)`**, from deconvoluted intact or middle-down spectra after deglycosylation, with response-factor correction reported. `857/(932+857)` is reported alongside for continuity with the feasibility module and the RFQ P1 gate (the two sum to 1).  
   *Question answered:* whether INS/INS shifts long-form protein from the full-length route toward the 857-aa upstream-splice product.
3. **Molecular secondary family** (Holm procedure as in `study.yml`): direct 857-aa junction detection if the P0a/P0b pilots pass; 486-aa product search; registered RNA outcomes.
4. **Sensitivity analyses:** `932/(932+857+486+473)`, only if the 473-aa and 486-aa products are independently quantified, labelled sensitivity; cTnT cardiomyocyte-abundance adjustment (SERCA2a is not a denominator, because its abundance is itself downstream in the causal chain); ratios involving the 473-aa short isoform; the four-assay subtraction estimate of 857, labelled inference.
5. **Not permitted as confirmatory:** `total SRL − 932` (which equals `857 + 486 + 473`, not 857), and any post hoc choice among readouts.

**Why single primary rather than co-primary.** The absolute intact SRL-932 readout is operationally defined today and does not depend on quantifying 857, the least validated measurement, so an unvalidated 857 assay cannot by itself make the primary endpoint not evaluable. SRL-857 remains required for the full mechanistic conclusion (Section 3). A co-primary conjunction rule would change multiplicity and power and was not selected.

## 3. Interpretation

Molecular support for H2 requires concordant intact 932-aa reduction, direct 857-aa evidence, and consistent RNA changes across backgrounds (unchanged from archived v1.2, line 130). A reduction in the primary readout without direct 857-aa evidence is reported as reduced full-length 932-aa protein without demonstrated rerouting, not as full H2 support.

## 4. Conditions before lock

Stage 0 proteomics gates P0a, P0b and P1–P5 as defined in [`proteoform_assay_feasibility_v1_0.md`](proteoform_assay_feasibility_v1_0.md) and [`grant/proteomics_pilot_RFQ_v1_0.md`](../grant/proteomics_pilot_RFQ_v1_0.md), plus checks specific to the primary readout: 932 calibration-curve linearity, weighting, LoQ and back-calculation accuracy; heavy-standard performance for `AEEPEEGHQGR` (and `ESPIIVAQEETEDANEEAPLR`); tryptic digestion repeatability; the SR-enrichment procedure, 932 recovery through enrichment, between-preparation CV and SR-marker enrichment factors; total-protein assay performance in the SR-enriched fraction; matrix effects; 932/857 response factors; alkylation state and mass convention; construct-to-donor haplotype match at residues 294/296. No numeric thresholds for the added checks are proposed here; they are set with the facility and PI before acquisition.

The SR-enriched fraction named in the primary formula is not yet defined by any gate or RFQ; defining the enrichment procedure and its recovery control is part of Stage 0.

## 5. Other documents not changed by this baseline

[`proteoform_assay_feasibility_v1_0.md`](proteoform_assay_feasibility_v1_0.md) still describes `857/(932+857)` as the endpoint of its primary-candidate intact modality, and [`grant/proteomics_pilot_RFQ_v1_0.md`](../grant/proteomics_pilot_RFQ_v1_0.md) states that the pilot does not test H2. Under this baseline, `857/(932+857)` (equivalently `932/(932+857)`) is the key secondary readout, and the P1 pilot output feeds that key secondary while 932 calibrators feed the primary. Those documents are left unchanged until the baseline is approved.

## 6. Activation record

| Required field | Value |
|---|---|
| Sergio (owner) selection of Option 1 | Recorded 24 December 2026 as pre-host baseline; not a PI approval |
| Host PI written approval | Pending |
| Proteomics facility review | Pending |
| Independent biostatistician written approval | Pending |
| Stage 0 proteomics gate report (932 LoQ, SR-enrichment recovery) SHA-256 | Pending |
| Approval date before unblinding | Pending |
| Immutable public timestamp | Pending |
