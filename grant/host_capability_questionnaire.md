# Host capability questionnaire v1.0

**For the prospective Lead PI and laboratory manager.** Companion to the
[host review packet](host_review_packet.md).

This form exists so the first technical call starts from facts instead of introductions.
It is not a selection test and there is no passing score: several answers of "we do not
have this" are expected and change the plan rather than ending the conversation. Items are
keyed to the gates already written into the protocol, so an answer here maps directly onto
a go/no-go decision later.

**How to use it.** Copy the file, fill in what is known, write *unknown* rather than
guessing, and return it or bring it to the call. Partial is fine — Sections 1, 2 and 9
alone are enough for a first conversation. Nothing here is treated as a commitment.

**Estimated completion time:** 20–30 minutes for the PI, plus about an hour of lab-manager
and core-facility checking for Sections 3–6.

---

## Section 0 — Respondent

| Field | Answer |
|---|---|
| Institution and department | |
| Prospective Lead PI | |
| Form completed by, and role | |
| Date | |
| Institution type (university / hospital / research institute / nonprofit) | |
| For-profit entity? (Anthropic eligibility requires academic or nonprofit) | ☐ No ☐ Yes |
| Country / jurisdiction | |

---

## Section 1 — Eligibility and administrative route

Anthropic's Grants FAQ requires an eligible academic or nonprofit PI, an eligible Claude
Team or Enterprise organisation, and an institutional signatory who is **neither the
applicant nor the PI**. Program terms are non-negotiable and must be signed **before
review begins**, which makes the signature a lead-time dependency rather than an
award-time formality.

| Question | Answer |
|---|---|
| Can the PI serve as scientific lead on an externally funded nine-month project starting Q1–Q2 2027? | ☐ Yes ☐ No ☐ Conditional: |
| Does the institution already hold a Claude Team or Enterprise organisation? | ☐ Yes ☐ No ☐ Unknown |
| Who signs for the institution (office and role, no names needed)? | |
| Typical turnaround for that office to sign non-negotiable program terms | |
| Institutional indirect-cost rate applicable to a $100,000 direct-cost award | |
| Can the institution accept an award with indirect costs capped at $20,000? | ☐ Yes ☐ No ☐ Needs waiver |
| Is a subaward or consultancy line to an unaffiliated collaborator administratively possible? | ☐ Yes ☐ No ☐ Unknown |
| Any institutional policy problem with a publicly disclosed, non-confidential application? | |

---

## Section 2 — Donor hiPSC lines (H1/H2 prerequisite)

The design requires **two donor backgrounds** and reciprocal one-base editing in each, so
that an effect is not a property of a single genetic background. Heterozygous donors are
usable for supportive ASE but do not replace the reciprocal homozygous comparison.

| Question | Answer |
|---|---|
| Number of characterised hiPSC lines available in-house | |
| Are at least two lines available with consent permitting genome editing and public data release? | ☐ Yes ☐ No ☐ Unknown |
| Are rs58255304 genotypes known for any available line? | ☐ Yes ☐ No — would need genotyping |
| Can the lab genotype the locus and **phase** the local haplotype across `chr16:4,204,450–4,207,350` by Sanger or long-read amplicon? | ☐ Yes ☐ No ☐ Core facility |
| Karyotype / CNV QC routinely performed? Method | |
| Mycoplasma and identity (STR) testing in place? | ☐ Yes ☐ No |
| Lines obtained under an MTA restricting editing, derivative sharing, or publication? | ☐ No ☐ Yes — restriction: |
| If lines must be sourced externally, preferred repository and typical lead time | |

A public hiPSC donor genotyping checklist is in the
[donor haplotype screen](../analysis/donor_haplotype_screening/donor_haplotype_report.md).
No donor lines have been genotyped by the sponsor.

**Why phasing is mandatory, not optional.** All 495 short-RTT pegRNA candidates span
`rs76859811` (`chr16:4206753`, C/A, maximum MAF 15.74%), one base from the `TCCCCC` tract.
If the repair template does not match the donor's actual haplotype at that position, the
edit is designed against the wrong sequence. Phasing therefore precedes oligo synthesis and
sits on the critical path from the first week. See the
[oligo order summary](../analysis/prehost_design/second_tool_comparison/oligo_order_summary.md).

Stage 1A, the observational replication step, also benefits from donors of all three
genotypes — `INS/INS`, `INS/DEL` and `DEL/DEL` — in unedited form. Please note how many of
each are reachable, including via repositories.

> *Genotype availability:*

---

## Section 3 — Cardiomyocyte differentiation and maturation (G1, G2, Stage 2)

| Question | Answer |
|---|---|
| Routine hiPSC-CM differentiation protocol in use | |
| Typical cardiac purity (cTnT⁺ %) and assay used | |
| Metabolic selection or purification step? | ☐ Yes: ☐ No |
| Longest routinely maintained culture age post-differentiation (days) | |
| Maturation strategies available (long-term culture, metabolic medium, 3D/EHT, electrical conditioning) | |
| Batch-to-batch variability in purity, if measured (CV or range) | |
| Independent differentiations achievable per month | |
| Can SERCA2a / RYR2 / CASQ2 / NCX expression context be characterised in the line used? | ☐ Yes ☐ No ☐ Core facility |

**Key judgement requested:** in the PI's opinion, does the lab's hiPSC-CM preparation
mature SR calcium handling sufficiently to support a chronic-pacing interaction test (H3)?

> *Free text:*

---

## Section 4 — RNA assays (gates G1–G5)

Gate G1 requires both competing junctions at or above a validated LoQ in three of three
independent differentiations of the unedited parental line. G2 requires between-
differentiation CV of the bypass fraction ≤ 20%; G3 recovery within 0.90–1.10 at three
synthetic mixtures; G4 selects the primary assay by lowest CV with ties to dPCR on cost;
G5 requires Bland–Altman limits of agreement between the two assays within ±0.10.

| Capability | Status |
|---|---|
| Digital PCR platform (make/model, duplex capability) | |
| Access to full-length allele-matched IVT RNA standards, or ability to produce them | ☐ In-house ☐ Vendor ☐ No |
| Targeted amplicon RNA-seq capability | ☐ In-house ☐ Core ☐ No |
| UMI-based library preparation | ☐ Yes ☐ No |
| Long-read sequencing access (platform) | |
| Minigene construction and transfection capability | ☐ Yes ☐ No |
| Experience quantifying a *junction* (not gene-level) at low abundance | ☐ Yes ☐ No |
| Realistic LoQ the lab would expect for a low-abundance junction by dPCR | |

The quotation specification for standards and assay qualification is the
[Stage 0 RNA Pilot RFQ](stage0_rna_pilot_RFQ_v1_0.md); it has not been sent to any vendor.

**Key judgement requested:** given a median of 2 long-exon junction reads per public
hiPSC-CM RNA-seq sample, does the lab consider G1 achievable in its own line?

> *Free text:*

---

## Section 5 — Protein and proteomics (gates P0a, P0b, P1–P5)

This is the binding analytical risk. Positive-mode bottom-up MS is **not supported** for
the 857-aa product, and subtraction is invalid because `total − 932 = 857 + 486 + 473`.
The route is intact or middle-down MS, validated by calculation only.

| Capability | Status |
|---|---|
| Access to a proteomics core, and whether internal or external | |
| Instrument available for **intact** protein mass analysis (make/model) | |
| Resolving power at m/z 2000 and charge-state deconvolution workflow | |
| Middle-down capability (limited proteolysis, ETD/EThcD) | ☐ Yes ☐ No |
| Targeted PRM capability with heavy-labelled standards | ☐ Yes ☐ No |
| Negative-mode LC-MS capability (required for gate P0a) | ☐ Yes ☐ No ☐ Unknown |
| Experience distinguishing proteoforms of the same gene (not just protein ID) | ☐ Yes ☐ No |
| Enzymatic deglycosylation workflow with completeness verification per form | ☐ Yes ☐ No |
| Capacity to produce or source recombinant SRL 932 and 857 standards | ☐ In-house ☐ Vendor ☐ No |
| Size-resolved orthogonal method available (SDS-PAGE/WB, CE, SEC-MS) | |
| **SR-membrane enrichment** from hiPSC-CM: established protocol, or willing to develop one | ☐ Established ☐ Develop ☐ No |
| SR-marker panel for verifying enrichment factor and measuring recovery | |
| Total-protein assay validated in an SR-enriched fraction | ☐ Yes ☐ No ☐ Unknown |

The facility-facing documents are the
[proteomics technical brief](proteomics_technical_brief.md) and the
[Proteomics Pilot RFQ](proteomics_pilot_RFQ_v1_0.md), with a
[vendor comparison template](proteomics_pilot_vendor_comparison.md). Neither RFQ has been
sent.

**SR enrichment is part of the endpoint, not a sample-prep detail.** The proposed single
primary readout is `fmol SRL-932 / µg total protein` **in the assayed SR-enriched
fraction**, so enrichment recovery, between-preparation CV and SR-marker enrichment factors
are Stage 0 gate items rather than assumptions. The skeleton is
[`sr_enrichment_sop_DRAFT_v0_1.md`](../protocol/sr_enrichment_sop_DRAFT_v0_1.md), a draft
with no validated parameters; the estimand itself is
[proposed and not active](../protocol/h2_primary_estimand_addendum_v1_0.md), pending exactly
this facility's sign-off.

**Key judgement requested:** can the core realistically meet gate **P1** — both intact
masses resolved and assigned on a recombinant 932/857 mixture, with 486 and 473 present as
interference controls, in both parental backgrounds — before any editing begins?

> ☐ Likely ☐ Uncertain ☐ Unlikely — reasoning:

Note for the core: the sponsor's synthetic benchmark produced a false-identification rate
of **1.0** in 486/473-only and blank mixtures under carryover, suppression, coelution and
combined-mismatch scenarios, and unequal response factors moved fitted fractions by up to
about **0.11**. Resolving carryover, blank and negative-control behaviour and response-
factor calibration is a pre-pilot gating item, not a Stage 1 problem.

---

## Section 6 — Genome editing (gate G6)

| Capability | Status |
|---|---|
| Prime editing experience in hiPSC (constructs, delivery method) | |
| Alternative routes available (HDR with selection, base editing, nuclease + ssODN) | |
| Typical clone recovery and screening throughput per targeting experiment | |
| Deep amplicon sequencing for on-target characterisation | ☐ In-house ☐ Core ☐ No |
| Off-target assessment approach (candidate-site amplicon, GUIDE-seq, WGS) | |
| Structural QC for larger rearrangements (ddPCR copy number, long-read, CNV array) | |
| Experience editing within a homopolymer tract | ☐ Yes ☐ No — details: |
| Realistic time from construct to three validated clones per genotype | |

The sponsor's in-silico inventory covers **165 reconstructed pegRNAs** screened
genome-wide, a nicking-guide screen, an exhaustive GRCh38 ngRNA off-target screen, a
**495-row short-RTT (13–24 nt) PRIDICT2.0 inventory** with PBS lengths 10–15 nt, and a
[second-tool comparison](../analysis/prehost_design/second_tool_comparison/report.md)
against PrimeDesign and PRIDICT2.0. The ordering summary recommends epegRNA 3′ motifs
(`tevopreQ1` or `mpknot`) with short-RTT titration against the 30 nt comparator. Editing
efficiency and byproduct spectrum are unmeasured.

**Licensing note for the editing core:** PRIDICT2.0 outputs are MIT-licensed and may be
shared freely, including with a commercial CRO. PrimeDesign is dual-licensed — AGPL-3.0 for
academic and non-commercial research, with a separate commercial licence required otherwise
— so PrimeDesign-derived designs must not be forwarded to a commercial CRO without
confirming rights. See [regulatory checklist item 2.17](regulatory_checklist.md#2-approval-checklist).

**Key judgement requested:** which editing route would the lab choose at a G/C homopolymer,
and what byproduct rate would it expect?

> *Free text:*

---

## Section 7 — Pacing and calcium imaging (Stage 2, conditional)

| Capability | Status |
|---|---|
| Chronic electrical pacing platform (make/model, continuous-pacing duration achievable) | |
| Capture verification method | |
| Calcium imaging modality (dye / genetically encoded indicator, instrument) | |
| Ability to run paired 1-Hz vs 3-Hz conditions **within** a differentiation batch | ☐ Yes ☐ No |
| Viability, apoptosis and nonspecific-injury assays for pacing calibration | |
| Contractility or field-potential readout available alongside calcium | |

H3 is conditional on H1/H2 and requires its own interaction-power recalibration on blinded
variances. At response SD 0.10 a 20% interaction has 48.74% power with three clones and
63.70% with four, so a null H3 will be reported as underpowered.

---

## Section 8 — Statistics, data and personnel

| Question | Answer |
|---|---|
| Access to a biostatistician who can approve a mixed-model analysis plan prospectively | ☐ Yes ☐ No |
| Willingness to provide **blinded** variance estimates before unblinding | ☐ Yes ☐ No |
| Can a batch/plate/randomisation manifest be frozen before Stage 1? (template provided) | ☐ Yes ☐ No |
| Personnel realistically assignable (role and FTE) | |
| Is 0.4–0.5 FTE across postdoc/RA/technical effort feasible within the envelope? | ☐ Yes ☐ No ☐ Needs costing |
| Institutional data-management and public-release policy compatible with open release of all outcomes, including nulls | ☐ Yes ☐ No ☐ Needs review |

The [statistical addendum](../protocol/statistical_analysis_addendum_v1_0.md) is proposed,
not active, and requires PI and biostatistician approval plus an external timestamp before
confirmatory unblinding. The batch manifest template is
[`protocol/batch_manifest_template.csv`](../protocol/batch_manifest_template.csv).

---

## Section 9 — The PI's own assessment

The four questions that actually determine whether this proceeds.

**9.1 Is the hypothesis worth nine months of this laboratory's capacity?**

> *Free text:*

**9.2 Which single gate is most likely to fail in this laboratory, and at what point would you stop?**

> *Free text:*

**9.3 What in the package is wrong, overstated, or missing?** Specific disagreement is the
most valuable thing this form can return.

> *Free text:*

**9.4 What would you need changed — in scope, budget, timeline or endpoint — to make this
workable here?**

> *Free text:*

---

## Section 10 — Indicative next step

| Option | Select |
|---|---|
| Not interested — no further contact | ☐ |
| Interested in a 30-minute technical call | ☐ |
| Interested, but only in Stage 0 / a descoped molecular-only version | ☐ |
| Interested in principle, blocked on a specific item (state it) | ☐ |
| Would refer to a better-suited colleague or facility | ☐ |

> *Notes:*

---

Return to **Sergei Goriachev**, independent researcher —
[hello@sergeigoriachev.com](mailto:hello@sergeigoriachev.com)

No laboratory capability, assay performance, funding outcome or collaboration is asserted
or implied by this form. Returning it creates no obligation on either side.
