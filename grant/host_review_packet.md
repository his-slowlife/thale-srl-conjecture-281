# Host review packet v1.0

**Everything a prospective Lead PI and laboratory need in order to say yes or no.**

**Version 1.0, 26 December 2026.** Repository snapshot
[`v2.2.1-pre-host`](https://github.com/his-slowlife/thale-srl-conjecture-281/releases/tag/v2.2.1-pre-host).
Conjecture: [Genome Gazing 281](https://conjectures.claude.com/genome-gazing/281).

The repository behind this project is large and was written for auditors. This packet is
written for a PI with limited time who has to make a decision. It tells you what is being
asked, what is already done, what is honestly unknown, and what to read in the time you
have.

---

## 1. The ask, in one paragraph

An independent researcher has built a complete pre-host experimental design — sequence-
locked, power-calibrated, adversarially stress-tested, publicly documented — for a causal
test of whether the common human SRL variant **rs58255304** changes long-form sarcalumenin
RNA processing and proteoform production in human cardiomyocytes, with a conditional second
stage on SERCA2a-dependent calcium handling under chronic pacing. He has no laboratory.
Anthropic's Exploration Grant programme funds only academic and nonprofit institutions, so
the project needs an **eligible Lead PI and host laboratory** to lead the science, hold the
award, and run the experiments. The planning envelope is **$120,000 cash plus $100,000 in
Claude credits**, subject to eligibility and competitive review. Nothing is funded, no
laboratory is committed, and no wet-lab result exists.

---

## 2. Reading paths

Pick one. Each path is self-contained.

### 2.1 Fifteen minutes — is this worth a call?

1. **[Collaboration brief](collaboration_brief.md)** — one page: opportunity, what is
   complete, stage gates, what the host provides.
2. **§3 and §4 of this file** — the honest status table and the decision tree.
3. **[Objections and answers §D7](reviewer_objections.md#d7-what-has-not-been-done-that-i-would-need-before-saying-yes)**
   — the ten things that are not done.

### 2.2 One hour — is this feasible in my lab?

Add:

4. **[Objections and answers](reviewer_objections.md)** in full — twenty-one objections with
   answers, including the ones where the answer is "you are right".
5. **[Host capability questionnaire](host_capability_questionnaire.md)** — skim Sections
   3–7 against what your lab actually has.
6. **[Stage 0 assay plan](../protocol/stage0_assay_plan_v1_0.md)** — gates G1–G6, the
   two-month entry stage.
7. **[H2 proteoform-assay feasibility](../protocol/proteoform_assay_feasibility_v1_0.md)** —
   the binding analytical risk, gates P0a–P5.

### 2.3 Half a day — full scientific due diligence

Add:

8. **[Project overview](project_overview.md)** — the partner-facing narrative, also a
   [16-page PDF](../docs/project-overview.pdf).
9. **[Confirmatory validation architecture](../protocol/confirmatory_validation_of_conjecture_281.md)**
   — the three-layer separation of conjecture replication (Layer 1), causal editing
   (Layer 2) and exploratory function (Layer 3), and the unified Stage 0 / 1A / 1B / 2
   numbering used throughout this packet.
10. **[Stage-Gate application](anthropic_application.md)** — scope, budget, risk register,
   timeline, readiness split.
11. **[Evidence audit](../analysis/evidence_audit/conjecture_281_evidence_audit.md)** and its
    [35-row claim matrix](../analysis/evidence_audit/claim_evidence_matrix.csv) — which
    public claims verify and which do not.
12. **[Stage 0 public-RNA feasibility](../analysis/stage0_feasibility/stage0_feasibility.md)**
    — whether the long exon is detectable at all.
13. **[Power sensitivity v3](../analysis/power_sensitivity_v3/power_sensitivity_v3.md)** —
    where the power collapses.
14. The root **[README](../README.md)** — the complete technical record.

### 2.4 For specific readers

| Reader | Start here |
|---|---|
| Proteomics core director | [Technical brief](proteomics_technical_brief.md), then [Pilot RFQ](proteomics_pilot_RFQ_v1_0.md) and §B4–B5 of the [objections](reviewer_objections.md) |
| Stem-cell / editing lead | [Second-tool pegRNA comparison](../analysis/prehost_design/second_tool_comparison/report.md), [off-target screen](../analysis/prehost_design/editing/offtarget/editing_offtarget_report.md), questionnaire §6 |
| Biostatistician | [Statistical addendum](../protocol/statistical_analysis_addendum_v1_0.md), [calibration v2](../analysis/power_calibration_v2/power_calibration_v2.md), [sensitivity v3](../analysis/power_sensitivity_v3/power_sensitivity_v3.md) |
| Contracts / tech transfer | [Draft terms sheet](collaboration_terms_sheet.md) |
| Compliance / biosafety | [Regulatory checklist](regulatory_checklist.md) |
| Grants office | [Regulatory checklist §2](regulatory_checklist.md#2-approval-checklist), [application budget](anthropic_application.md) |

---

## 3. Honest status of every claim class

The single table a reviewer should read before anything else. **Nothing in this repository
measures anything in a cell.**

| Claim class | Status | Where |
|---|---|---|
| Four proteoform sequences (932/857/486/473 aa) | **Verified** against version-locked Ensembl/RefSeq records with SHA-256 manifests and independent HGVS checks | [sequence audit](../analysis/sequence_audit.md) |
| Population frequency of the variant | **Recomputed** from public VCFs: 22.7653% INS/INS in gnomAD v4.1.1 genomes, 30.2478% in exomes | [evidence audit](../analysis/evidence_audit/conjecture_281_evidence_audit.md) |
| QRS association | **Verified at source**: +0.0267 SD, +0.2097 ms, N = 142,414, p = 2.487×10⁻¹² | same |
| Plasma peptide association (LD proxy rs9924822, r² = 0.9928) | **Verified at source**: −0.465252 SD, p = 1.894787×10⁻³², n = 1,187. Not a causal test of rs58255304 and not a 932-vs-857 measurement | same |
| Colocalisation | **Verified**: H4 = 0.9963335, but rs58255304 PIP = 0.2400639, CLPP = 0.2037822 — colocalisation does not identify the causal variant | same |
| Long exon expressed in hiPSC-CM | **Supported, exploratory**: 53.8% of 707 public samples carry a long-exon read, median 2 junction reads per sample | [Stage 0 feasibility](../analysis/stage0_feasibility/stage0_feasibility.md) |
| Equivalence with adult myocardium | **Withdrawn.** The earlier claim was not robust across endpoint definitions and inclusion rules | same |
| The 0.39 allele-specific ratio and read-level counts | **Not independently reproduced**; data request drafted and unsent | [data request](../analysis/evidence_audit/data_request_conjecture_281.md) |
| Splice-model predictions | **Exploratory only.** Direction convergent, magnitudes uncalibrated for indels, matched one-base-deletion controls still required | [triangulation](../analysis/model_predictions/splice_triangulation/splice_triangulation.md) |
| pegRNA designs and off-target screen | **Complete in silico** for 165 pegRNAs genome-wide, plus a 495-row short-RTT (13–24 nt) PRIDICT2.0 inventory and an exhaustive GRCh38 ngRNA screen; editing efficiency and byproducts **unmeasured** | [off-target screen](../analysis/prehost_design/editing/offtarget/editing_offtarget_report.md), [oligo order summary](../analysis/prehost_design/second_tool_comparison/oligo_order_summary.md) |
| Donor haplotype dependency of the edit | **Hard practical constraint.** 495 of 495 short-RTT candidates span `rs76859811` (`chr16:4206753`, C/A, max MAF 15.74%, one base from the homopolymer), so **phasing the host's own donor lines across `chr16:4,204,450–4,207,350` is mandatory before any RTT oligo is synthesised** | [oligo order summary](../analysis/prehost_design/second_tool_comparison/oligo_order_summary.md) |
| Bottom-up MS route for the 857 product | **Closed by analysis.** No viable positive-mode junction peptide; subtraction invalid because `total − 932 = 857 + 486 + 473` | [H2 feasibility](../protocol/proteoform_assay_feasibility_v1_0.md) |
| Intact-mass route | **Supported by calculation, unvalidated in matrix.** Synthetic benchmark gave a false-identification rate of 1.0 under adversarial carryover/suppression/coelution scenarios | same, and [LC-MS benchmark](../analysis/prehost_design/lcms/lcms_robustness_summary.json) |
| Structural models of the proteoforms | **Exploratory.** SRL-473 control reproduces AlphaFold DB within one pLDDT unit; all four SRL+SERCA2a complexes score ipTM 0.15–0.18, below the service's own 0.6 threshold, make **0 luminal contacts** and dock in an orientation that is **topologically impossible *in vivo***, so they **support no conclusion about binding or non-binding**. Outputs carry non-commercial AlphaFold Server Output Terms | [AlphaFold run](../analysis/proteoform_biophysics/alphafold_server_run/README.md) |
| Primary H2 readout (the endpoint denominator) | **Proposed, not active.** A single primary readout — `fmol SRL-932 / µg total protein` in the assayed SR-enriched fraction — was selected by the project owner on 24 December 2026. It is **not** signed off by a PI, proteomics facility or independent biostatistician, and `study.yml` is deliberately unchanged until it is | [H2 estimand addendum](../protocol/h2_primary_estimand_addendum_v1_0.md) |
| Statistical power | **Calibrated and published, including the failures.** Normal inference anti-conservative (8.00% null rejection); clone-level t gives 5.10%; 20% effect power falls 76.86% → 28.27% as clone/batch SD goes 0.10 → 0.20 | [sensitivity v3](../analysis/power_sensitivity_v3/power_sensitivity_v3.md) |
| H3 interaction power | **Underpowered and declared so**: 48.74% (3 clones) / 63.70% (4 clones) at response SD 0.10 | same |
| Any assay performance in cells | **None.** Every gate G1–G6 and P0a–P5 is pending | — |
| Funding, PI, laboratory, approvals, quotations | **None exist** | [regulatory checklist §5](regulatory_checklist.md#5-what-the-sponsor-has-not-done) |

---

## 4. Decision tree

The project is built so a lab can enter at a small commitment and exit at a defined point.

```
Is the hypothesis worth lab capacity at all?  ──no──▶  decline; a specific reason is valuable
         │ yes
         ▼
Can the lab plausibly pass G1 (both junctions ≥ LoQ in 3/3 differentiations)?
         │ no ──▶ molecular-only descope, or decline
         ▼ yes / unknown
Can the proteomics core plausibly pass P1 (932 and 857 resolved intact,
with 486 and 473 as interference controls, both backgrounds)?
         │ no ──▶ Stage 0 + 1A/1B RNA only; H2 declared non-evaluable up front
         ▼ yes / unknown
Enter Stage 0 — about two months, assay qualification only, gates G1–G6 and P0a/P0b/P1
         │
         ├── gates fail ──▶ publish as an assay and feasibility report; stop or amend
         └── gates pass  ──▶ Stage 1A — replication in unedited INS/INS, INS/DEL, DEL/DEL
                             lines: does the observational phenotype exist in this model?
                                   │
                                   ├── absent ──▶ falsifies the observational claim; stop
                                   │             before committing editing resources
                                   └── present ──▶ Stage 1B — reciprocal INS→DEL and
                                                   DEL→INS prime editing, the causal test
                                                        │
                                                        └── H1/H2 support ──▶ Stage 2
                                                            conditional paired H3
                                                                 │
                                                                 └── H4 rescue: separately
                                                                     resourced, outside base
```

The **Stage 1A step is the cheapest place to be wrong**: it measures the junction ratio and
the 932/857/486 products in unedited donor lines of all three genotypes and can falsify the
observational phenotype before any editing is funded. The three-layer architecture behind
this numbering is in
[`protocol/confirmatory_validation_of_conjecture_281.md`](../protocol/confirmatory_validation_of_conjecture_281.md).

Four entry options are all acceptable outcomes of a first call:

1. **Full scope** — Stage 0 → 1A → 1B → conditional Stage 2.
2. **Molecular only** — Stage 0 + 1A + 1B, no pacing. Removes the power-limited hypothesis.
3. **Stage 0 + 1A only** — assay qualification plus observational replication in unedited
   lines, with the editing decision taken afterwards on real data.
4. **Decline with a reason** — a correction that kills a gate early is a genuine
   contribution; see questionnaire §9.3.

---

## 5. What each side brings

| Sponsor brings | Host brings |
|---|---|
| Sequence-locked reconstruction of all four products with checksum manifests | Eligible PI, institutional signatory, eligible Claude organisation |
| Executable RNA assay designs, IVT standard specifications, specificity screens | Two donor hiPSC backgrounds with suitable consent, local haplotype sequencing |
| Proteomics construct, mixture and transition specifications; two complete RFQs | Precision editing, clone generation, deep on-target and structural QC |
| 165-pegRNA genome-wide off-target screen and second-tool design comparison | Reproducible hiPSC-CM differentiation, maturation and purity characterisation |
| Hierarchical power simulation, calibration v2, 64-scenario sensitivity grid, R/lmerTest checks | Targeted and intact/size-resolved proteomics, junction-aware 857 detection |
| Stage-gate protocol, deviation discipline, consistency tests, public repository | Chronic pacing and calcium imaging platform, capture and viability calibration |
| Grant application drafting and the computational work plan | Blinded variances, frozen batch manifest, biostatistician approval, quotations, personnel |

The host receives a developed design package rather than an idea, and retains full
scientific authority over it. See the [draft terms sheet](collaboration_terms_sheet.md) for
data ownership, authorship, IP and exit — the sponsor claims no IP, no data ownership and
no authority over laboratory conduct.

---

## 6. Timeline and the one deadline that matters

| Window | Activity |
|---|---|
| Months 0–2 | **Stage 0**: host-specific feasibility, maturation series, minigene, RNA and SR-enriched proteomics qualification, editing gates |
| Months 2–6 | **Stage 1A** baseline replication in unedited lines, then **Stage 1B** reciprocal editing, structural clone QC, initial H1 RNA/ASE |
| Month 6 | Public deliverable: Stage 0 results, validated assays, verified isogenic clones, initial RNA/ASE. **Full H2 proteomics is not promised by this date** |
| Months 6–9 | Complete orthogonal H2; conditional paired H3 (**Stage 2**); locked final analysis |
| After base award | H4 rescue only if separately resourced and its scientific gate is met |

**The live constraint is administrative, not scientific.** Anthropic's program terms must
be signed by an institutional signatory — who may be neither the applicant nor the PI —
**before review begins**, applications are reviewed on a rolling basis from January 2027,
and a conjecture closes once a group is selected or Anthropic begins testing it itself.
Conjecture 281 was published 17 December 2026 and was open when last checked on 19 December
2026; open status must be re-confirmed immediately before submission. The signature track
should start in parallel with scientific discussion — see
[regulatory checklist §3](regulatory_checklist.md#3-parallel-track-recommendation).

---

## 7. What to send back

Nothing formal is required to start. In rough order of usefulness:

1. **A thirty-minute technical call** on the two questions that decide everything: whether
   the long SRL exon and upstream junction are detectable in your maturing hiPSC-CMs, and
   which precision-editing route is cleanest around the homopolymer.
2. **The [host capability questionnaire](host_capability_questionnaire.md)**, even partly
   filled — Sections 1, 2 and 9 alone are enough.
3. **A specific objection.** Section 9.3 of the questionnaire exists for this. An answer in
   the [objections file](reviewer_objections.md) that is wrong, or a missing objection that
   kills a gate, is worth more to this project than a polite yes.
4. **A referral**, if the work belongs in a colleague's lab rather than yours.

Returning anything creates no obligation. Declining with a reason is a useful outcome and
will not be followed up.

---

## 8. Packet contents

| Document | Purpose |
|---|---|
| [`host_review_packet.md`](host_review_packet.md) | This file — entry point, status table, decision tree |
| [`reviewer_objections.md`](reviewer_objections.md) | Twenty-one likely objections, answered, including where the objection wins |
| [`host_capability_questionnaire.md`](host_capability_questionnaire.md) | Fillable capability form keyed to gates G1–G6 and P0a–P5 |
| [`collaboration_terms_sheet.md`](collaboration_terms_sheet.md) | Non-binding draft terms: roles, data, authorship, IP, exit |
| [`regulatory_checklist.md`](regulatory_checklist.md) | Approvals, lead times, parallel tracks, and what has not been done |
| [`collaboration_brief.md`](collaboration_brief.md) | One-page summary for circulation |
| [`project_overview.md`](project_overview.md) | Partner-facing narrative ([PDF](../docs/project-overview.pdf)) |
| [`anthropic_application.md`](anthropic_application.md) | Stage-gate scope, budget, risk register, readiness |
| [`proteomics_technical_brief.md`](proteomics_technical_brief.md) | For the proteomics core |
| [`proteomics_pilot_RFQ_v1_0.md`](proteomics_pilot_RFQ_v1_0.md) · [`stage0_rna_pilot_RFQ_v1_0.md`](stage0_rna_pilot_RFQ_v1_0.md) | Quotation specifications, both unsent |
| [`proteomics_pilot_vendor_comparison.md`](proteomics_pilot_vendor_comparison.md) | Quote-comparison rubric ([CSV](proteomics_pilot_vendor_comparison.csv)) |

---

**Sergei Goriachev**, independent researcher —
[hello@sergeigoriachev.com](mailto:hello@sergeigoriachev.com)

No laboratory capability, empirical assay performance, institutional commitment or funding
outcome is asserted anywhere in this packet. All confirmatory outcomes, including negative,
null and non-evaluable results, are intended for public release with dated deviations.
