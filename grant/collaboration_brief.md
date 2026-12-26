# Thale × Claude Conjecture 281 — Academic Collaboration Brief

**Canonical conjecture:** [Genome Gazing 281](https://conjectures.claude.com/genome-gazing/281)  
**Repository:** [his-slowlife/thale-srl-conjecture-281](https://github.com/his-slowlife/thale-srl-conjecture-281)  
**Proposed collaboration:** eligible academic/nonprofit Lead PI and host laboratory for a prospective causal experiment

## Opportunity

Test whether the common SRL one-base variant **rs58255304** causally changes long-form sarcalumenin RNA processing and 932/857/486-aa proteoform production in human cardiomyocytes. If the molecular mechanism is confirmed, a conditional second stage tests SERCA2a stability and calcium reuptake under chronic tachycardic stress. This is a cardiac-resilience study, not a claim of geroprotection.

## What is already complete

- **Offline sequence lock:** 932-, 857-, 486-, and 473-aa products reconstructed from version-locked Ensembl/RefSeq records with independent HGVS checks and SHA-256 manifests.
- **Exploratory triangulation:** AlphaGenome 2, SpliceAI, Pangolin, and MMSplice outputs preserve raw files, exact versions, coordinate locks, and limitations. The upstream donor weakens for DEL at `+199`, while the full-exon donor strengthens at `−27`; model agreement is not biological confirmation.
- **Systematic evidence audit:** 35 claims distinguish primary-source verification, computational reproducibility, and unresolved causality. QRS effect scales and ancestry-specific denominators are reconciled.
- **Statistical calibration:** clone-level inference, shared-batch stress tests, and a 64-scenario effect/variance grid with 20,000 simulations per scenario, including paired H3 interaction power. A single-fixture R/lmerTest implementation check has run; final-layout calibration remains prospective.
- **Executable pre-host designs:** RNA primer/probe and IVT candidates, proteomics construct/mixture/transition specifications, synthetic LC-MS tests, GRCh38 guide/pegRNA inventory, and sequence-based binder triage, with explicit non-validation limits.
- **Prospective governance:** modular pre-host protocol, a proposed—not active—statistical addendum, batch/plate metadata template, cross-artifact consistency tests, and final external freezing with the Lead PI before Stage 1 and confirmatory unblinding.

## Stage-Gate plan and public outputs

| Stage | Scope | Decision/output |
|---|---|---|
| Stage 0, months 0–2 | Native long-exon expression, maturation/purity, minigene mechanism, editing and proteoform-assay feasibility | Continue only if the native model and assays pass locked gates |
| Stage 1A, months 2–4 | Baseline replication of Conjecture 281 RNA junctions and `SRL-932`/`SRL-857` in unedited `INS`/`DEL` donor lines | Observational replication before committing editing resources |
| Stage 1B, RNA by month 6; protein by months 7–9 | Reciprocal isogenic editing for causal H1/H2; initial RNA/ASE by month 6, complete orthogonal H2 by months 7–9 | Causal molecular publication, including null or non-evaluable outcomes |
| Stage 2, months 6–9 | Conditional paired 1-Hz/3-Hz H3, gated on the Stage 1B H1 RNA readout | Functional claim only with valid capture, viability, and molecular support |
| H4 stretch aim | Matched 932-versus-857 rescue | Separately resourced; outside the base critical path |

The month-6 public package targets Stage 0 results, validated assays, verified isogenic clones, and initial RNA/ASE data. It does not promise completion of full H2 proteomics by that date.

## What the host institution provides

1. Eligible Lead PI, institutional signatory, and an eligible Claude Team/Enterprise organization.
2. Two suitable donor hiPSC backgrounds, local haplotype sequencing, precision-editing and structural-QC capability.
3. Reproducible hiPSC-CM differentiation and maturation, cardiac-purity assessment, and chronic-pacing/calcium-imaging platform.
4. Targeted and independent intact/size-resolved proteomics, including junction-aware 857 detection and deglycosylation assessment.
5. Blinded variance estimates, final batch/plate manifest, prospective statistical approval, vendor quotations, and laboratory personnel.

## Funding and collaboration value

The planning envelope is **$120,000 cash**, including up to $20,000 indirect costs, plus **$100,000 Claude credits**, subject to eligibility and competitive review. The base budget includes approximately 0.4–0.5 FTE personnel effort, applicable fringe, core-facility charges, consumables, and services. H4 is excluded from the base scope.

The host receives a sequence-locked and statistically calibrated experimental package rather than an undeveloped idea. Expected scientific outputs include a causal molecular result, reusable assay/QC resources, public null or negative results where applicable, and a benchmark for rigorous testing of AI-generated biological hypotheses. Publication roles should follow actual contributions and institutional authorship rules.

## Immediate feasibility discussion

A first technical meeting can focus on two questions: whether the long SRL exon and upstream junction are detectable in the host's maturing hiPSC-CMs, and which precision-editing route is cleanest around the homopolymer. The project then proceeds through the locked Stage 0 gates rather than committing to the full H1–H4 scope upfront.

## Key links

- [Host review packet](host_review_packet.md) — the full review set, with reading paths, a per-claim status table and a decision tree
- [Objections and answers](reviewer_objections.md) — 21 anticipated reviewer objections, answered
- [Host capability questionnaire](host_capability_questionnaire.md) — fillable, keyed to the Stage 0 and H2 gates
- [Draft collaboration terms sheet](collaboration_terms_sheet.md) — non-binding: data, authorship, IP, exit
- [Regulatory and compliance checklist](regulatory_checklist.md) — approvals, owners and lead times
- [Stage-Gate grant narrative](anthropic_application.md)
- [Stage 0 assay plan](../protocol/stage0_assay_plan_v1_0.md)
- [H2 proteoform-assay plan](../protocol/proteoform_assay_feasibility_v1_0.md)
- [Archived pre-host protocol drafts](../paper/archive/)
- [Systematic evidence audit](../analysis/evidence_audit/conjecture_281_evidence_audit.md)
- [Exploratory splice triangulation](../analysis/model_predictions/splice_triangulation/splice_triangulation.md)
- [Power sensitivity v3](../analysis/power_sensitivity_v3/power_sensitivity_v3.md)
- [SRL/proteoform figure](../analysis/figures/srl_locus_proteoforms.svg)
- [Power heatmap](../analysis/figures/power_sensitivity_v3_heatmap.svg)

## Contact

**Sergei Goriachev**, independent researcher  
[hello@sergeigoriachev.com](mailto:hello@sergeigoriachev.com)

All confirmatory outcomes, including negative and inconclusive results, are intended for public release with dated deviations. No laboratory capability, empirical assay performance, or funding outcome is asserted in this brief.
