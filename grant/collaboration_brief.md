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
- **Statistical calibration:** clone-level inference, shared-batch stress tests, and a 64-scenario effect/variance grid with 20,000 simulations per scenario, including paired H3 interaction power.
- **Prospective governance:** a complete pre-data protocol, v1.2, recorded at Git blob `c7109b9`; a proposed—not active—statistical addendum; a batch/plate metadata template; and cross-artifact consistency tests. The protocol is version-controlled rather than externally registered, and v1.2 is a working draft. No biological data exist yet and no PI has approved it, so there is nothing a seal would protect; the version deposited to an external registry is the one the host PI co-signs before Stage 1 begins.

## Stage-Gate plan and public outputs

| Stage | Scope | Decision/output |
|---|---|---|
| 0, months 0–2 | Native long-exon expression, maturation/purity, minigene mechanism, editing and proteoform-assay feasibility | Continue only if the native model and assays pass locked gates |
| 1, months 2–9 | Reciprocal isogenic H1/H2; initial RNA/ASE by month 6, complete orthogonal H2 by months 7–9 | Causal molecular publication, including null or non-evaluable outcomes |
| 2, months 5–9 | Conditional paired 1-Hz/3-Hz H3 | Functional claim only with valid capture, viability, and molecular support |
| H4 stretch aim | Matched 932-versus-857 rescue | Separately resourced; outside the base critical path |

The month-6 public package targets Stage 0 results, validated assays, verified isogenic clones, and initial RNA/ASE data. It does not promise completion of full H2 proteomics by that date.

## What the host institution provides

1. Eligible Lead PI, institutional signatory, and an eligible Claude Team/Enterprise organization.
2. Two suitable donor hiPSC backgrounds, local haplotype sequencing, precision-editing and structural-QC capability.
3. Reproducible hiPSC-CM differentiation and maturation, cardiac-purity assessment, and chronic-pacing/calcium-imaging platform.
4. Intact or middle-down proteomics as the primary 932/857 readout, with targeted PRM as the orthogonal 932 anchor, and deglycosylation assessment established per proteoform rather than assumed common. A prespecified peptide screen does not support positive-mode bottom-up MS as a reliable primary readout for 857, so junction-aware bottom-up detection is now a gated question rather than an assumed capability; see the [proteoform assay feasibility plan](../protocol/proteoform_assay_feasibility_v1_0.md).
5. Blinded variance estimates, final batch/plate manifest, prospective statistical approval, vendor quotations, and laboratory personnel.
6. Co-signature on the protocol revision that carries the host's cell lines, assays and batch layout, and that goes to an external registry before Stage 1.

## Funding and collaboration value

The planning envelope is **$120,000 cash**, including up to $20,000 indirect costs, plus **$100,000 Claude credits**, subject to eligibility and competitive review. The base budget includes approximately 0.4–0.5 FTE personnel effort, applicable fringe, core-facility charges, consumables, and services. H4 is excluded from the base scope.

The host receives a sequence-locked and statistically calibrated experimental package rather than an undeveloped idea. Expected scientific outputs include a causal molecular result, reusable assay/QC resources, public null or negative results where applicable, and a benchmark for rigorous testing of AI-generated biological hypotheses. Publication roles should follow actual contributions and institutional authorship rules.

## Immediate feasibility discussion

A first technical meeting can focus on three questions: whether the long SRL exon and upstream junction are detectable in the host's maturing hiPSC-CMs; which precision-editing route is cleanest around the homopolymer; and whether the two long proteoforms can be told apart in real material at all, which is the one risk the computational work could not retire. The project then proceeds through the locked Stage 0 gates rather than committing to the full H1–H4 scope upfront.

The third question is self-contained and needs no cells and no editing. It is written up for a proteomics facility as a [technical brief](proteomics_technical_brief.md) asking for two experiments, and either can be run before a full application exists.

## Key links

- [Partner-facing overview](project_overview.md), also built as a [page and PDF](../docs/)
- [Technical brief for a proteomics facility](proteomics_technical_brief.md)
- [Stage-Gate grant narrative](anthropic_application.md)
- [Pre-data protocol v1.2](../paper/preregistered_protocol.md), open for joint revision
- [Systematic evidence audit](../analysis/evidence_audit/conjecture_281_evidence_audit.md)
- [Exploratory splice triangulation](../analysis/model_predictions/splice_triangulation/splice_triangulation.md)
- [Power sensitivity v3](../analysis/power_sensitivity_v3/power_sensitivity_v3.md)
- [Stage 0 public RNA-seq feasibility](../analysis/stage0_feasibility/stage0_feasibility.md) and its [assay plan](../protocol/stage0_assay_plan_v1_0.md)
- [SRL proteoform assay screen](../analysis/proteoform_assay/) and its [feasibility plan](../protocol/proteoform_assay_feasibility_v1_0.md)
- [SRL/proteoform figure](../analysis/figures/srl_locus_proteoforms.svg)
- [Power heatmap](../analysis/figures/power_sensitivity_v3_heatmap.svg)

## Contact

**Sergei Goriachev**, independent researcher  
[hello@sergeigoriachev.com](mailto:hello@sergeigoriachev.com)

All confirmatory outcomes, including negative and inconclusive results, are intended for public release with dated deviations. No laboratory capability, empirical assay performance, or funding outcome is asserted in this brief.
