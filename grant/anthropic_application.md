# Anthropic Exploration Grant — Thale / SRL Conjecture 281

**Conjecture:** [Genome Gazing 281](https://conjectures.claude.com/genome-gazing/281)  
**Project:** A pre-host causal test of a common human SRL frameshift, sarcalumenin proteoforms, and cardiac calcium handling  
**Active protocol:** Modular `2.0-pre-host`; final host-specific protocol to be externally timestamped before Stage 1 and confirmatory unblinding  
**Archived baseline:** [PREREG v1.2](../paper/archive/preregistered_protocol_v1.2.md), 18 December 2026; historical, not the active execution plan  
**Application status:** Scientific draft for adaptation with an eligible host laboratory; no host capability, empirical assay performance, or funding outcome is asserted.  
**Partner overview:** [16-page PDF](../docs/project-overview.pdf).

## Executive proposal

A common one-base deletion in **SRL**, rs58255304, changes the reading frame of the long sarcalumenin isoform and is associated with cardiac molecular and QRS signals. The central unresolved question is causal and experimentally tractable: **does the INS/reference allele, relative to DEL, reduce full-length 932-aa sarcalumenin and reroute RNA/protein production toward an 857-aa product in human cardiomyocytes?**

Thale will answer that question by reciprocal precision editing in two donor hiPSC backgrounds, sequence-specific RNA and protein assays, and independent clone-level inference. A conditional second stage will test whether the molecular lesion alters SERCA2a abundance/stability and calcium reuptake during chronic tachycardic stress. Proteoform-matched rescue is a separately gated stretch aim, not an assumed part of the base award.

The project is designed to produce a useful public result at each stage: a mechanism-resolving minigene and assay package, a causal molecular result even if the functional phenotype is absent, and—only if justified—a stress-physiology result. It will not equate a human proteoform shift with whole-gene knockout, an aging model, clinical benefit, or geroprotection.

## Preliminary work already completed

### Sequence-locked molecular reconstruction

The offline sequence audit reconstructs four reference-relative products: **932, 857, 486, and 473 aa**. Saved Ensembl/RefSeq records, CDS-aware translation, independent HGVS checks, and SHA-256 manifests lock the exact inputs. The 857-aa reconstruction matches `NP_001422369.1`. The audit identifies diagnostic 932-aa and 486-aa peptides and shows why the 857-aa junction needs a separate analytical strategy. These are sequence reconstructions, not measurements of abundance or stability.

![SRL locus, competing splice routes, and four sequence-locked proteoforms](../analysis/figures/srl_locus_proteoforms.svg)

### Exploratory model triangulation is complete

All predictors used the same REF-verified locked deletion, `chr16:4206754 TC>T` / `NC_000016.10:g.4206759del`. Raw outputs, versions, annotations, alignment rules, and reproduction code are preserved.

| Model/context | Prespecified readout | REF/INS → DEL | Interpretation and limit |
|---|---|---:|---|
| SpliceAI 1.3.1 | Upstream donor `chr16:4206953` (`+199`) | 0.443341 → 0.301954; Δ = −0.141387 | Lower predicted donor probability; not measured junction use |
| Pangolin 1.0.2, heart | Same upstream donor | 0.160918 → 0.120462; Δ = −0.040456 | Same direction in all four tissue outputs; scores are not isoform proportions |
| AlphaGenome 2, left-ventricle observed track | Upstream junction `chr16:4204634-4206952:-` | 0.206815 → 0.163674; log(DEL/REF) = −0.233943 | Directionally concordant, but predicted counts are low and fragile |
| MMSplice 2.3.0 | Long-exon inclusion | `delta_logit_psi = +0.0266048` | Near-zero and not a direct test of the upstream junction |

SpliceAI and Pangolin also predict strengthening of the competing full-exon donor at `chr16:4206727` (`−27`): SpliceAI **+0.037750**, Pangolin heart **+0.176961**. AlphaGenome predicts the upstream-junction direction as REF > ALT in all three examined cardiac contexts, while its RNA-direction predictions vary by context. This convergence prioritizes direct junction assays; it is **not independent biological confirmation**. Length-matched one-base-deletion controls and known splice controls remain necessary. See the [AlphaGenome report](../analysis/model_predictions/alphagenome_results.md) and [splice-triangulation report](../analysis/model_predictions/splice_triangulation/splice_triangulation.md).

AlphaGenome also exposes a model-feasibility warning rather than hiding it: the target-junction predicted count is approximately **0.0019** in the `heart regular cardiac myocyte` context versus **0.2068** in left-ventricle myocardium. This is not an hiPSC-CM expression measurement, but it motivates a direct Stage 0 long-exon expression gate.

### Public evidence audit

The [35-claim evidence audit](../analysis/evidence_audit/conjecture_281_evidence_audit.md) separates source verification, computational reproducibility, and causal inference:

- gnomAD v4.1.1 genotype counts reproduce **22.7653% INS/INS** among genotyped genome participants.
- Young et al. Supplementary Data 8 verifies DEL effects of **+0.0267 SD** and **+0.2097 ms** in separate multi-ancestry analyses (variant-specific N = **142,414**), corresponding to approximately −0.2097 ms per INS/reference allele. European variant-specific N = **172,518**; the catalog's **212,199** is the study-wide European maximum.
- Open Targets 26.09 verifies QRS/left-ventricle exon colocalization (**H4 = 0.9963335**), but rs58255304 has **PIP = 0.2400639** and **CLPP = 0.2037822**. Locus-level colocalization does not identify the causal variant.
- Suhre et al. plasma mass spectrometry verifies an association at linked **rs9924822**, not a causal rs58255304 test. `ALYADTAPQDK` does not distinguish 932-aa from 857-aa protein.
- The conjecture-specific 0.39 allele-specific RNA estimate, splice-read counts, and long-read classifications still require a frozen sample manifest and read-level reproduction.

The SRL–SERCA2a stress rationale also has direct experimental precedent. [Yoshida et al. 2005](https://doi.org/10.1074/jbc.M406618200) found impaired SR calcium handling in SRL-deficient mice. [Shimura et al. 2008](https://doi.org/10.1093/cvr/cvm019) linked SRL to SERCA2a interaction, stability, and pressure-overload response. After endurance training, [Jiao et al. 2009](https://doi.org/10.1152/ajpheart.00946.2008) reported a **30% SERCA2a decrease** in SRL-knockout hearts versus a **59% increase** in WT. [Jiao et al. 2012](https://doi.org/10.1016/j.ceca.2011.10.003) connected SRL loss to SERCA2 decline and dysfunction in senescent mice. These whole-gene mouse studies motivate H3 and the cardiac-resilience context; they do not establish human 932/857 proteoform-specific effects or geroprotection.

### Statistical calibration rather than a single optimistic power claim

The original 500-fit normal-reference scenario gave **85% power** under hypothetical SDs of 0.10/0.10/0.05. [Calibration v2](../analysis/power_calibration_v2/power_calibration_v2.md) subsequently showed that normal-reference small-sample inference is anti-conservative: **8.00% null rejection** and **92.00% coverage** for three clones per cell. Balanced clone-level t(8) inference gave **5.10% rejection**, **94.90% coverage**, and **77.84% power** for a 20% reduction; four clones gave **90.23% power** under the same assumptions.

These are hypothetical scenarios, not final design guarantees. The completed [power sensitivity v3](../analysis/power_sensitivity_v3/power_sensitivity_v3.md) now covers 20%/35%/50% effects and 64 scenarios with 20,000 simulations each, over a grid in which **clone SD and batch SD move together** from 0.10 to 0.25 on the log scale at a fixed technical SD of 0.05. For a 20% H1/H2 effect, three-clone power falls from **76.86% at SD 0.10** to **44.97% at 0.15** and **28.27% at 0.20**; four-clone values are **90.73%, 60.19%, and 38.52%**.

The sensitivity 76.86% and the calibration-v2 77.84% are **two independent Monte Carlo estimates of the same quantity**, not two different results: the exact noncentral-t value for that scenario is **77.27%**, and both runs bracket it within Monte Carlo error. Every simulated cell in the grid is reported alongside its analytic reference in the committed `theoretical_power` column.

**The 20% effect is a conservative detection floor, not the predicted effect.** The conjecture's own human RNA estimate is a long-exon allelic ratio of 0.39, roughly a 61% reduction, with 92% of reference-assigned adult long reads encoding a shortened product. Against effects of that magnitude the registered design is not the binding constraint: at a 50% reduction, three-clone power is **98.88% at SD 0.20** and **92.49% at SD 0.25**, and four clones give **99.90%** and **98.53%**. The design is therefore underpowered only for effects far smaller than the conjecture predicts, which is the intended direction of conservatism. No protein effect size is assumed from an RNA ratio, and the registered minimum effect is unchanged.

**H3 is the power-limited hypothesis, and H2 is limited by analytical feasibility rather than power.** H1 is well powered for the effects the conjecture implies. H2 carries an additional analytical-feasibility constraint, and its final power is **undetermined** until the protein effect size and between-batch assay variance are measured. A prespecified screen (eight protease rules, 108 scored candidates) finds no 857 junction peptide that passes it, so positive-mode targeted bottom-up MS is not supported as a reliable primary readout; the subtraction workaround measures the wrong quantity, since the 932/857 shared prefix lies inside the 486-aa product and the shared suffix inside the 473-aa product, making `total − 932` equal `857 + 486 + 473`. All four products separate by intact mass, so the proposed primary readout is intact or middle-down LC-MS after deglycosylation, with PRM on `AEEPEEGHQGR` as the orthogonal 932 anchor. That is demonstrated in principle and unvalidated in practice; gates P0 and P1 of the [proteoform assay feasibility plan](../protocol/proteoform_assay_feasibility_v1_0.md) are answerable on recombinant standards and unedited parental lines, before submission. No protein effect size is inferred from the RNA ratio. Under the paired H3 response model, a 20% interaction has only **48.74%/63.70%** power for three/four clones at response SD 0.10; a 50% interaction at response SD 0.20 reaches **85.52%/95.39%**. Pairing removes intercept variation but not stress-response heterogeneity. Before confirmatory unblinding, the host team must complete blinded variance review, final-layout simulations, and prospective approval of the [statistical addendum](../protocol/statistical_analysis_addendum_v1_0.md). A single Kenward–Roger fixture is only an implementation check, not calibration.

![Power sensitivity across H1/H2 and paired H3 scenarios](../analysis/figures/power_sensitivity_v3_heatmap.svg)

## Stage-Gate experimental plan

All gate thresholds, assay definitions, and deviations will be timestamped before genotype unblinding. Failure at a gate triggers a prespecified report or scope reduction, not silent endpoint substitution.

### Stage 0 — Feasibility and mechanism de-risking (months 0–2)

Run in parallel with host-line onboarding and initial editing design:

1. **Native-model expression gate.** Quantify the long exon, full-exon junction, and upstream junction in the actual donor hiPSC-CMs across a prespecified maturation series. Confirm amplicon identity by sequencing. Require detection above a validated blank/LoQ in independent differentiation batches before committing to the native H1/H2 endpoint.
2. **Maturation and identity gate.** Lock days post-differentiation, metabolic/maturation conditions, and cardiac purity with the host laboratory. The proposed minimum is **≥85% cTnT-positive cells**, with ACTN2/cTnT and SR-marker characterization; any alternative threshold must be approved prospectively. Record SERCA2a, RYR2, CASQ2, and relevant NCX context rather than assuming adult-cardiac physiology.
3. **Minigene mechanism test.** Compare the locked G-run states and prespecified length-matched controls in a minigene/native-sequence assay. This provides a rapid mechanistic result even if native hiPSC-CM expression is inadequate; it does not replace the native-locus causal test.
4. **Proteoform assay gate.** Develop two sequence-specific 932-aa readouts, direct 857-junction detection, explicit 486-aa search, and an independent intact or size-resolved method. Establish LoD/LoQ, recovery, linearity, digestion repeatability, and technical log-scale SD before biological comparisons.
5. **Editing-feasibility gate.** Inspect local pegRNA/PAM options and homopolymer-specific failure modes; sequence donor haplotypes and lock structural on-target QC. Heterozygous INS/DEL clones may provide a supportive within-clone allele-specific RNA test, but do not replace the registered homozygous reciprocal comparison.

**Go to Stage 1:** the native long-exon/junction assays are detectable and sequence-confirmed, the cardiac maturation/purity criteria are met, and the editing/QC route is feasible.  
**No-Go or redesign:** if the long exon is not measurable under the locked maturation conditions, report the minigene and feasibility result and do not claim a native-cardiomyocyte molecular test. A different model requires a prospective amendment.

### Stage 1 (Unified Stage 1A / 1B) — Replication & causal molecular test of H1/H2 (initial RNA by month 6; full H2 by months 7–9)

*Stage-numbering crosswalk with [`../protocol/confirmatory_validation_of_conjecture_281.md`](../protocol/confirmatory_validation_of_conjecture_281.md):* **Stage 1A (Layer 1)** measures baseline Conjecture 281 RNA and protein endpoints across unedited `INS`/`DEL` donor lines; **Stage 1B (Layer 2)** executes the reciprocal isogenic prime-editing causal test below; **Stage 2 (Layer 3)** tests conditional chronic-stress functional endpoints.

- Reciprocal one-base editing in two donor backgrounds; at least three independently edited clones per background-genotype cell.
- Two independent differentiations per clone and two technical measurements per batch; technical replicates are not independent genetic replication.
- Equal-weight average of the two background-specific genotype effects on the log scale, with background-specific estimates and interaction always reported.
- Direct full-exon and upstream-junction RNA assays, allele-specific RNA analysis where informative, long-read isoform structure, and explicit mapping-bias controls.
- Independent 932-aa peptide and intact/size-resolved evidence; direct 857-junction detection and 486-aa search. RNA cannot substitute for a failed protein-identity endpoint.

**Protein denominator clarification before activation.** The phrase “normalized to total SRL” in the prior `protocol/study.yml` primary-endpoint name will not be interpreted after seeing results. It does not appear in archived v1.2, whose only use of “total SRL” refers to transcripts. A prospective assay addendum — now drafted in [`../protocol/h2_primary_estimand_addendum_v1_0.md`](../protocol/h2_primary_estimand_addendum_v1_0.md) (`status: proposed_owner_selected_pending_pi_and_stage0`, proposing `fmol SRL-932 / µg total protein` in the SR-enriched fraction, paired with [`../protocol/sr_enrichment_sop_DRAFT_v0_1.md`](../protocol/sr_enrichment_sop_DRAFT_v0_1.md)) — must be approved by the PI, proteomics facility, and Stage 0 gate before unblinding. For planning, the panel distinguishes:

1. absolute 932-aa abundance normalized to cardiomyocyte/SR markers and total protein;
2. the within-long-form ratio **932/(932+857)**, measured independently of RNA amount;
3. ratios involving the 473-aa short isoform as separate secondary measurements.

The proposed operational primary readout is absolute 932-aa abundance with the within-long-form ratio as a key secondary endpoint; this clarification requires prospective approval because it must not silently rewrite v1.2.

**Assay risk mitigation.** The acidic candidate 857 AspN peptide is not assumed to be adequate in positive-mode ESI-PRM. Backup routes include alternative proteases, a junction-spanning middle-down peptide, and negative-mode evaluation where technically justified. PNGase F/Endo H deglycosylation will be evaluated before SDS-PAGE/capillary-Western or middle-down analysis, with glycosylation-aware controls. Two peptides from one digest remain one analytical method.

**Go to Stage 2:** a reproducible molecular change is supported by the locked RNA/protein assays and the chronic-pacing model passes calibration.  
**Stop at a complete molecular publication:** if H1/H2 are refuted, materially heterogeneous, or analytically non-evaluable, report that result without escalating to an unsupported functional claim.

### Stage 2 — Conditional chronic-stress test of H3 (months 6–9, gated on the Stage 1B H1 RNA readout)

Each differentiation batch will be split into paired **1-Hz control** and **3-Hz chronic-stress** fractions wherever the host platform permits. The paired split is designed to isolate the genotype-by-stress interaction from between-differentiation noise; plate and batch layout will be frozen and included in final simulations.

Before genotype unblinding, calibrate pulse parameters, sustained capture, viability, apoptosis, synchrony, and nonspecific injury. Chronic pacing is a tachycardic-stress challenge, not an exercise or aging model. Measure SERCA2a abundance and half-life separately, SERCA-dependent calcium-transient decay, caffeine-releasable SR calcium, and relaxation under a common acute recording protocol.

**No-Go:** inadequate sustained capture or unacceptable nonspecific injury prevents a valid H3 comparison. The molecular result remains publishable and is not relabeled as functional evidence.

### Stretch aim — Proteoform-specific H4 rescue (separately funded/gated)

Only a confirmed, reproducible H3 defect and adequate additional resources justify 932-versus-857 rescue. Constructs must be matched for abundance, localization, SR targeting, and stability before functional rescue is interpreted. H4 is excluded from the base $120,000 critical path rather than being promised within an infeasible scope.

## Why this matters

The base project converts a plausible but unresolved human-genetic conjecture into a direct causal molecular experiment. Its value does not depend on finding a functional defect:

- **Positive molecular result:** identifies a causal role for a common frameshift in human SRL RNA/protein production.
- **Null or heterogeneous result:** constrains the conjecture and prevents overinterpretation of locus-level genetic colocalization.
- **Conditional functional result:** tests whether the molecular change affects SERCA2a-dependent calcium handling under sustained demand.
- **Methods output:** releases sequence locks, assay-validation data, batch manifests, analysis code, negative results, and a reusable benchmark for testing AI-generated biological hypotheses.

Geroscience relevance is limited to possible cardiac-resilience mechanisms after molecular and functional results. The project does not claim a validated geroprotector.

## Base cash budget — planning envelope

The official award is $120,000 cash, including up to $20,000 indirect costs. This allocation is a feasibility plan, not a vendor quotation; H4 is outside it.

| Base-award component | Planning amount |
|---|---:|
| Reciprocal editing, clone generation, donor haplotypes, and structural QC | $25,000 |
| hiPSC-CM differentiation, maturation, purity, and independent batches | $20,000 |
| Targeted proteomics, heavy standards, deglycosylation, and independent size-resolved analysis | $20,000 |
| Long-read RNA-seq, junction assays, and dPCR | $12,000 |
| Paired chronic pacing and calcium imaging | $13,000 |
| Stage 0 minigene, controls, and consumables | $10,000 |
| **Direct-cost subtotal** | **$100,000** |
| Institutional indirect costs | **Up to $20,000** |
| **Total cash envelope** | **$120,000** |

**Personnel assumption:** these are not reagent-only estimates. Collectively, the experimental packages are intended to include approximately **0.4–0.5 FTE** of postdoctoral/RA/technical effort, applicable fringe, and core-facility charges within the $100,000 direct-cost subtotal. The host finance office must reallocate each package into institutional salary, fringe, consumables, and service categories before submission; no additional full-time salary is assumed outside this envelope.

Submission requires actual host quotations and a critical-path review. If orthogonal protein identity or the registered replication cannot be funded, the limitation will be explicit; the endpoint will not be silently weakened.

## Planned use of $100,000 Claude credits

Claude credits support auditable computation and reporting, not autonomous changes to hypotheses or decision rules:

1. **Reproducible public-RNA workflows:** frozen manifests, donor/tissue inclusion, read-level junction and allele-specific analyses, WASP-equivalent mapping-bias controls, and donor-level models for the four inventoried SRA projects (190 runs; approximately 2.61 trillion bases before conjecture-specific filtering).
2. **Assay and QC verification:** structured checks of mass-spectrometry, electrophysiology, pacing-capture, and exclusion records against locked acceptance rules, with human sign-off.
3. **Reproducible deviation and evidence audits:** cross-file assertions, checksums, source-to-claim traceability, and dated deviation reports.
4. **Open AI-hypothesis benchmark:** a reusable package showing how model triangulation, public-evidence verification, prospective causal experiments, and negative results are kept distinct.

All AI-assisted outputs used scientifically will be versioned, checked against raw records, and reviewed by the responsible investigators.

## Risk and mitigation register

| Risk | Early indicator | Prespecified mitigation |
|---|---|---|
| Long SRL exon inadequately expressed in hiPSC-CM | Junction below validated LoQ across maturation conditions | Quantified against public RNA-seq in [Stage 0 feasibility](../analysis/stage0_feasibility/stage0_feasibility.md): all three competing junctions are detected in public hiPSC-CM RNA-seq and 53.8% of 707 samples have a long-exon read, but tissue equivalence remains unresolved; median depth is 2 junction reads per hiPSC-CM sample, so junction dPCR rather than bulk RNA-seq is the primary assay plan. Stage 0 maturation series; sequence-confirmed junction assays; minigene run in parallel; stop native-locus claim if expression remains inadequate |
| Immature SR/calcium phenotype | Low SR-marker context or unreliable pacing response | Lock maturation and purity; characterize SERCA2a/RYR2/CASQ2/NCX context; do not generalize to adult myocardium |
| 932/857 protein ambiguity | Missing junction evidence or discordant intact result | Independent methods, heavy standards, alternative proteases/middle-down routes, and deglycosylation; endpoint non-evaluable if identity fails |
| Homopolymer editing byproducts | Mixed indels, second-allele changes, rearrangements | pegRNA/PAM feasibility review, deep on-target and structural QC, independent clones; ASE as supportive evidence only |
| Optimistic variance or shared batches | Blinded SDs above planning values or shared within-cell batches | Effect/variance grid, final-layout simulation, frozen batch manifest, four-clone expansion only under the prospective rule |
| Underpowered H3 interaction | Large between-batch stress variability | Paired 1-Hz/3-Hz split within batch and H3-specific power calibration |
| Over-scoping | H4 competes with H1–H3 resources | H4 removed from base critical path and activated only as a separately resourced stretch aim |

## Timeline and public deliverables

- **Months 0–2:** host-specific feasibility, maturation series, minigene, assay and editing gates.
- **Months 2–6:** reciprocal editing, structural clone QC, initial H1 RNA/ASE experiments, and continued analytical validation.
- **Month 6 public deliverable:** Stage 0 minigene/feasibility results, validated assays, verified isogenic clones, and initial RNA/ASE data; completion of full H2 proteomics is **not** promised by this date.
- **Months 6–9:** complete orthogonal H2 proteomics and locked molecular analysis; conduct conditional paired H3 experiments and final locked analysis.
- **After base award / separately resourced:** H4 rescue only if its scientific gate is met.

Positive, negative, inconclusive, and non-evaluable outcomes will be released with dated deviations. Public release is targeted within six months of award in accordance with the program's sharing expectation.

## Safety, eligibility, and governance

The work uses established human hiPSC lines, precision genome editing, cardiomyocyte culture, targeted proteomics, and calcium imaging. Any viral vectors in the optional rescue stage require approved biosafety procedures. No human intervention, identifiable recruitment, pathogen enhancement, or engineering of infectious agents is proposed.

According to the [official Grants FAQ](https://conjectures.claude.com/grants-faq), read 19 December 2026, applicants must be researchers at academic or nonprofit institutions, including universities, hospitals, and research institutes; for-profit companies are not eligible. An eligible Claude Team or Enterprise account and institutional signatory are required. Applications are reviewed on a rolling basis beginning in January 2027, and each conjecture closes when a group is selected or Anthropic begins testing it.

Operational conditions that shape the submission sequence rather than the science:

- **The applicant need not be the PI.** Postdocs and students may apply with their PI's approval, so an eligible host PI is required as approver and scientific lead, not necessarily as the named applicant.
- **The signatory cannot be the applicant or the PI.** It must be someone authorized to sign for the institution, normally through the grants or sponsored-research office.
- **Program terms must be signed before review begins**, not at award. An application is not reviewable until the institution has signed, and the terms are non-negotiable. This is a lead-time dependency that runs in parallel with host recruitment, not after it. One signature covers later applications from the same Claude organization.
- **The application itself is a short form**, asking what will be tested, how, why this laboratory is suited to this specific conjecture, plus a safety question and the signatory. This document and the repository are supporting material and the public record, not the submission text. The stated review criteria are scientific rigour and impact, feasibility, team expertise, and a commitment to sharing results openly.
- **Applications are not confidential**, and Anthropic states that its own work may overlap with what is proposed. Nothing in this project depends on confidentiality; all artifacts are already public.
- **Indirect costs are a ceiling, not a fixed charge.** If the host institution requires less than the $20,000, the balance may be repurposed to research, releasing up to $20,000 of additional direct cost against the budget below.
- **Progress can be converted into a larger award.** Grantees who share initial progress publicly may apply for larger awards. The month-six public deliverable is therefore also the gate through which the separately resourced H4 rescue aim could be funded.
- Published tests of a conjecture do not qualify; new experiments and unpublished data intended for public release do. The Life Sciences Verification Program is recommended but not required.

Conjecture 281 was published **17 December 2026** and carried an active application route when last checked on **19 December 2026**. Because applications close once a group is selected or Anthropic begins testing the conjecture itself, submission timing is a live constraint.

## Readiness: repository complete versus host-dependent

**Ready in the repository**

- Modular `2.0-pre-host` execution documents, with v1.2 preserved unchanged in `paper/archive/` and final external freezing required before Stage 1 and confirmatory unblinding.
- Offline sequence lock and four-product FASTA resources.
- Completed exploratory AlphaGenome 2 and SpliceAI/Pangolin/MMSplice outputs with raw files and limitations.
- Thirty-five-claim evidence audit, QRS source reconciliation, and public-data provenance.
- Hierarchical simulations, calibration v2, shared-batch stress test, 64-scenario power sensitivity v3 including paired H3, and a proposed—not active—statistical addendum.
- [Pre-host computational design package](../analysis/prehost_design/): RNA assay candidates, proteomics execution specifications, synthetic LC-MS pipeline tests, GRCh38 editing inventory, and sequence-based binder triage; none is laboratory validation.
- [Executed single-fixture R/lmerTest check](../analysis/statistical_validation/); final-layout calibration remains host-dependent.
- Cross-artifact consistency tests and open-science release rules.
- [Host review packet](host_review_packet.md) for a prospective Lead PI: reading paths by time budget, a per-claim status table, the entry/exit decision tree, [21 answered reviewer objections](reviewer_objections.md), a [capability questionnaire](host_capability_questionnaire.md) keyed to gates G1–G6 and P0a–P5, a non-binding [terms sheet](collaboration_terms_sheet.md) covering data, authorship, IP and exit, and a [regulatory checklist](regulatory_checklist.md) with approval owners and lead times. The packet asserts no laboratory capability and obtains no approval; it exists so that a host review starts from the open items rather than from an introduction.

**Required from the host team before submission/activation**

1. Eligible PI, laboratory, and Claude organization, plus an institutional signatory who is neither the applicant nor the PI. The signature on the program terms must be obtained early, because review cannot begin without it.
2. Donor identifiers, local haplotypes, editing/QC plan, and demonstrated hiPSC-CM maturation capability.
3. Vendor quotations and a feasible Stage 0–2 critical path within the base budget.
4. Empirical assay-feasibility data and prospective approval of endpoint-denominator clarification.
5. Prospective statistical-addendum approval, frozen batch/plate/randomization manifest, blinded variances, and final-layout calibration.
6. Calibrated pacing/capture/viability criteria and final-layout H3 paired-design power recalibration using blinded response variances.
7. Final novelty review, and re-confirmation that Conjecture 281 is still open for applications. It was open as of 19 December 2026; this must be re-checked immediately before submission, since the conjecture closes once a group is selected or Anthropic begins testing it.
8. The short application form itself, drafted from this document: what will be tested, how, why the host laboratory is suited to this conjecture, and the safety question.
