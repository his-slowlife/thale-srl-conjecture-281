# Thale × Claude Conjecture 281

**Preregistered experimental protocol for a causal test of a common human SRL frameshift affecting sarcalumenin isoforms and cardiac calcium handling.**

## For prospective academic lab partners — start here

**Goal:** a reciprocal isogenic test of SRL RNA processing and 932/857/486-aa proteoforms, followed by conditional SERCA2a/calcium analysis under chronic tachycardic stress.

- **[Project overview](grant/project_overview.md)** — current partner-facing narrative; also available as an [11-page PDF](docs/project-overview.pdf).
- **[Stage 0 public-RNA feasibility](analysis/stage0_feasibility/stage0_feasibility.md)** and **[assay plan](protocol/stage0_assay_plan_v1_0.md)** — exploratory public-data limits and the proposed junction-assay gates.
- **[H2 proteoform-assay feasibility](protocol/proteoform_assay_feasibility_v1_0.md)** and **[proteomics facility brief](grant/proteomics_technical_brief.md)** — sequence-specific measurement limits and the two standards-first pilots.
- **[Collaboration brief](grant/collaboration_brief.md)** — concise entry point for a Lead PI and host institution.
- **[Stage-Gate application](grant/anthropic_application.md)** — scope, decision gates, timeline, risk register, and budget.
- **[Exploratory triangulation](analysis/model_predictions/splice_triangulation/splice_triangulation.md)** — completed SpliceAI/Pangolin/MMSplice analysis, with AlphaGenome 2 linked separately.
- **Planning envelope:** $120,000 cash plus $100,000 Claude credits, subject to eligibility and competitive review.
- **Host role:** eligible PI/institution, donor hiPSC lines, precision editing and structural QC, maturing hiPSC-CMs, orthogonal proteomics, and paired pacing/calcium imaging.

![SRL locus and four sequence-locked proteoforms](analysis/figures/srl_locus_proteoforms.svg)

## Status

**Protocol version 1.2.** The repository contains the scientific protocol, offline sequence snapshots, checksum manifests, full hierarchical power simulations, consistency tests, and scientific narrative for an Anthropic Exploration Grant. **No new biological results are reported.** Separate supplementary reports contain exploratory AlphaGenome 2 and SpliceAI/Pangolin/MMSplice predictions; these are not confirmatory evidence and are not incorporated into H1–H4. A systematic public-evidence audit separates verified source values, computational reproducibility, and unresolved claims.

Two dated feasibility supplements ask whether the study's two endpoints can be measured at all. [Stage 0](analysis/stage0_feasibility/stage0_feasibility.md) finds the long exon expressed in hiPSC-CM with depth as the binding constraint, and claims no equivalence with adult myocardium. The [proteoform assay screen](analysis/proteoform_assay/) finds no viable positive-mode junction peptide for the 857-aa product and moves H2 to intact or middle-down MS. **The computational package is validated; the experimental assays are not.** Nothing in this repository measures anything in a cell. The reviewed snapshot is tagged `v1.0.1-computational`.

This is a **preregistered experimental protocol / Stage 1 Registered Report proposal**, not a formally accepted Registered Report. Formal Stage 1 status requires journal peer review before confirmatory results are known. The protocol is version-controlled here and is **not deposited in an external registry**; that deposit belongs to the PI-approved revision described below.

### Protocol v1.2 versus later supplements

Protocol v1.2 is recorded at Git blob SHA-1 `c7109b913c9294ac8b27ae7d123817f64ae1dd32` and is not edited in place. Later work is published as dated supplements, so every divergence is visible rather than silent, and the crosswalk below is that record.

It is a pre-data working draft, not an externally registered freeze. A freeze exists to stop hypotheses, endpoints and decision rules from moving once data could move them; no biological data exist here and no host PI has approved the design, so revision at this stage is ordinary pre-experimental work rather than a breach. The version deposited to an external registry is the one the PI co-signs before Stage 1, carrying the host's cell lines, assays and batch layout. Until then, statements in v1.2 must be read with this crosswalk rather than treated as current execution status.

| v1.2 text | Current dated supplement | Status |
|---|---|---|
| AlphaGenome 2 “has not been run” | [AlphaGenome 2 report](analysis/model_predictions/alphagenome_results.md), 18 December 2026 | Completed exploratory predictions; no H1–H4 change and no biological replication |
| Original 500-simulation, normal-reference power summary | [Power calibration v2](analysis/power_calibration_v2/power_calibration_v2.md) | Completed exploratory calibration; original 85% scenario is historical, not final calibrated power |
| Single low-variance planning point | [Power sensitivity v3](analysis/power_sensitivity_v3/power_sensitivity_v3.md) | Completed 64-scenario effect/variance grid and paired-H3 analysis; no design-rule change |
| Normal mixed-model contrast as primary inference | [Statistical Analysis Addendum v1.0](protocol/statistical_analysis_addendum_v1_0.md) | Clone-level Student t inference is proposed, **not active**, pending prospective approval and final-layout calibration |
| Broad H1–H4 experimental narrative | [Stage-Gate grant plan](grant/anthropic_application.md) | H1/H2 form the base molecular test; H3 is conditional; H4 is a separately resourced stretch aim |
| “AspN-PRM is a candidate only” for the 857-aa junction | [Proteoform assay feasibility v1.0](protocol/proteoform_assay_feasibility_v1_0.md) and its [screen](analysis/proteoform_assay/) | A prespecified eight-protease screen finds **no** viable positive-mode junction peptide, AspN included, so bottom-up leaves the primary position; intact or middle-down becomes the justified strategy, supported by calculation and unvalidated in matrix. Frozen text already held that subtraction is not confirmatory; the screen shows it measures a different quantity, since `total − 932` equals `857 + 486 + 473`. Gates P0a, P0b and P1 need no edited clones |
| Native long-exon expression in the model assumed, untested | [Stage 0 public RNA-seq feasibility](analysis/stage0_feasibility/stage0_feasibility.md) and its [assay plan](protocol/stage0_assay_plan_v1_0.md) | The long exon is expressed in hiPSC-CM and depth, not absence, is the binding constraint. **No equivalence with adult myocardium is claimed**, and the one interval excluding zero is not robust across endpoint definitions and sample inclusion rules. Assay plan with LoD, LoQ, recovery and six gates exists, unexecuted |
| No systematic source-to-claim audit in the frozen text | [Conjecture 281 evidence audit](analysis/evidence_audit/conjecture_281_evidence_audit.md) and [35-row claim matrix](analysis/evidence_audit/claim_evidence_matrix.csv) | Completed computational source verification; unresolved causal claims remain unresolved |
| No multi-model splice triangulation in the frozen text | [SpliceAI/Pangolin/MMSplice report](analysis/model_predictions/splice_triangulation/splice_triangulation.md) | Completed exploratory model comparison; no biological confirmation and no H1–H4 change |

Later supplements do not silently alter the hypotheses, endpoints, or decision rules of v1.2; each divergence appears above with its date, and a revision that changes them must do the same. Any operational clarification, including the protein-denominator definition, requires prospective approval before confirmatory unblinding.

## Scientific question

Does the common human SRL variant **rs58255304** causally reduce intact 932-aa long-form sarcalumenin, increase the predicted 857-aa proteoform, and alter **SERCA2a-dependent calcium handling under chronic tachycardic stress**?

The project tests [Claude Conjecture Genome Gazing 281](https://conjectures.claude.com/genome-gazing/281) and separates three levels of claim:

1. **Molecular:** SRL RNA processing and proteoform production.
2. **Functional:** SERCA2a stability and calcium reuptake under basal and chronic-pacing conditions.
3. **Geroscience interpretation:** possible relevance to cardiac resilience and age-related loss of reserve. This is not a demonstration of a geroprotector or clinical benefit.

## Computational validation in version 1.2

### Offline sequence lock

The sequence audit runs entirely from committed snapshots. Ensembl sequence endpoints do not accept version suffixes, so transcript versions are locked by lookup metadata, saved sequences, and SHA-256 checksums. HGVS is cross-checked against independent Ensembl and NCBI snapshots.

```bash
python3 analysis/derive_srl_products.py --output derived
```

The script verifies annotated CDS starts, derives 932-, 857-, 486-, and 473-aa sequences, compares them with committed FASTAs, and checks diagnostic-peptide positions. The sequences are unambiguous **relative to the locked reference records**; expression and protein stability remain unknown.

### Full hierarchical power simulation

The simulator generates `background → genotype → clone → differentiation batch → technical measurement` data and fits the planned mixed model. The primary estimand is the **equal-weight average of the two background-specific genotype effects**, with background-specific estimates and interaction always reported.

```bash
python3 -m pip install -r analysis/requirements.txt
python3 analysis/power_planning.py --simulations 500 --output results/power.json
```

Under the planning scenario of three clones per background-genotype cell, two batches per clone, two technical measurements per batch, and clone/batch/technical SDs of 0.10/0.10/0.05, the original 500-fit normal-reference scenario gave **85% power** among valid fits. This is a historical preliminary scenario, not an empirical guarantee.

The completed [power calibration v2](analysis/power_calibration_v2/power_calibration_v2.md) provides 5,000 actual REML fits per primary scenario and 10,000 clone-level simulations. It confirms anti-conservative normal inference: **8.00% null rejection and 92.00% coverage** for three clones. Balanced clone-level t(8) inference gave **5.10% null rejection**, **94.90% coverage**, and **77.84% power** for the homogeneous 20% reduction. Four clones gave **90.23% clone-level power** under the same hypothetical variances, but this does not alter the frozen blinded-review expansion rule. Shared-batch scenarios and parametric-bootstrap sensitivity are reported separately; Kenward–Roger external validation remains pending.

The completed [power sensitivity v3](analysis/power_sensitivity_v3/power_sensitivity_v3.md) adds **64 scenarios × 20,000 simulations** across 20%/35%/50% effects, over a grid in which **clone SD and batch SD move together** from 0.10 to 0.25 at a fixed technical SD of 0.05. For a 20% H1/H2 effect, three-clone power falls from **76.86% at SD 0.10** to **28.27% at SD 0.20**; four-clone values are **90.73%** and **38.52%**. The paired H3 model removes clone/batch intercepts but retains response heterogeneity: a 20% interaction has **48.74%/63.70%** power for three/four clones at response SD 0.10. These exploratory results strengthen the case for blinded variance review; they do not change the registered design.

Two points keep these numbers from being misread. First, the **76.86%** above and the **77.84%** from calibration v2 are two independent Monte Carlo estimates of the *same* scenario, whose exact noncentral-t value is **77.27%**; they are not conflicting results, and each simulated cell is published next to its analytic reference in the `theoretical_power` column. Second, 20% is a conservative **detection floor**, not the predicted effect: the conjecture reports a long-exon allelic ratio of 0.39, about a 61% reduction. At a 50% reduction, three-clone power is **98.88% at SD 0.20** and **92.49% at SD 0.25**. The molecular test is thus robust across the plausible variance range for the effects actually conjectured, while **H3 remains the power-limited hypothesis** and stays conditional. H2 carries an additional analytical-feasibility constraint rather than a power one, and its final power is undetermined until the protein effect size and between-batch assay variance are measured. A prespecified peptide screen does not support positive-mode bottom-up MS as a primary readout for the 857 proteoform, and the subtraction workaround measures the wrong quantity because `total − 932` equals `857 + 486 + 473`. All four products separate by intact mass, so intact or middle-down MS is the justified next strategy, demonstrated in principle and unvalidated in practice. No protein effect size is inferred from an RNA ratio.

![Power sensitivity for H1/H2 and paired H3](analysis/figures/power_sensitivity_v3_heatmap.svg)

## Systematic evidence audit

The [Conjecture 281 evidence audit](analysis/evidence_audit/conjecture_281_evidence_audit.md) and its [35-row claim matrix](analysis/evidence_audit/claim_evidence_matrix.csv) distinguish source verification from causal inference.

- gnomAD v4.1.1 genotype counts were recomputed from public VCFs: **17,298/75,984 = 22.7653% INS/INS** in genomes and **46,065/152,292 = 30.2478%** in exomes.
- Suhre et al. supplementary data verify the rs9924822-T plasma peptide association (**−0.465252 SD**, p = **1.894787×10⁻³²**, n = **1,187**) and a second-cohort protein association. This is neither a causal rs58255304 test nor a 932-versus-857-aa measurement.
- Open Targets 26.09 verifies QRS/LV-exon **H4 = 0.9963335**, but rs58255304 has **PIP = 0.2400639** and **CLPP = 0.2037822**. Colocalization does not identify the causal variant.
- Young et al. Supplementary Data 8 resolves the QRS scale and denominators: DEL is associated with **+0.0267 SD** and **+0.2097 ms** in the multi-ancestry variant-specific analysis (**N = 142,414**, p = **2.487×10⁻¹²**). The European variant-specific N is **172,518**; the catalog's **212,199** is the study-wide European maximum, not a contradictory variant N.
- The 0.39 allele-specific RNA estimate, splice-read counts, homozygote percentages, and long-read classifications remain **not independently recomputed** pending exact sample manifests and read-level code.

The audit adds Jiao et al. 2012 as direct aging-related SRL/SERCA2a literature while retaining the distinction between whole-gene knockout mice and human proteoform-specific effects.

## Supplementary AlphaGenome 2 analysis

The [exploratory AlphaGenome report](analysis/model_predictions/alphagenome_results.md) contains actual model outputs for three cardiac contexts with observed tracks. Its main observations are:

- predicted SRL RNA direction is context-dependent: +0.2257, +0.0449, and −0.0660 log(ALT/REF) in the selected observed tracks;
- the reconstructed upstream junction `chr16:4204634-4206952:-` shows REF > ALT in all three contexts;
- the largest target-junction effect occurs in left ventricle myocardium, with predicted counts 0.2068 REF versus 0.1637 ALT;
- low predicted counts, uncalibrated indel scores, and lack of length-matched controls preclude statistical or biological confirmation.

These outputs are supplementary model predictions, not independent replication, and do not alter the protocol.

## Supplementary splice-prediction triangulation

The [SpliceAI/Pangolin/MMSplice report](analysis/model_predictions/splice_triangulation/splice_triangulation.md) uses the same REF-verified deletion and locked annotations. Raw outputs, exact model versions, checksums, reproduction scripts, and a cross-model table are included.

- At the alternative exon start `chr16:4206953`, SpliceAI donor probability changes from **0.443341 REF to 0.301954 DEL**; Pangolin heart P(splice) changes from **0.160918 to 0.120462**. The target direction is negative in all four Pangolin tissue outputs.
- Both sequence models also predict strengthening of the full-exon donor at `chr16:4206727`; the effect is larger in Pangolin than SpliceAI.
- MMSplice gives a near-zero exon-inclusion `delta_logit_psi = +0.0266048`, which is not a direct test of the upstream junction.
- Raw rather than masked scores are primary for this alternative-splicing question. Indel-padding artifacts and the cross-tissue nature of the standard Pangolin CLI are explicitly documented.

The directional convergence strengthens the rationale for direct junction assays, but remains exploratory model output. It is not independent biological replication, and matched one-base-deletion controls are still required.

## Experimental design summary

- Two donor backgrounds and reciprocal one-base editing; prime editing preferred subject to host validation and homopolymer-specific structural QC.
- At least three independently edited clones per background-genotype cell; supportive heterozygous ASE does not replace the registered reciprocal homozygous comparison.
- Two independent differentiations per clone and two technical measurements per batch.
- Minimum arithmetic: **6 batches per cell, 12 per genotype across backgrounds, 24 across all four cells**.
- Stage 0 directly tests long-exon/junction expression in the actual maturing hiPSC-CM model, with prospectively locked culture age, maturation, and cardiac-purity criteria.
- Two sequence-specific 932-aa peptide readouts plus a separate intact-protein or size-resolved method; deglycosylation is evaluated for size-resolved analysis.
- Direct junction-aware detection of the 857-aa product; acidic AspN-PRM is an unvalidated candidate with alternative-protease and middle-down backups.
- Explicit search for the 486-aa frameshift product.
- The phrase “total SRL” requires prospective operational clarification: absolute 932-aa normalization, within-long-form 932/(932+857), and 473-containing ratios are distinct readouts.
- Conditional H3 uses a paired 1-Hz/3-Hz split within differentiation batches where feasible and requires separate interaction-power calibration.
- Chronic pacing calibrated by pulse parameters, capture, viability, apoptosis, and nonspecific injury before unblinding.
- H4 rescue is a separately resourced stretch aim and is interpreted only after matched abundance, localization, SR targeting, and stability are demonstrated.

If intact-protein validation fails, the protein endpoint is **not evaluable**; RNA cannot be substituted silently.

## Proposed statistical analysis addendum

The [Statistical Analysis Addendum v1.0](protocol/statistical_analysis_addendum_v1_0.md) is **proposed, not active**. It prospectively defines clone-level Student t inference as the primary method if approved before unblinding, retains the original normal mixed model as sensitivity, freezes batch/plate metadata and randomization, and specifies a blinded 80%-power rule for retaining three or expanding to four clones. It does not modify PREREG v1.2 without PI/biostatistician approval and an immutable timestamp. The actual laboratory batch layout, blinded variances, and external KR calibration remain pending.

## Repository map

- [`paper/preregistered_protocol.md`](paper/preregistered_protocol.md) — current narrative protocol v1.2.
- [`protocol/study.yml`](protocol/study.yml) — machine-readable summary, not the sole preregistration source.
- [`protocol/statistical_analysis_addendum_v1_0.md`](protocol/statistical_analysis_addendum_v1_0.md) — proposed, not active, prospective inference and batch-layout addendum.
- [`protocol/batch_manifest_template.csv`](protocol/batch_manifest_template.csv) — required laboratory batch/plate/randomization metadata template.
- [`protocol/stage0_assay_plan_v1_0.md`](protocol/stage0_assay_plan_v1_0.md) — proposed RNA-assay qualification and Stage 0 gates.
- [`protocol/proteoform_assay_feasibility_v1_0.md`](protocol/proteoform_assay_feasibility_v1_0.md) — H2 analytical-feasibility results and standards-first decision gates.
- [`analysis/sequence_audit.md`](analysis/sequence_audit.md) — sequence and proteoform audit.
- [`analysis/evidence_audit/`](analysis/evidence_audit/) — systematic public-evidence audit, claim matrix, raw source snapshots, and verification scripts.
- [`analysis/evidence_audit/data_request_conjecture_281.md`](analysis/evidence_audit/data_request_conjecture_281.md) — exact inputs still needed for conjecture-specific read-level reproduction.
- [`analysis/stage0_feasibility/`](analysis/stage0_feasibility/) — dated exploratory Snaptron analysis, sensitivity analyses, committed sample-level CSV, and reproduction code.
- [`analysis/proteoform_assay/`](analysis/proteoform_assay/) — proteome-backed peptide screen, candidate table, provenance, and reproduction code.
- [`analysis/derive_srl_products.py`](analysis/derive_srl_products.py) — offline reference reproduction.
- [`analysis/power_planning.py`](analysis/power_planning.py) — full hierarchical mixed-model scenarios.
- [`analysis/power_scenario_results.json`](analysis/power_scenario_results.json) — original 500-simulation normal-reference scenario results.
- [`analysis/power_calibration_v2/`](analysis/power_calibration_v2/) — 5,000-fit mixed-model calibration, 10,000-simulation clone-level inference, bootstrap and shared-batch sensitivity.
- [`analysis/power_sensitivity_v3/`](analysis/power_sensitivity_v3/) — 64-scenario effect/variance grid and paired H3 interaction-power analysis.
- [`analysis/stage0_feasibility/`](analysis/stage0_feasibility/) — public RNA-seq test of whether the long exon is expressed in the model, with depth, classification and denominator sensitivities.
- [`analysis/proteoform_assay/`](analysis/proteoform_assay/) — prespecified eight-protease peptide screen against the reviewed human proteome, and the intact-mass arithmetic.
- [`protocol/stage0_assay_plan_v1_0.md`](protocol/stage0_assay_plan_v1_0.md) — dPCR versus targeted RNA-seq versus minigene, with LoD, LoQ, recovery and six go/no-go gates.
- [`protocol/proteoform_assay_feasibility_v1_0.md`](protocol/proteoform_assay_feasibility_v1_0.md) — how the 932 and 857 proteoforms would actually be measured, and the gates that decide it.
- [`analysis/consistency_tests.py`](analysis/consistency_tests.py) — cross-artifact consistency tests.
- [`analysis/model_predictions/`](analysis/model_predictions/) — exploratory model pipelines and supplementary results.
- [`reference/`](reference/) — locked input and derived sequences with checksums.
- [`grant/project_overview.md`](grant/project_overview.md) — current partner-facing project narrative.
- [`grant/anthropic_application.md`](grant/anthropic_application.md) — scientific grant narrative and submission blockers.
<<<<<<< HEAD
- [`grant/collaboration_brief.md`](grant/collaboration_brief.md) — entry point for a prospective Lead PI.
- [`grant/project_overview.md`](grant/project_overview.md) — partner-facing overview, source of the built page.
- [`grant/proteomics_technical_brief.md`](grant/proteomics_technical_brief.md) — the ask to a proteomics facility.
- [`docs/`](docs/) — the overview built as a self-contained page and an 11-page PDF.
=======
- [`grant/proteomics_technical_brief.md`](grant/proteomics_technical_brief.md) — two-pilot technical brief for a proteomics facility.
- [`docs/project-overview.pdf`](docs/project-overview.pdf) — 11-page partner-ready overview.
>>>>>>> 7fe2c08 (Fix partner audit regressions and harden reproducibility)
- [`data/datasets.yml`](data/datasets.yml) — data resources, audit statuses, and provenance rules.

## Consistency checks

```bash
python3 analysis/consistency_tests.py
```

The tests verify reference checksums, product lengths, design arithmetic, independent variant locks, diagnostic peptides, original and calibrated power summaries, exploratory splice-output consistency, evidence-audit checksums and key values, and an actual hierarchical mixed-model fit. An optional `--word` argument checks an external DOCX copy of the protocol against its original key values; no such copy is committed here, so the check runs only when a path is supplied. The DOCX is not claimed to contain the later supplementary audit or calibration.

## Exploratory models

AlphaGenome 2 uses the locked VCF `chr16:4206754 TC>T` and requires an API key. SpliceAI 1.3.1, Pangolin 1.0.2, and MMSplice 2.3.0 have been run locally as exploratory predictors. SimpleFold2 input generation uses sequence-locked SRL products and SERCA2a `P16615-2` (997 aa), not SERCA2b. SimpleFold2 has not been run. Structural outputs would be hypotheses about interfaces, not evidence of binding, affinity, or physiological function. No model can alter H1–H4 or the registered decision rules.

## Open-science policy

Analyses reusing datasets underlying the original conjecture are labeled **computational reproducibility**, not independent biological replication. Independent causal evidence must come from new experiments or genuinely unused datasets. All confirmatory outcomes, including negative and inconclusive results, are to be released with dated deviations.

Original code is released under the MIT License and original scientific text/protocols under CC BY 4.0; third-party materials retain their original terms. See [`LICENSE`](LICENSE).

## Funding and submission readiness

Anthropic describes an initial award of **$120,000 in cash and $100,000 in Claude credits per conjecture**, subject to eligibility and review. See the [official Grants FAQ](https://conjectures.claude.com/grants-faq). Funding is competitive and not implied by this repository.

Submission remains blocked until the project has a confirmed eligible PI and host laboratory, empirical proteoform-assay validation, calibrated chronic pacing, final pilot-calibrated power analysis, host-specific editing QC, and laboratory quotations supporting the nine-month plan.
