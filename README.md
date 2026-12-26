# Thale × Claude Conjecture 281

**Modular pre-host experimental protocol for a causal test of a common human SRL frameshift affecting sarcalumenin isoforms and cardiac calcium handling.**

## For prospective academic lab partners — start here

**Goal:** a reciprocal isogenic test of SRL RNA processing and 932/857/486-aa proteoforms, followed by conditional SERCA2a/calcium analysis under chronic tachycardic stress.

- **[Host review packet](grant/host_review_packet.md)** — **read this first.** Entry point for a lab review: the ask in one paragraph, reading paths for 15 minutes / 1 hour / half a day, an honest status table for every claim class, the entry/exit decision tree, and what to send back. It bundles the [objections and answers](grant/reviewer_objections.md) (21 likely reviewer objections, including the ones where the objection wins), the fillable [host capability questionnaire](grant/host_capability_questionnaire.md) keyed to gates G1–G6 and P0a–P5, the non-binding [draft terms sheet](grant/collaboration_terms_sheet.md) covering data ownership, authorship, IP and exit, and the [regulatory and compliance checklist](grant/regulatory_checklist.md).
- **[Project overview](grant/project_overview.md)** — current partner-facing narrative; also available as a [16-page PDF](docs/project-overview.pdf).
- **[Stage 0 public-RNA feasibility](analysis/stage0_feasibility/stage0_feasibility.md)**, **[assay plan](protocol/stage0_assay_plan_v1_0.md)** and **[Stage 0 RNA Pilot RFQ v1.0](grant/stage0_rna_pilot_RFQ_v1_0.md)** — exploratory public-data limits, junction-assay gates, and IVT/dPCR/UMI-RNA-seq quotation spec.
- **[H2 proteoform-assay feasibility](protocol/proteoform_assay_feasibility_v1_0.md)**, **[proposed H2 primary estimand addendum](protocol/h2_primary_estimand_addendum_v1_0.md)**, **[draft SR-enrichment SOP](protocol/sr_enrichment_sop_DRAFT_v0_1.md)**, **[proteomics facility brief](grant/proteomics_technical_brief.md)**, **[Proteomics Pilot RFQ v1.0](grant/proteomics_pilot_RFQ_v1_0.md)** and **[vendor comparison template](grant/proteomics_pilot_vendor_comparison.md)** — sequence-specific measurement limits, proposed `fmol SRL-932 / µg total protein` SR-enriched estimand (pending PI/Stage 0 sign-off), exact constructs, mass conventions, standards-first pilots, and quote-tracking rubric.
- **[Pre-host computational design package](analysis/prehost_design/)** (and **[editing-core oligo order summary](analysis/prehost_design/second_tool_comparison/oligo_order_summary.md)**) — executable RNA/proteomics design packs, transcriptome/genome BLAST and exhaustive GRCh38 off-target screens, PRIDICT2.0 / short-RTT (`13–24 nt`) inventory, matched-model and robustness LC-MS benchmarks, full-haplotype editing reconstruction, binder sequence triage, and the executed R fixture check.
- **[Collaboration brief](grant/collaboration_brief.md)** — concise entry point for a Lead PI and host institution.
- **[Stage-Gate application](grant/anthropic_application.md)** — scope, decision gates, timeline, risk register, and budget.
- **[Exploratory triangulation](analysis/model_predictions/splice_triangulation/splice_triangulation.md)** — completed SpliceAI/Pangolin/MMSplice analysis, with AlphaGenome 2 linked separately.
- **Planning envelope:** $120,000 cash plus $100,000 Claude credits, subject to eligibility and competitive review.
- **Host role:** eligible PI/institution, donor hiPSC lines, precision editing and structural QC, maturing hiPSC-CMs, orthogonal proteomics, and paired pacing/calcium imaging.

![SRL locus and four sequence-locked proteoforms](analysis/figures/srl_locus_proteoforms.svg)

## Status

**Active protocol: modular `2.0-pre-host`.** The current plan consists of the [Stage 0 assay plan](protocol/stage0_assay_plan_v1_0.md), [H2 proteoform-assay plan](protocol/proteoform_assay_feasibility_v1_0.md), [proposed statistical addendum](protocol/statistical_analysis_addendum_v1_0.md), and [Stage-Gate application](grant/anthropic_application.md). The repository also contains offline sequence snapshots, checksum manifests, hierarchical power simulations, consistency tests, and scientific documentation for an Anthropic Exploration Grant. **No new biological results are reported.** Supplementary model predictions and public-data analyses remain exploratory and are not confirmatory evidence.

This is a **pre-host experimental protocol / Stage 1 Registered Report proposal**, not a formally accepted Registered Report. The host-specific protocol will be approved with the Lead PI and externally timestamped before Stage 1 and confirmatory unblinding. Formal Stage 1 status requires journal peer review before confirmatory results are known.

### Archived pre-host protocol drafts

[PREREG v1.2](paper/archive/preregistered_protocol_v1.2.md) is retained byte-for-byte as a historical baseline at Git blob SHA-1 `c7109b913c9294ac8b27ae7d123817f64ae1dd32`; the earlier Registered Report draft is archived alongside it. These documents are not the active execution plan. Later amendments must be explicit, prospective, and externally frozen before confirmatory data collection or unblinding.

### Feasibility status of the two endpoints

Two dated feasibility supplements ask whether the study's two endpoints can be measured at all. Both are exploratory and neither changes H1–H4. **The computational package is checked for consistency; the experimental assays are not validated.** Nothing in this repository measures anything in a cell. The current snapshot is released at [`v2.2.1-pre-host`](https://github.com/his-slowlife/thale-srl-conjecture-281/releases/tag/v2.2.1-pre-host), and it is the one to cite or send. It supersedes `v2.2.0-pre-host`, `v2.1.0-pre-host` and `v2.0.0-pre-host`, adding the 3-layer Conjecture 281 confirmatory architecture (`Stage 0 / 1A / 1B / 2`), the audited AlphaFold 3 structural run (with topological and non-commercial terms), the proposed H2 primary estimand addendum and draft SR-enrichment SOP, the PRIDICT2.0 short-RTT (`13–24 nt`) inventory and exhaustive GRCh38 ngRNA off-target screen (`oligo_order_summary.md`), and the refreshed partner overview PDF.

- **Stage 0 (H1, RNA).** [Public RNA-seq feasibility](analysis/stage0_feasibility/stage0_feasibility.md) finds the long exon expressed in hiPSC-CM, with sequencing depth, not absence, as the binding constraint. **No equivalence with adult myocardium is claimed**: the earlier equivalence statement was withdrawn, and the one interval excluding zero is not robust across endpoint definitions and sample inclusion rules. The [Stage 0 assay plan](protocol/stage0_assay_plan_v1_0.md) (LoD, LoQ, recovery and six gates) exists and is unexecuted.
- **H2 (protein).** The [proteoform assay screen](analysis/proteoform_assay/) finds no viable positive-mode junction peptide for the 857-aa product, and the subtraction route measures the wrong quantity, because `total − 932` equals `857 + 486 + 473`. H2 therefore moves to intact or middle-down MS, supported by mass calculation and unvalidated in matrix. The [synthetic LC-MS robustness benchmark](analysis/prehost_design/lcms/lcms_robustness_summary.json) gave a false-identification rate of 1.0 in 486/473-only and blank mixtures under the carryover/suppression/coelution and combined-mismatch scenarios, and unequal response shifted fitted fractions by up to about 0.11. Resolving carryover, blank and negative-control behaviour and response-factor calibration with the proteomics core is a pre-pilot gating item; the [Proteomics Pilot RFQ](grant/proteomics_pilot_RFQ_v1_0.md) asks for these checks.

## Scientific question

Does the common human SRL variant **rs58255304** causally reduce intact 932-aa long-form sarcalumenin, increase the predicted 857-aa proteoform, and alter **SERCA2a-dependent calcium handling under chronic tachycardic stress**?

The project tests [Claude Conjecture Genome Gazing 281](https://conjectures.claude.com/genome-gazing/281) and separates three levels of claim:

1. **Molecular:** SRL RNA processing and proteoform production.
2. **Functional:** SERCA2a stability and calcium reuptake under basal and chronic-pacing conditions.
3. **Geroscience interpretation:** possible relevance to cardiac resilience and age-related loss of reserve. This is not a demonstration of a geroprotector or clinical benefit.

## Computational validation package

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

The completed [power calibration v2](analysis/power_calibration_v2/power_calibration_v2.md) provides 5,000 actual REML fits per primary scenario and 10,000 clone-level simulations. It confirms anti-conservative normal inference: **8.00% null rejection and 92.00% coverage** for three clones. Balanced clone-level t(8) inference gave **5.10% null rejection**, **94.90% coverage**, and **77.84% power** for the homogeneous 20% reduction. Four clones gave **90.23% clone-level power** under the same hypothetical variances, but this does not alter the frozen blinded-review expansion rule. Shared-batch scenarios and parametric-bootstrap sensitivity are reported separately. A [single-fixture R/lmerTest check](analysis/statistical_validation/) has now run with Kenward–Roger denominator df = 8; final-layout KR calibration remains pending.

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

The [Statistical Analysis Addendum v1.0](protocol/statistical_analysis_addendum_v1_0.md) is **proposed, not active**. It prospectively defines clone-level Student t inference as the primary method if approved before unblinding, retains the original normal mixed model as sensitivity, freezes batch/plate metadata and randomization, and specifies a blinded 80%-power rule for retaining three or expanding to four clones. Activation requires PI/biostatistician approval and an immutable timestamp before confirmatory unblinding. The actual laboratory batch layout, blinded variances, and final-layout KR calibration remain pending; the single-fixture R implementation check is complete.

## Repository map

- [`paper/archive/`](paper/archive/) — archived pre-host drafts v1.0/v1.2; not the active execution plan.
- [`protocol/study.yml`](protocol/study.yml) — machine-readable summary, not the sole preregistration source.
- [`protocol/statistical_analysis_addendum_v1_0.md`](protocol/statistical_analysis_addendum_v1_0.md) — proposed, not active, prospective inference and batch-layout addendum.
- [`protocol/batch_manifest_template.csv`](protocol/batch_manifest_template.csv) — required laboratory batch/plate/randomization metadata template.
- [`protocol/stage0_assay_plan_v1_0.md`](protocol/stage0_assay_plan_v1_0.md) — proposed RNA-assay qualification and Stage 0 gates.
- [`protocol/proteoform_assay_feasibility_v1_0.md`](protocol/proteoform_assay_feasibility_v1_0.md) — H2 analytical-feasibility results and standards-first decision gates.
- [`protocol/confirmatory_validation_of_conjecture_281.md`](protocol/confirmatory_validation_of_conjecture_281.md) — proposed (draft, not active) 3-layer scientific architecture separating Conjecture 281 replication, causal reciprocal editing, and exploratory functional discovery.
- [`protocol/h2_primary_estimand_addendum_v1_0.md`](protocol/h2_primary_estimand_addendum_v1_0.md) — proposed (`proposed_owner_selected_pending_pi_and_stage0`) operational H2 primary estimand (`fmol SRL-932 / µg total protein` in the SR-enriched fraction).
- [`protocol/sr_enrichment_sop_DRAFT_v0_1.md`](protocol/sr_enrichment_sop_DRAFT_v0_1.md) — draft SR-enrichment proteomics SOP skeleton for the proposed H2 primary estimand (all Stage 0 lab parameters marked `TBD`).
- [`analysis/sequence_audit.md`](analysis/sequence_audit.md) — sequence and proteoform audit.
- [`analysis/evidence_audit/`](analysis/evidence_audit/) — systematic public-evidence audit, claim matrix, raw source snapshots, and verification scripts.
- [`analysis/public_evidence/`](analysis/public_evidence/public_evidence_report.md) — what open proteomics atlases, population-frequency and archaic-hominin resources already show for `rs58255304`, rebuilt offline from dated API snapshots. Distinct from `evidence_audit/`, which audits the conjecture's own 35 claims. Not covered by the consistency tests.
- [`analysis/phenotype_qtl_audit/`](analysis/phenotype_qtl_audit/phenotype_qtl_report.md) — offline phenotype and QTL audit of `rs58255304` and its LD proxy `rs9924822` across GTEx v10, Open Targets credible sets, the GWAS Catalog, FinnGen R13, ClinVar and 1000 Genomes phased haplotypes (r² = 0.9928 between the two variants). Not covered by the consistency tests.
- [`analysis/proteoform_biophysics/`](analysis/proteoform_biophysics/README.md) — in-silico physicochemical and Ca²⁺-buffering profile of the four products, AlphaFold DB v6 structural context, disorder prediction, mammalian and vertebrate ortholog conservation, and the web export for the public site. Its [`alphafold_server_run/`](analysis/proteoform_biophysics/alphafold_server_run/README.md) subdirectory holds an AlphaFold 3 run of all four mature proteoforms and all four SRL + SERCA2a complexes, executed on AlphaFold Server on 24 December 2026: the SRL-473 control reproduces AlphaFold DB to within one pLDDT unit and SRL-857 gets its first 3D model, while all four complexes score below the service's own confidence threshold and support no conclusion about binding. No experimental Kd, stoichiometry, abundance or stability is claimed. AlphaFold Server outputs are governed by the non-commercial **AlphaFold Server Output Terms of Use** (not covered by MIT / CC BY 4.0; cite *Abramson et al., Nature 2024*); raw ~190 MB archives are pending external archival (no Zenodo DOI assigned yet). Integrity of the committed AF3 summary, confidences, and rank-0 mmCIFs is verified by `analysis/consistency_tests.py`.
- [`analysis/evidence_audit/data_request_conjecture_281.md`](analysis/evidence_audit/data_request_conjecture_281.md) — exact inputs still needed for conjecture-specific read-level reproduction.
- [`analysis/stage0_feasibility/`](analysis/stage0_feasibility/) — dated exploratory Snaptron analysis, sensitivity analyses, committed sample-level CSV, and reproduction code.
- [`analysis/proteoform_assay/`](analysis/proteoform_assay/) — proteome-backed peptide screen, candidate table, provenance, and reproduction code.
- [`analysis/prehost_design/`](analysis/prehost_design/) — executable RNA/proteomics designs, synthetic LC-MS benchmark, PAM/pegRNA inventory, and sequence-based binder triage.
- [`analysis/statistical_validation/`](analysis/statistical_validation/) — executed R/lmerTest/pbkrtest checks: single-fixture baseline plus [expanded 8-fixture / 10-scenario Kenward–Roger calibration](analysis/statistical_validation/expanded_validation_report.md) (pre-host computational calibration; host final-layout calibration remains pending; R is not rerun in CI).
- [`analysis/donor_haplotype_screening/`](analysis/donor_haplotype_screening/donor_haplotype_report.md) — Ensembl/1000G/gnomAD local haplotype, LD, and primer/pegRNA variant-overlap screen plus public hiPSC donor genotyping checklist (no donor lines genotyped here).
- [`analysis/binder_structural_triage/`](analysis/binder_structural_triage/binder_structural_triage_report.md) — optional (if separately resourced) AlphaFold DB (`AF-Q86TD4-1-F1` v6, 932-aa flanking context) structural/accessibility triage of the 144 SRL-857 junction windows; no 857-aa structure or affinity claims.
- [`analysis/prehost_design/editing/offtarget/`](analysis/prehost_design/editing/offtarget/editing_offtarget_report.md) — genome-wide GRCh38 `blastn-short` off-target screen and `ViennaRNA` secondary-structure triage of all 165 reconstructed `rs58255304` pegRNAs (not rerun in CI; outputs hash-checked).
- [`analysis/derive_srl_products.py`](analysis/derive_srl_products.py) — offline reference reproduction.
- [`analysis/power_planning.py`](analysis/power_planning.py) — full hierarchical mixed-model scenarios.
- [`analysis/power_scenario_results.json`](analysis/power_scenario_results.json) — original 500-simulation normal-reference scenario results.
- [`analysis/power_calibration_v2/`](analysis/power_calibration_v2/) — 5,000-fit mixed-model calibration, 10,000-simulation clone-level inference, bootstrap and shared-batch sensitivity.
- [`analysis/power_sensitivity_v3/`](analysis/power_sensitivity_v3/) — 64-scenario effect/variance grid and paired H3 interaction-power analysis.
- [`analysis/consistency_tests.py`](analysis/consistency_tests.py) — cross-artifact consistency tests.
- [`analysis/model_predictions/`](analysis/model_predictions/) — exploratory model pipelines and supplementary results.
- [`reference/`](reference/) — locked input and derived sequences with checksums.
- [`grant/host_review_packet.md`](grant/host_review_packet.md) — entry point for a prospective host laboratory: reading paths by time budget, per-claim status table, decision tree, and packet index.
- [`grant/reviewer_objections.md`](grant/reviewer_objections.md) — 21 anticipated reviewer objections with answers, including the unresolved ones; §D7 lists the ten things that are not done.
- [`grant/host_capability_questionnaire.md`](grant/host_capability_questionnaire.md) — fillable host capability form keyed to Stage 0 gates G1–G6 and H2 gates P0a–P5.
- [`grant/collaboration_terms_sheet.md`](grant/collaboration_terms_sheet.md) — non-binding draft terms: roles, division of labour, decision rights, data ownership, authorship, IP, funding and exit. Not legal advice; host institutional policy prevails.
- [`grant/regulatory_checklist.md`](grant/regulatory_checklist.md) — approvals, owners and lead times for a host institution, what the study does and does not involve, parallel-track sequencing, and what the sponsor has not done.
- [`grant/collaboration_brief.md`](grant/collaboration_brief.md) — one-page summary for circulation to a prospective PI.
- [`grant/project_overview.md`](grant/project_overview.md) — current partner-facing project narrative.
- [`grant/anthropic_application.md`](grant/anthropic_application.md) — scientific grant narrative and submission blockers.
- [`grant/proteomics_technical_brief.md`](grant/proteomics_technical_brief.md), [`grant/proteomics_pilot_RFQ_v1_0.md`](grant/proteomics_pilot_RFQ_v1_0.md), and [`grant/proteomics_pilot_vendor_comparison.md`](grant/proteomics_pilot_vendor_comparison.md) ([CSV](grant/proteomics_pilot_vendor_comparison.csv)) — technical brief, quotation specification, and quote-comparison template for proteomics facilities.
- [`grant/stage0_rna_pilot_RFQ_v1_0.md`](grant/stage0_rna_pilot_RFQ_v1_0.md) — quotation specification for full-length allele-matched IVT standards and Stage 0 RNA assay qualification (G1–G5).
- [`docs/project-overview.pdf`](docs/project-overview.pdf) — 16-page partner-ready overview.
- [`data/datasets.yml`](data/datasets.yml) — data resources, audit statuses, and provenance rules.

## Consistency checks

```bash
python3 analysis/consistency_tests.py
```

The tests verify reference checksums, product lengths, design arithmetic, independent variant locks, diagnostic peptides, original and calibrated power summaries, exploratory splice-output consistency, evidence-audit checksums and key values, the pre-host design outputs, the absence of git merge-conflict markers in tracked text files, resolution of relative links in Markdown files, and an actual hierarchical mixed-model fit. CI additionally rebuilds the pre-host design package with `run_all.py --skip-r` and compares every regenerated output and provenance hash with the committed files. That rebuild reuses the committed reference-wide BLAST results and the committed R fixture output: CI does not rerun BLAST (its multi-gigabyte source FASTAs are external) or R/lmerTest (not installed in CI), so those outputs are hash-checked, not regenerated. An optional `--word` argument checks an external DOCX copy of the protocol against its original key values; no such copy is committed here, so that check runs only when a path is supplied by hand, and the DOCX is not claimed to contain the later supplementary audit or calibration. The committed AlphaFold 3 outputs inside [`analysis/proteoform_biophysics/alphafold_server_run/`](analysis/proteoform_biophysics/alphafold_server_run/) (8 jobs, 40 confidence JSONs, 9,324 Cα pLDDT values, and sequence/hash checks) **are** verified offline by `analysis/consistency_tests.py` in CI. Three parent packages sit outside this CI rebuild/hash gate because they depend on dated external API snapshots or external web/Colab tools: [`analysis/public_evidence/`](analysis/public_evidence/), [`analysis/phenotype_qtl_audit/`](analysis/phenotype_qtl_audit/), and the parent scripts of [`analysis/proteoform_biophysics/`](analysis/proteoform_biophysics/).

## Exploratory models

AlphaGenome 2 uses the locked VCF `chr16:4206754 TC>T` and requires an API key. SpliceAI 1.3.1, Pangolin 1.0.2, and MMSplice 2.3.0 have been run locally as exploratory predictors. SimpleFold2 input generation uses sequence-locked SRL products and SERCA2a `P16615-2` (997 aa), not SERCA2b. SimpleFold2 has not been run. Structural outputs would be hypotheses about interfaces, not evidence of binding, affinity, or physiological function. No model can alter H1–H4 or the registered decision rules.

## Open-science policy

Analyses reusing datasets underlying the original conjecture are labeled **computational reproducibility**, not independent biological replication. Independent causal evidence must come from new experiments or genuinely unused datasets. All confirmatory outcomes, including negative and inconclusive results, are to be released with dated deviations.

Original code is released under the MIT License and original scientific text/protocols under CC BY 4.0; third-party materials retain their original terms. See [`LICENSE`](LICENSE).

**Commercial-CRO licensing firewall:** Academic and non-commercial host laboratories may use the full repository under each tool's respective terms. **Commercial CROs must NOT receive AlphaFold Server outputs** (`analysis/proteoform_biophysics/alphafold_server_run/`, governed by non-commercial AlphaFold Server Output Terms) **or PrimeDesign-derived designs** (dual-licensed AGPL-3.0 for academic/non-commercial use; MIT/MGH license required for commercial use) without first obtaining the required commercial rights. Repository-original MIT scripts and **PRIDICT2.0** outputs (MIT License) may be shared with commercial CROs.

## Funding and submission readiness

Anthropic describes an initial award of **$120,000 in cash and $100,000 in Claude credits per conjecture**, subject to eligibility and review. See the [official Grants FAQ](https://conjectures.claude.com/grants-faq). Funding is competitive and not implied by this repository.

Submission remains blocked until the project has a confirmed eligible PI and host laboratory, empirical proteoform-assay validation, calibrated chronic pacing, final pilot-calibrated power analysis, host-specific editing QC, and laboratory quotations supporting the nine-month plan.
