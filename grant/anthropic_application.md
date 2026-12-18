# Anthropic Exploration Grant — scientific narrative, protocol v1.2

**Conjecture:** [Genome Gazing 281](https://conjectures.claude.com/genome-gazing/281)  
**Project:** Preregistered causal test of a common human SRL frameshift affecting sarcalumenin isoforms and cardiac calcium handling  
**Protocol:** Version 1.2, 18 December 2026

> **Readiness statement:** This is a scientific draft, not a submission-ready application. No host-laboratory capability, institutional affiliation, empirical assay performance, or funding outcome is asserted.

## What we will test

We will test whether the common SRL reference allele at rs58255304 causally reduces intact 932-aa long-form sarcalumenin and increases production of the predicted 857-aa shortened proteoform in human cardiomyocytes. We will explicitly search for the 486-aa frameshift product and distinguish these products from the 473-aa short isoform.

We will then test whether molecular changes alter SERCA2a abundance or stability and SERCA-dependent calcium reuptake under **chronic tachycardic stress**, and whether donor-matched full-length and shortened proteoforms differ in rescue after localization, SR targeting, and stability are verified. The work separates molecular, functional, and geroscience interpretations and will not claim a validated geroprotector.

## Computational validation completed

The sequence audit is fully offline and version-locked. Saved Ensembl and RefSeq sequences, CDS-aware translation, SHA-256 manifests, and independent Ensembl/NCBI HGVS snapshots reconstruct four reference-relative products: 932, 857, 486, and 473 aa. The 857-aa sequence matches `NP_001422369.1`. The audit identifies two diagnostic 932-aa tryptic candidates and a diagnostic 486-aa candidate. It also demonstrates that the 857-aa junction requires a separate assay strategy; a suitable unique tryptic junction peptide was not found under the initial window.

The power simulator generates the complete hierarchy of background, genotype, clone, differentiation batch, and technical measurement. The original 500-fit normal-reference scenario gave **85% power** for a homogeneous 20% reduction under three clones per cell and SDs of 0.10/0.10/0.05. The completed [calibration v2](../analysis/power_calibration_v2/power_calibration_v2.md) confirms that normal-reference uncertainty is anti-conservative: 5,000 REML null fits gave **8.00% rejection** and **92.00% coverage**. Balanced clone-level t(8) inference gave **5.10% rejection**, **94.90% coverage**, and **77.84% power**; four clones gave **90.23% power** under the same hypothetical variances. This is not an outcome-driven sample-size change: the frozen protocol permits expansion only after blinded variance review. Shared-batch risks, bootstrap sensitivity, convergence, and boundary rates are reported. Blinded pilot variances and external Kenward–Roger validation remain required.

## Public evidence audit and related work

The [systematic evidence audit](../analysis/evidence_audit/conjecture_281_evidence_audit.md) verifies the principal population-genetic and proteomic source values while preserving the causal gap. gnomAD v4.1.1 counts reproduce 22.7653% INS/INS among genotyped genome participants. Suhre et al. 2025 supplementary data reproduce the plasma SRL peptide association at linked rs9924822, but the measured peptide does not distinguish 932-aa from 857-aa protein.

Open Targets 26.09 reproduces strong QRS/left-ventricle exon colocalization (H4 = 0.9963335), yet rs58255304 has PIP = 0.2400639 and CLPP = 0.2037822. We therefore use colocalization to justify a causal experiment, not to declare the frameshift causal. The conjecture-specific 0.39 allele-specific RNA estimate, splice-read counts, and long-read classifications remain subject to a frozen-manifest/read-level reproduction.

Young et al. Supplementary Data 8 now directly verifies the QRS direction and scale: DEL is associated with +0.0267 SD and +0.2097 ms in the multi-ancestry rs58255304 analysis (N = 142,414; p = 2.487×10⁻¹²), corresponding to approximately −0.2097 ms per INS/reference allele. The European variant-specific N is 172,518, while the GWAS Catalog's 212,199 is the study-wide European maximum. Raw-ms and inverse-normalized estimates are reported as separate analyses rather than interconverted.

The SRL–SERCA2a rationale is supported by Yoshida et al. 2005 and Shimura et al. 2008, and by the 30% SERCA2a decrease after endurance training in SRL-knockout mice versus a 59% increase in WT reported by Jiao et al. 2009. Jiao et al. 2012 (DOI [10.1016/j.ceca.2011.10.003](https://doi.org/10.1016/j.ceca.2011.10.003)) additionally links SRL loss to age-related SERCA2a decline and cardiac dysfunction in senescent mice. These studies motivate the stress and geroscience questions but do not establish human 932/857 proteoform-specific effects or geroprotection.

## How the conjecture will be tested

Reciprocal precision editing will be performed in two donor hiPSC backgrounds, with prime editing preferred subject to host validation. Structural on-target QC will detect unintended indels, large deletions, allele loss, and rearrangements.

The minimum design uses three independently edited clones per background-genotype cell and two differentiations per clone. This corresponds to six batches per cell, 12 per genotype across backgrounds, and 24 across all four cells. Clones provide genetic replication; batches improve precision within clones and are not additional independent genetic replicates.

The primary estimand is the equal-weight average of the two background-specific genotype effects on the log scale. Background, genotype, and their interaction are fixed effects; clone and batch structure is modeled explicitly. Sign reversal or material heterogeneity precludes a unified cross-background claim regardless of the average effect.

The primary protein endpoint requires two sequence-specific peptide readouts and a separate intact-protein or size-resolved method. Two peptides from one digest are not treated as independent analytical methods. The 857-aa product requires direct junction-aware detection, and the 486-aa product is sought explicitly. If intact-protein validation fails, the protein endpoint is not evaluable; RNA cannot be substituted.

The chronic-pacing model is calibrated before genotype unblinding using pulse parameters, capture efficiency, viability, apoptosis, and nonspecific-stress criteria. It is not presented as an exercise or aging model. Rescue requires matched abundance, localization, SR targeting, and stability.

## Expected contribution

The project will deliver a direct human causal test of Conjecture 281, offline sequence resources, validated molecular assays, and evidence on SERCA2a-dependent calcium handling under chronic demand. Positive, negative, and inconclusive outcomes will be released. Exploratory AlphaGenome and structural models may generate additional hypotheses but cannot alter the confirmatory endpoints.

## Timeline and budget

The full critical path is nine months: months 0–2 for sequence/assay/editing feasibility; months 2–5 for editing and analytical validation; months 4–7 for molecular, chronic-demand, and rescue experiments; months 7–9 for locked analysis and reporting. A public technical or preliminary-progress package is targeted by month six if funded.

The initial planning envelope remains $120,000 including up to $20,000 indirect costs. Submission requires actual laboratory quotations for personnel, editing, diagnostic and intact-protein proteomics, long-read sequencing, imaging, and repeat batches. If the required method or replication cannot be funded, the limitation must be stated rather than silently weakening the endpoint.

## Safety, eligibility, and governance

The work uses established human hiPSC lines, precision genome editing, standard cardiomyocyte culture, targeted proteomics, and calcium imaging. Any viral rescue vectors require approved biosafety procedures. The project does not involve human intervention, identifiable recruitment, pathogen enhancement, or engineering of infectious agents.

According to the [official Grants FAQ](https://conjectures.claude.com/grants-faq), applicants must be researchers at academic or nonprofit institutions; for-profit companies are not eligible. An eligible Claude Team or Enterprise account and institutional approval are required. Applications are reviewed on a rolling basis beginning in January 2027.

## Submission blockers

1. Confirmed eligible PI, host laboratory, and institutional signatory.
2. Donor identifiers, local haplotypes, and host-specific editing/structural-QC plan.
3. Empirical diagnostic-peptide, intact-protein, and 857-junction assay validation.
4. Prospective approval of the [statistical addendum](../protocol/statistical_analysis_addendum_v1_0.md), a frozen batch/plate/randomization manifest, blinded variance estimates, final-layout null calibration, and small-sample sensitivity; the addendum is currently proposed, not active.
5. Calibrated pacing, capture, viability, apoptosis, and nonspecific-injury thresholds.
6. Laboratory quotations and a feasible nine-month critical path.
7. Final novelty review and confirmation that the conjecture remains open for applications.
