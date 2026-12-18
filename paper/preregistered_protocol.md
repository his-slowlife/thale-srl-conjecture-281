# Preregistered causal test of a common human SRL frameshift affecting sarcalumenin isoforms and cardiac calcium handling

**Preregistered Experimental Protocol / Stage 1 Registered Report Proposal**  
Thale research program  
Protocol version 1.2 — 18 December 2026

> **Status:** No new biological results or model predictions are reported. Formal Registered Report status requires journal peer review before confirmatory results are known. All confirmatory outcomes will be reported whether positive, negative, or inconclusive.

## Abstract

This protocol specifies a causal test of Claude Conjecture Genome Gazing 281, which proposes that the common human SRL reference allele at rs58255304 reduces and shortens long-form sarcalumenin [1]. It separates allele-specific RNA processing, production of distinct proteoforms, and SERCA2a-dependent calcium handling under chronic tachycardic stress.

A fully offline sequence audit reconstructs four products relative to locked records: 932-aa full-length long sarcalumenin after the one-base deletion, an 857-aa upstream-splice product matching RefSeq, a 486-aa reference-allele NMD-annotated product, and the 473-aa canonical short isoform. Saved metadata, FASTA snapshots, SHA-256 checksums, and independent Ensembl/NCBI HGVS records provide the reference lock. The audit confirms that tryptic PRM offers diagnostic candidates for the 932- and 486-aa products but not a suitable unique 857-aa junction peptide under the initial window. The primary protein endpoint therefore requires two sequence-specific peptide readouts and separate intact-protein evidence; the 857-aa product requires direct junction-aware detection.

The experimental design uses two donor backgrounds, reciprocal editing, three independently edited clones per background-genotype cell, two independent differentiations per clone, and two technical measurements per batch. The primary estimand is the equal-weight average of the two background-specific genotype effects. Hierarchical simulations generate clone, batch, and technical variation and fit the planned mixed model. Under the stated planning variances, a homogeneous 20% reduction gives **85% power** among valid fits. Null simulations show **7.2% false-positive rate** and **92.8% coverage**, motivating pilot-based recalibration and small-sample sensitivity analysis rather than an empirical power claim.

The work tests a molecular mechanism and functional extension. Relevance to cardiac aging is a future interpretation, not evidence of a geroprotective intervention. Public-data analyses reusing conjecture datasets are computational reproducibility, not independent biological replication. All outcomes will be released.

**Keywords:** SRL; sarcalumenin; rs58255304; SERCA2a; cardiac resilience; proteoforms; hiPSC-CM; prime editing; mixed models; AI-generated hypotheses; preregistration

## 1. Scientific background

Claude Conjecture 281 concerns a one-base difference in a homopolymer within an exon unique to long-form SRL. It proposes that the reference state reduces long-form RNA, favors an upstream splice site bypassing the frameshift, and leaves less full-length long-form sarcalumenin with a predominantly shortened product [1]. The reported human associations motivate the experiment but do not establish causality of rs58255304, particularly because linked variants and discordant affinity-assay directions remain possible [1].

Sarcalumenin is a luminal SR calcium-binding protein. Loss impairs muscle calcium-store function [2,3], and sarcalumenin interacts with SERCA2a and can prolong its stability [4]. Knockout mice show maladaptive cardiac responses to pressure overload and endurance training [4,5]. In senescent mice, sarcalumenin loss is associated with SERCA2 downregulation and progressive cardiac dysfunction [6]. Human SERCA2a and calcium homeostasis are also linked to cardiac aging [7,8]. These findings justify studying cardiac resilience but do not make SRL a validated geroprotective target.

The SRL locus is implicated in electrocardiographic traits [9]. Association and colocalization cannot identify the causal molecular event alone. Reciprocal editing, direct proteoform measurement, and functional perturbation are therefore required.

## 2. Offline sequence audit

The one-base DEL is locked as `NC_000016.10:g.4206759del` and `ENST00000572111.1:c.1411del`. The VCF representation is `chr16:4206754 TC>T`. Independent Ensembl and NCBI snapshots confirm the genomic HGVS. SRL is on the minus strand, so genomic C-run and coding G-run notation are stored separately [18,20].

The Ensembl sequence API does not accept transcript version suffixes. Version locking therefore uses committed lookup metadata, FASTA snapshots, and SHA-256 checksums rather than a mutable URL. Translation starts are computed from annotated exon and CDS metadata, not from a first-ATG heuristic.

Direct translation of `ENST00000572111.1` yields 486 aa. The one-base deletion restores frame and yields 932 aa. Removing cDNA positions 1221–1446 yields 857 aa exactly matching `NP_001422369.1`. `ENST00000399609.7` encodes 473 aa [18,19]. The 932- and 857-aa products share a 404-aa prefix and a 453-aa suffix. GRCh38-derived 932 differs from reviewed UniProt `Q86TD4-1` at residues 294 and 296, requiring donor-specific haplotype sequencing [20].

Candidate diagnostic readouts are:

| Product | Protease | Peptide | Position | Status |
|---|---|---|---|---|
| 932 aa | Trypsin | `AEEPEEGHQGR` | 461–471 | Sequence-derived candidate |
| 932 aa | Trypsin | `ESPIIVAQEETEDANEEAPLR` | 472–492 | Sequence-derived candidate |
| 486 aa | Trypsin | `AEEPEEGHQGEGESHHCCPGR` | 461–481 | Frameshift-specific candidate |
| 857 aa | AspN | `DPQEAEEPQEGGAPQEGGEPQEEETE` | 383–408 | Long acidic junction candidate; substantial analytical risk |
| 473 aa | Trypsin | `ALVLLGCLLASLLFSGQAEETEDANEEAPLR` | 3–33 | Short-junction candidate |

The UniProt reviewed-human-proteome cross-check is locked by a separate checksum manifest and is reproducible when the matching FASTA.GZ is supplied. The large proteome is not committed to GitHub. Exact sequence matches are not experimental specificity or detectability.

## 3. Hypotheses and claims

- **H1:** INS/INS reduces full-exon long-form SRL RNA and increases upstream splice-site use relative to DEL/DEL.
- **H2:** INS/INS reduces orthogonally confirmed 932-aa protein and increases the directly detected 857-aa fraction.
- **H3:** Chronic tachycardic stress reveals reduced SERCA2a stability and impaired SERCA-dependent calcium reuptake in INS/INS.
- **H4:** Full-length rescue exceeds shortened rescue after matched abundance, localization, SR targeting, and stability are demonstrated.

Claims are separated into molecular evidence, functional evidence, and geroscience interpretation. The third level is a future research direction rather than an experimental outcome.

## 4. Experimental design

### 4.1 Donor lines and editing

Two donor backgrounds, one homozygous INS and one homozygous DEL, must pass local SRL haplotype sequencing, general cell-line QC, and reproducible cardiomyocyte differentiation. Prime editing is preferred for the homopolymer one-base edit, subject to host validation. No donor line or laboratory capability is claimed before confirmation.

On-target QC includes long-range PCR, local amplicon sequencing, copy-number assessment, and a method capable of detecting large deletions, allele loss, and rearrangements. Parental, mock-edited, and edited controls are carried through identical conditions. Results driven by one clone or editing direction are not robust causal evidence.

### 4.2 Replication and design arithmetic

The minimum design uses three independently edited clones per background-genotype cell and two independent differentiations per clone. This gives six batches per cell, 12 per genotype across two backgrounds, and 24 across all four cells. Two technical measurements per batch are generated explicitly in the simulation and modeled or averaged according to the locked real-data analysis.

Clones are genetic replication units. Batches improve precision within clones and are not independent genetic replicates. Individual cells, fields, wells, and technical measurements cannot be treated as independent biological samples.

A blinded variance review may expand the design to four clones per cell and three differentiations per clone. Expansion is guided only by variance. If adequate precision cannot be achieved within the cap, the result is underpowered or inconclusive.

### 4.3 Chronic tachycardic stress

The proposed 3 Hz, 72-hour exposure is chronic electrical pacing or tachycardic stress, not exercise or aging. Pulse duration, voltage/current, waveform, capture efficiency, viability, apoptosis, and general-stress markers are calibrated before genotype unblinding. Failure to establish sustained capture with acceptable nonspecific injury makes H3 inconclusive rather than negative. Functional recordings use a common acute measurement rate.

## 5. Molecular and functional assays

### 5.1 RNA processing and NMD

Sequence-locked junction-specific digital PCR quantifies full-exon, upstream-splice, total SRL, and short-form transcripts. Allele-matched templates, no-template and no-reverse-transcriptase controls, and long-read sequencing validate structure. Allele-specific RNA expression, splice-site use, total abundance, and transcript stability are separate outcomes.

Translation inhibition alone is not specific evidence of NMD. An orthogonal UPF1 or SMG1 perturbation with controls is required for the mechanistic substudy where validated. The primary endpoint does not depend on this substudy.

### 5.2 Proteoform integrity

The primary protein result requires two sequence-specific 932-aa peptide readouts and separate intact-protein or size-resolved evidence. Two peptides from one digest are not independent analytical methods and do not control all sample-preparation, digestion, and recovery errors. Independent biological samples and technical standards estimate those variance components.

The 857-aa product requires direct junction-aware detection; AspN-PRM is a candidate only. Estimating 857 aa by subtraction is not confirmatory. The 486-aa product is sought explicitly. Heavy-standard response, fragmentation, linearity, lower limit of quantification, carryover, digestion recovery, and matrix effects are established before unblinding. If intact-protein or junction validation fails, the corresponding endpoint is not evaluable and RNA cannot be substituted silently.

### 5.3 SERCA2a, calcium, and rescue

SERCA2a abundance and half-life are separate outcomes. Calcium-transient amplitude, time to peak, decay constant, diastolic calcium, and caffeine-releasable SR content are recorded under common acute conditions. Pharmacological controls distinguish SERCA-dependent reuptake from other fluxes.

Rescue constructs use donor-matched 932- and 857-aa sequences. Localization, SR targeting, stability, and vector effects are validated before interpretation. Superior full-length rescue supports a proteoform-specific mechanism; equivalent rescue favors abundance; invalid localization or stability makes rescue inconclusive.

## 6. Statistical analysis and computational validation

### 6.1 Estimand and model

The primary estimand is the equal-weight arithmetic mean of the two background-specific genotype effects on the log scale. In the reference-coded factorial model it is `beta_genotype + 0.5 × beta_genotype_by_background`. The 50/50 weighting is scientific and fixed, never data-weighted.

Background, genotype, and their interaction are fixed effects. Clone is random within background and genotype. Batch is nested within clone unless the actual laboratory design documents shared batches. Technical error is modeled at measurement level or incorporated through the locked batch-summary analysis. Background-specific estimates and interaction intervals are always reported.

Material heterogeneity is prespecified as an absolute background-effect difference of at least `abs(log(0.8))` or opposite directions. Opposite directions preclude a unified cross-background claim regardless of the average effect. If the mixed model is not identifiable, the fallback is a clone-level summary model with fixed genotype, background, and interaction. The interaction is not removed merely for non-significance.

### 6.2 Hierarchical power scenarios

The simulator generates background → genotype → clone → batch → technical measurement data and fits the planned mixed model. The current scenario uses three clones, two batches, two technical measurements, and SDs of 0.10, 0.10, and 0.05. Results from 500 simulations per scenario are stored in `analysis/power_scenario_results.json`.

| Scenario | Average-effect power | Interaction power | Interpretation |
|---|---:|---:|---|
| Homogeneous 20% reduction | 85% | 5.8% | Preliminary average-effect scenario |
| 30% versus 10% reduction | 88% | 40% | Moderate heterogeneity is often missed |
| 40% versus 0% | 91% | 93% | Strong heterogeneity is detectable in this scenario |
| 30% reduction versus 10% increase | 45% | 85% | Sign reversal can hide a weak average effect |
| Null | 7.2% false positives | 5.6% | Slightly anti-conservative; calibration required |

The 20% minimum effect is conditional on biological rationale and assay precision. The planning target is technical SD ≤0.10 on the log scale unless final power analysis supports another threshold. Final submission requires blinded pilot variances, convergence audit, null calibration, and clone-level small-sample sensitivity.

### 6.3 Multiplicity, intervals, and refutation

The primary endpoint is singular. Molecular secondary, mechanistic, and rescue families are defined in `study.yml` and controlled with Holm's procedure. Missing observations are not imputed in the primary analysis. Leave-one-clone-out, background-specific, editing-direction, normalization, and robust-estimation analyses are mandatory.

Refutation requires the two-sided 95% normal mixed-model contrast interval to exclude a reduction of at least 20%, with a clone-level small-sample sensitivity interval. Discordance between these intervals makes refutation inconclusive. Non-significance alone is insufficient.

## 7. Interpretation rules

Molecular support requires concordant intact 932-aa reduction, direct 857-aa evidence, and consistent RNA changes across backgrounds. Molecular refutation requires adequate assay sensitivity and an interval excluding the minimum effect. An inadequate assay or interval spanning both no effect and the minimum effect is inconclusive.

Functional support requires a genotype-by-stress interaction, concordant SERCA2a/calcium evidence, and valid rescue. Molecular support without functional support remains a meaningful but separate result. Heterogeneity is reported rather than averaged away. The words *proof*, *validated geroprotector*, and *established longevity intervention* are prohibited.

## 8. Computational reproducibility and exploratory models

Analyses reusing GTEx, gnomAD, or public RNA-seq data underlying the conjecture are computational reproducibility. External replication requires unused samples and prospective outcomes. Every dataset record includes accession, download date, version, checksum where available, inclusion criteria, preprocessing, and exclusions. Key analyses require independent implementation and tests of linked variants, mapping bias, annotation sensitivity, allele assignment, NMD, tissue composition, and batch effects.

AlphaGenome 2 is prepared for exploratory RNA and splicing predictions using the locked VCF. It requires an API key and has not been run. SimpleFold2 inputs use the four SRL sequences and SERCA2a `P16615-2` (997 aa), not SERCA2b. Structural outputs cannot demonstrate binding, affinity, stability, or physiological function. No model output changes H1–H4 or the decision rules.

## 9. Limitations, open science, and feasibility

HiPSC-CMs do not reproduce adult or aged human hearts. Chronic pacing is not aging. Small effects may require human tissue or population studies. Sequence reconstruction does not prove expression or stability. Editing and rescue retain technical limitations even with structural QC and localization controls.

The protocol, snapshots, power code, analysis workflows, deviations, and nonidentifying raw-to-summary data will be released. Controlled-access data are cited without redistribution. Null and inconclusive results receive equal reporting.

The full critical path is nine months, with public technical or preliminary progress targeted by month six if funded. The $120,000 initial budget is a planning envelope requiring laboratory quotations. Submission requires an eligible PI and institution, validated assays, calibrated pacing, final power analysis, editing QC, and confirmation that the conjecture remains open [16].

## References

1. Anthropic. Claude Conjecture Genome Gazing 281. https://conjectures.claude.com/genome-gazing/281
2. Yoshida M, et al. Impaired Ca2+ store functions in sarcalumenin-deficient mice. *JBC.* 2005. https://doi.org/10.1074/jbc.M406618200
3. Conte E, et al. Sarcoplasmic reticulum Ca2+ buffer proteins. *Cells.* 2023. https://doi.org/10.3390/cells12050715
4. Shimura M, et al. Sarcalumenin alleviates stress-induced cardiac dysfunction. *Cardiovascular Research.* 2008. https://doi.org/10.1093/cvr/cvm019
5. Jiao Q, et al. Sarcalumenin is essential during endurance exercise training. *AJP-Heart.* 2009. https://doi.org/10.1152/ajpheart.00946.2008
6. Jiao Q, et al. Sarcalumenin in age-related cardiac dysfunction. *Cell Calcium.* 2012. https://doi.org/10.1016/j.ceca.2011.10.003
7. Cain BS, et al. Human SERCA2a levels correlate inversely with age. *JACC.* 1998. https://doi.org/10.1016/S0735-1097(98)00233-2
8. Hamilton S, Terentyev D. Calcium homeostasis and arrhythmogenesis in the aged heart. *IJMS.* 2019. https://doi.org/10.3390/ijms20102386
9. Young WJ, et al. Genetic analyses of electrocardiographic intervals. *Nature Communications.* 2022. https://doi.org/10.1038/s41467-022-32821-z
10. Pandi B, et al. Alternative-splicing-derived cardiac proteoforms. *Journal of Proteome Research.* 2024. https://doi.org/10.1021/acs.jproteome.3c00789
11. Ernst P, et al. Cardiac calcium regulation in hiPSC-CMs. *Frontiers in Cell and Developmental Biology.* 2022. https://doi.org/10.3389/fcell.2022.986107
12. GTEx Consortium. GTEx atlas of genetic regulatory effects. *Science.* 2020. https://doi.org/10.1126/science.aaz1776
13. Karczewski KJ, et al. Mutational constraint in 141,456 humans. *Nature.* 2020. https://doi.org/10.1038/s41586-020-2308-7
14. van der Wilt CN, et al. Isogenic-pair use in hiPSC-CM research. *European Heart Journal Open.* 2026. https://doi.org/10.1093/ehjopen/oeaf161
15. Anthropic. About Claude Conjectures. https://conjectures.claude.com/about
16. Anthropic. Claude Conjectures Grants FAQ. https://conjectures.claude.com/grants-faq
17. Xu H, Van Remmen H. SERCA as a potential intervention target in aging. *Skeletal Muscle.* 2021. https://doi.org/10.1186/s13395-021-00280-7
18. Ensembl. SRL transcripts and Variant Recoder for rs58255304. https://rest.ensembl.org/variant_recoder/human/rs58255304
19. NCBI RefSeq. NM_001435440.1 / NP_001422369.1. https://www.ncbi.nlm.nih.gov/nuccore/NM_001435440.1
20. UniProt. Q86TD4 and reviewed isoforms. https://www.uniprot.org/uniprotkb/Q86TD4/entry
