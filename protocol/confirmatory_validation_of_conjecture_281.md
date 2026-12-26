# Confirmatory Validation Architecture for Claude Conjecture 281

> **Status: DRAFT — proposed confirmatory architecture; pending host-lab PI, proteomics/editing facility, and independent biostatistician sign-off.**
>
> This document is **proposed, not active**. It does **not** modify, supersede, or activate archived [`paper/archive/preregistered_protocol_v1.2.md`](../paper/archive/preregistered_protocol_v1.2.md) (locked at Git blob `c7109b913c9294ac8b27ae7d123817f64ae1dd32`), nor does it change the pre-host status of [`protocol/study.yml`](study.yml). No new wet-lab results are reported.

---

## 1. Purpose and Architectural Separation

To maximize scientific rigor and evidential clarity, the Thale experimental program separates **independent replication of Anthropic's published molecular conjecture** from **causal locus dissection** and **Thale's own exploratory functional biology**. Each layer carries its own endpoints, decision criteria, and explicit permission to return a null or falsifying result:

| Layer | Aim | Core Question | Evidential Status |
|---|---|---|---|
| **Layer 1** | **Replication of Conjecture 281** (Confirmatory Aim 1) | Do unedited human `INS` vs `DEL` genotypes reproduce Anthropic's molecular observations on reading frame, long-form RNA deficit, upstream bypass splicing, and proteoform profile? | **Confirmatory** (pre-specified criteria; independent of Layer 3) |
| **Layer 2** | **Causal Validation** (Confirmatory Aim 2) | Does reciprocal isogenic editing of `rs58255304` alone (`INS→DEL` and `DEL→INS`) causally reproduce the RNA and proteoform shifts, separating `rs58255304` from linked variants (`rs9924822`, `rs76859811`, etc.)? | **Confirmatory** (establishes variant-level causality) |
| **Layer 3** | **Thale Functional Discovery** (Exploratory / Secondary Aim 3) | *Does the 75-amino-acid acidic segment of sarcalumenin alter calcium-handling physiology while leaving the conserved C-terminal folded domain intact?* | **Exploratory / Secondary** (conditional on Layers 1–2; cannot alter Layer 1 criteria) |

---

## 2. Layer 1 — Independent Replication of Conjecture 281 (Confirmatory Aim 1)

### 2.1 Primary source claims audited verbatim

Source: *A common human frameshift may reduce and shorten the long form of the muscle protein sarcalumenin*, Claude Conjectures Genome Gazing 281 (`https://conjectures.claude.com/genome-gazing/281`, dated **Dec 17, 2026**, version 1, Anthropic PBC).

#### Claim #1 — Reading frame & transcript architecture
- **Published claim:** In human GRCh38 (`chr16:4,206,727–4,208,104`, minus strand; GENCODE 44 `ENST00000572111.1`, `ENST00000399609.7`, GENCODE 50, RefSeq `NM_001435440`), the reference allele (`INS`, extra G) frameshifts the long-form-specific exon and hits a premature termination codon (PTC) at **486 aa**. The natural 1-bp deletion `rs58255304` (`chr16:4,206,754`, `TC→T`, `DEL`) restores the open reading frame to **932 aa**, matching the ancestral frame in **125 of 126** nonhuman primates (plus rabbit `P13666` and mouse `Q7TQ48`).
- **Upstream bypass:** Splicing at an upstream 5′ splice site removes the extra G (and 75 internal acidic residues) and restores the reading frame, encoding an **857-aa** shortened proteoform. In adult heart and skeletal muscle long-read RNA-seq, **695 of 759 (92%)** long-form mRNAs from the reference allele encoded proteins of approximately this shortened length.
- **Original caveat preserved:** In embryonic nanopore long reads, only **36%** of the reference allele's long-form mRNAs encoded a shortened version (versus ≥60% expected); Anthropic explicitly flagged this count as **uninformative** due to incomplete reads.

#### Claim #2 — Population frequency
- **Published claim:** In **gnomAD v4.1.1 genomes** (75,984 participants genotyped at `rs58255304`, 99.7% of samples), the frameshifted reference allele has frequency ~45%, and **22.8%** (**17,298 / 75,984**) carry two copies (`INS/INS`). Reference homozygosity varies by genetic ancestry group: African **6.2%** (1,282), non-Finnish European **26.5%** (8,989), South Asian **39.4%** (950), East Asian **52.3%** (1,349), matching Hardy–Weinberg expectations within each group. In a separate set of **152,292 gnomAD exomes**, reference homozygotes were **30.2%**. All other frameshifting variants in the long-form exon have genome AF ≤ 0.0002. A nonsense variant (`rs201805957`) is homozygous in 63 gnomAD participants, making a severe Mendelian phenotype in `INS/INS` homozygotes less likely.
- **Thale repository audit note:** In our independent snapshot check ([`public_evidence_report.md`](../analysis/public_evidence/public_evidence_report.md)), gnomAD v4.1 joint carries `filters: ["discrepant_frequencies"]` (exome `DEL` AF `0.4573` vs genome `DEL` AF `0.5448`), consistent with the genome-vs-exome homozygote gap noted above.

#### Claim #3 — Allele-specific RNA abundance & splice-site usage
- **Published claim:** Across **58 heterozygotes** from four public adult heart and skeletal muscle RNA-seq studies (`SRP602591`, `SRP526608`, `SRP439857`, `SRP614107`; alleles phased via linked marker `rs9924822`), the reference allele yielded **0.39×** as many reads from the long-form exon as the deletion allele (**95% CI 0.35–0.44**), whereas control exons shared with the short form (`SRL-473`) showed balanced allelic ratios (**1.04–1.08**).
- **Splice-site counts:** Full-exon spliced reads were **45** (ref) vs **3,649** (DEL), whereas upstream-bypass spliced reads were **665** (ref) vs **143** (DEL).
- **Original caveat preserved (critical):** Only **31%** of upstream-bypass reads were allele-assignable (via `rs13334970` or `rs9932378`) compared with **79%** of full-exon reads (assigned directly by the G-run). Therefore, **`665 vs 143` compares alleles at the bypass site and MUST NOT be compared directly against `45 vs 3,649` to estimate the ratio between splice sites.**
- **In-frame long-form mRNA fraction (strictly RNA, NOT protein):** In skeletal muscle from women, in-frame long-form mRNA represented **6%** of `SRL` mRNA in `INS/INS` homozygotes vs **16%** in `DEL/DEL` homozygotes; in ventricles (mostly failing hearts), **13%** vs **32%**.
- **Original LD caveat preserved:** A tightly linked missense variant could partly account for the splicing/abundance difference; observational RNA-seq alone does not resolve whether `rs58255304` itself alters splicing.

#### Claim #4 — Plasma peptide & cardiac trait associations
- **Published claim:** In published plasma mass spectrometry data (PMID `41310232`; 1,187 participants + second cohort of 303), a long-form peptide (**residues 54–74**, upstream of both splice sites and the frameshift) was **−0.47 SD** per copy of the reference allele of linked `rs9924822` (**`P = 2×10⁻³²`**). In a European-ancestry QRS GWAS (Young et al. 2022, 142,414 participants, credible set `GCST90179162`), `rs58255304` was a lead variant with **−0.21 ms** QRS duration per reference allele (**`P = 2.5×10⁻¹²`**). In Open Targets Platform 26.09 (with GTEx v10 left ventricle), colocalization posterior probability (**H4**) between QRS duration and long-form exon usage was **0.996** (calculated from the lead variant alone). Linked variants also show associations with heart rate and (in multi-trait analysis only) hypertrophic cardiomyopathy.
- **Original caveats preserved:**
  1. **Tight LD precludes causal assignment:** Any of **13–20** tightly linked variants could drive these associations (in our 1000 Genomes audit, [`phenotype_qtl_report.md`](../analysis/phenotype_qtl_audit/phenotype_qtl_report.md), `rs58255304` and `rs9924822` have `r² = 0.9928`, `D' = 1.0`, `4,999 / 5,008` concordant haplotypes).
  2. **Assay discordance in plasma:** Larger affinity-assay studies (Fenland, n = 10,708; deCODE, n = 35,559) found *higher* (not lower) plasma sarcalumenin with alleles partly linked to the reference allele.

### 2.2 Mechanistic hypotheses explicitly distinguished in Layer 1 & Layer 2

Anthropic's conjecture notes two non-mutually-exclusive RNA mechanisms that must be distinguished experimentally:
1. **Frameshift + nonsense-mediated decay (NMD):** Full-exon `INS` transcripts hit the PTC at codon 486 and undergo NMD, explaining the drop in full-exon reads (`45 vs 3,649`) but **not** an absolute increase in upstream-bypass reads (`665 vs 143`).
2. **G-run cis-acting splicing silencer / splice-site shift:** The extra guanine lengthens a poly-G tract between competing 5′ splice sites, potentially shifting splice-site selection directly toward the upstream bypass donor (citing **Wang et al. 2006**, *Mol Cell*, on exonic splicing silencers between competing splice sites, and **Rimoldi et al. 2013**, *PLoS ONE*, on dual roles of G-runs and hnRNP F in splicing regulation).

Reciprocal editing of `rs58255304` (Layer 2), optionally paired with an NMD-inhibition sensitivity control (e.g., cycloheximide or UPF1 perturbation, `TBD` by host PI), directly separates NMD-only loss from cis-acting G-run splicing modulation.

### 2.3 Computational audit vs required wet-lab replication matrix

| Conjecture 281 Claim | Already Checked Computationally by Thale | Requires Independent Wet-Lab Replication |
|---|---|---|
| **#1 Frame & 932/857/486/473 sequences** | Verified offline from locked Ensembl/NCBI/RefSeq snapshots ([`sequence_audit.md`](../analysis/sequence_audit.md)); exact 932, 857, 486, 473 aa derivations pass CI. | Confirm full-exon vs upstream-bypass transcript structures and junction ratios in genotyped human hiPSC-CMs / muscle cells via qualified dPCR + UMI targeted RNA-seq (Stage 0/1). |
| **#2 Population frequency & homozygosity** | Audited offline in [`public_evidence_report.md`](../analysis/public_evidence/public_evidence_report.md); gnomAD v4.1 `discrepant_frequencies` flag documented. | Donor hiPSC genotyping and phasing at `rs58255304`, `rs9924822`, and `rs76859811` (and assay primer sites) before experimental enrollment. |
| **#3 Allelic RNA ratio (0.39×) & bypass gain (665 vs 143)** | Exploratory Snaptron hiPSC-CM expression check completed ([`stage0_assay_plan_v1_0.md`](stage0_assay_plan_v1_0.md)); read-level reproduction data request logged ([`data_request_conjecture_281.md`](../analysis/evidence_audit/data_request_conjecture_281.md)). | Measure full-exon / bypass junction ratio, total long-form `SRL` RNA, and allele-specific expression across unedited `INS/INS`, `INS/DEL`, and `DEL/DEL` lines (Stage 1) and isogenic pairs (Stage 2). |
| **#4 Protein-level 932 reduction / 857 presence / cardiac signal** | Public MS atlases confirm `SRL-932` unique peptides (`AEEPEEGHQGR`, `ESPIIVAQEETEDANEEAPLR`) but 0 detections of `SRL-857` junction or `SRL-486` tail ([`public_evidence_report.md`](../analysis/public_evidence/public_evidence_report.md)); QTL/LD audited ([`phenotype_qtl_report.md`](../analysis/phenotype_qtl_audit/phenotype_qtl_report.md)). | Direct proteoform quantification (`SRL-932` primary estimand in SR-enriched fraction per [`h2_primary_estimand_addendum_v1_0.md`](h2_primary_estimand_addendum_v1_0.md); `SRL-857` intact/middle-down or qualified protease secondary; explicit search for `SRL-486`). |

---

## 3. Layer 2 — Causal Validation (Confirmatory Aim 2)

- **Design:** Reciprocal prime editing (`INS→DEL` on an `INS/INS` donor background and `DEL→INS` on a `DEL/DEL` donor background), generating independent unedited control and edited isogenic clones per background (exact clone count and 80%-power expansion rule per proposed [`statistical_analysis_addendum_v1_0.md`](statistical_analysis_addendum_v1_0.md)).
- **Causal isolation:** Because `rs58255304` sits in near-complete LD with `rs9924822` (`r² = 0.9928`) and nearby variants, reciprocal single-base editing at `rs58255304` while holding the rest of the haplotype fixed is the decisive test of whether `rs58255304` itself — rather than a linked variant — drives:
  1. **H1 (RNA):** Shift in full-exon vs upstream-bypass junction ratio and total long-form `SRL` mRNA.
  2. **H2 (Protein):** Proposed primary estimand `fmol SRL-932 / µg total protein` in the same SR-enriched fraction ([`h2_primary_estimand_addendum_v1_0.md`](h2_primary_estimand_addendum_v1_0.md); SR fractionation SOP drafted in [`sr_enrichment_sop_DRAFT_v0_1.md`](sr_enrichment_sop_DRAFT_v0_1.md)), with `857/(932+857)` as key secondary readout and explicit screening for `SRL-486`.
- **Pre-editing technical prerequisites:** Donor genotyping/phasing at `rs76859811` and primer SNP sites ([`donor_haplotype_report.md`](../analysis/donor_haplotype_screening/donor_haplotype_report.md)), plus host-lab pilot evaluation of the multi-spacer + short-RTT (`13–24 nt`) epegRNA panel ([`second_tool_comparison/report.md`](../analysis/prehost_design/second_tool_comparison/report.md)).

---

## 4. Layer 3 — Thale Functional Discovery (Exploratory / Secondary Aim 3)

### 4.1 Central motivating question

> *Does the 75-amino-acid acidic segment of sarcalumenin alter calcium-handling physiology while leaving the conserved C-terminal folded domain intact?*

- **In-silico structural context (hypothesis-generating only):** In our exploratory AlphaFold 3 monomer predictions ([`alphafold_server_run/README.md`](../analysis/proteoform_biophysics/alphafold_server_run/README.md)), `SRL-857` retains the folded C-terminal domain (mean pLDDT `86.76`; Dynamin-type G-core Cα RMSD `0.22 Å` to `SRL-932`) while lacking 75 residues of the disordered acidic luminal tail (mean pLDDT `23.59`). This is strictly *in silico* structural context — it is **not** experimental evidence of protein stability, Ca²⁺-binding affinity, or SERCA2a interaction, and the AF3 `SRL + SERCA2a` complex predictions are topologically impossible *in vivo* (0 luminal contacts, `ipTM = 0.15–0.18`) and support no conclusion about binding or non-binding.

### 4.2 Exploratory functional endpoints (conditional on Layer 1–2 confirmation)
1. **SERCA2a abundance, half-life/stability, and ATPase activity** (basal and under chronic pacing/stress; motivated by Shimura et al. 2007 and Jiao et al. 2009 in *Srl* knockout mice).
2. **SR Ca²⁺ content** (caffeine-releasable Ca²⁺ load).
3. **Ca²⁺ transient kinetics** (amplitude, time-to-peak, decay τ / `t50`, diastolic Ca²⁺).
4. **Store-operated calcium entry (SOCE) contribution** (exploratory).
5. **Stress / rate-dependence** (paired 1-Hz vs 3-Hz chronic pacing stress, calibrated for capture, viability, and nonspecific injury prior to unblinding).
6. **Lineage comparison** (cardiac hiPSC-CM vs skeletal myotube, if separately resourced).

---

## 5. Operational Stage Mapping & Governance Rules

### 5.1 Unified Stage 0 / 1A / 1B / 2 sequence & crosswalk

To keep a single numbering scheme across the protocol and grant documents, the three scientific layers map onto the repository's grant stages as **Stage 0 → Stage 1A → Stage 1B → Stage 2** (splitting prior grant Stage 1 into unedited baseline replication `1A` and reciprocal causal editing `1B`, while keeping `Stage 2` for conditional functional discovery):

| Unified Stage | Scientific Layer | Prior Grant Framing | Scope | Gate / Stop Rule |
|---|---|---|---|---|
| **Stage 0 — Assay Validation** | Pre-confirmatory technical gate | Stage 0 (months 0–2) | Qualify RNA dPCR / UMI-RNA-seq (LoD, LoQ, junction specificity) per [`stage0_assay_plan_v1_0.md`](stage0_assay_plan_v1_0.md); qualify SR-enriched proteomics (`SRL-932` LoQ, SR enrichment markers, recovery/mass-balance, carryover/blank behavior) per [`proteoform_assay_feasibility_v1_0.md`](proteoform_assay_feasibility_v1_0.md) & [`sr_enrichment_sop_DRAFT_v0_1.md`](sr_enrichment_sop_DRAFT_v0_1.md). | **Hard gate:** Do not proceed to confirmatory readouts if RNA or protein assays fail LoQ/specificity; if protein assay fails, H2 is declared *not evaluable* (RNA is never substituted silently). |
| **Stage 1A — Conjecture 281 Replication** | **Layer 1** (Observational replication) | Stage 1 (baseline sub-step) | Measure full-exon / bypass junction ratio, total long-form `SRL` RNA, and `SRL-932` / `SRL-857` (and `SRL-486`) protein across unedited `INS/INS`, `INS/DEL`, and `DEL/DEL` donor lines (multiple independent genetic backgrounds where available). | Confirms or falsifies the observational molecular phenotype in the cellular model before committing editing resources. |
| **Stage 1B — Causal Reciprocal Editing** | **Layer 2** (Causal validation) | Stage 1 (editing & H1/H2; RNA by mo 6, protein by mo 7–9) | Execute `INS→DEL` and `DEL→INS` prime editing, QC clones (on-target zygosity, indel/structural integrity, off-target panel), differentiate in blinded randomized batches ([`batch_manifest_template.csv`](batch_manifest_template.csv)), and re-measure Stage 1A RNA + protein endpoints. | Establishes or falsifies direct causal sufficiency/necessity of `rs58255304` independent of linked LD variants. |
| **Stage 2 — Functional Discovery** | **Layer 3** (Exploratory / conditional) | Stage 2 (months 6–9, gated on the Stage 1B H1 RNA readout) | Run paired basal vs chronic-pacing SERCA2a and Ca²⁺ physiology assays on validated isogenic lines. | **Conditional:** Interpreted only after Stage 1B (Layer 2) confirms the molecular proteoform shift. |

### 5.2 Non-negotiable governance rules
1. **Separate confirmation/falsification criteria per layer:** Each layer has its own pre-specified endpoints and decision thresholds (locked by PI + biostatistician before unblinding).
2. **No retroactive criterion changes:** Exploratory findings from Layer 3 (or post-hoc assay observations) **may never retroactively modify** Layer 1 or Layer 2 confirmatory endpoints, thresholds, or inclusion/exclusion rules.
3. **Publishable null outcomes:** A confirmed Layer 1/Layer 2 molecular mechanism paired with a null Layer 3 functional result is a **complete, high-value, publishable scientific finding** — not a failed study.
4. **Prospective registration:** Final host-specific parameters, sample sizes, and statistical thresholds must be frozen with an immutable public timestamp before confirmatory data collection or unblinding.

---

## 6. Proposed Manuscript Structure

- **Part I — Independent Reproduction (Layer 1):** Molecular verification of Conjecture 281 (reading frame, RNA junction ratios, allelic imbalance, and proteoform detection across unedited genotypes).
- **Part II — Causal Locus Dissection (Layer 2):** Reciprocal isogenic editing at `rs58255304` isolating the 1-bp G-run indel from linked variants (`rs9924822`) and separating NMD from cis-acting splicing modulation.
- **Part III — Functional Biology (Layer 3, Exploratory):** SERCA2a stability/activity, SR Ca²⁺ content, transient kinetics, SOCE, and high-frequency pacing stress across `SRL-932` vs `SRL-857` proteoform states.
- **Part IV — Evolutionary & Physiological Interpretation:** Population-genetic context (ancestral `DEL` vs derived `INS` frequency cline) framed strictly by what Parts I–III actually demonstrate, without extrapolating unmeasured clinical or geroprotective benefit.
