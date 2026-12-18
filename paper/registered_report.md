# A preregistered causal test of a common human SRL frameshift affecting sarcalumenin isoforms and cardiac calcium handling

**Stage 1 Registered Report**  
Thale research program  
Protocol version 1.0 — 18 December 2026

> **Document status:** No new experimental results are reported or implied. The final manuscript will be written after unblinded analysis, and all confirmatory outcomes will be reported whether positive, negative, or inconclusive.

## Abstract

AI-generated biological conjectures are useful only if they can be converted into discriminating, reproducible experiments. This Stage 1 Registered Report specifies a causal test of Claude Conjecture Genome Gazing 281, which proposes that the common human SRL reference allele at rs58255304 reduces and shortens the long form of sarcalumenin [1]. The project separates three claims that are easily conflated: allele-specific RNA processing, production of distinct sarcalumenin proteoforms, and functional effects on SERCA2a-dependent calcium handling under sustained cardiac demand.

The primary confirmatory comparison is between reciprocal isogenic human induced pluripotent stem cell-derived cardiomyocytes carrying the frame-disrupting insertion allele and the frame-restoring deletion allele. The primary endpoint is the abundance of the full-exon-encoded long sarcalumenin proteoform, normalized to total sarcalumenin, under basal conditions. Key secondary endpoints quantify the shortened proteoform, isoform-resolved RNA, SERCA2a stability, sarcoplasmic-reticulum calcium reuptake, and genotype-by-stress interactions. Matched-expression rescue with full-length and shortened long-form constructs tests whether observed functional effects are attributable to sarcalumenin rather than editing or clonal background.

Public-data analyses are treated as computational reproducibility, not independent biological replication, because overlapping public datasets informed the original conjecture. The design uses two genetic backgrounds, reciprocal editing, multiple clones, blinded assays, independent differentiation batches as experimental units, and explicit criteria for support, refutation, and inconclusive evidence. Its scientific contribution will be a direct human causal test of a common regulatory variant, an isoform-resolved experimental resource, and a reusable model for converting AI-generated conjectures into falsifiable biological research.

**Keywords:** SRL; sarcalumenin; rs58255304; SERCA2a; cardiac aging; alternative splicing; proteoforms; hiPSC-CM; CRISPR; AI-generated hypotheses; registered report

## 1. Significance and background

### 1.1 The conjecture

Claude Conjecture 281 concerns a one-base difference in a guanine run within an exon unique to the long form of SRL. For clarity, this protocol calls the frame-disrupting reference state INS and the one-base deletion state DEL, without implying insertion or deletion relative to ancestry. The conjecture proposes that INS reduces long-form RNA, favors an upstream splice site that bypasses the frameshift, and leaves carriers with less long-form sarcalumenin, predominantly a shortened proteoform [1].

Anthropic reports allele-specific RNA evidence, population-genetic data, long-read transcript evidence, plasma-peptide associations, and a small association with QRS duration [1]. These observations motivate an experiment but do not establish that rs58255304 itself is causal, because multiple linked variants could account for the human associations.

### 1.2 Sarcalumenin and cardiac resilience

Sarcalumenin is a luminal sarcoplasmic-reticulum calcium-binding protein expressed in striated muscle. Long and short products arise through alternative RNA processing, and loss of sarcalumenin impairs calcium-store function in mouse muscle [2,3]. Sarcalumenin interacts with SERCA2a and can prolong SERCA2a protein stability. Sarcalumenin-deficient mice show exaggerated cardiac dysfunction after pressure overload, and endurance training reduces SERCA2a expression and cardiac performance in knockout animals while producing opposite adaptive changes in wild-type controls [4,5].

The geroscience rationale is direct but must not be overstated. In senescent mice, sarcalumenin loss is associated with greater SERCA2 downregulation, cardiac stress, impaired exercise tolerance, and progressive dysfunction [6]. Human myocardial SERCA2a has been reported to decline with age, and altered calcium homeostasis is a recognized feature of cardiac aging [7,8]. These findings justify studying cardiac reserve and age-related vulnerability; they do not show that the human SRL variant changes lifespan or that sarcalumenin is already a validated geroprotective target.

### 1.3 Why a causal human experiment is needed

The SRL locus has been implicated in electrocardiographic traits in large human genetic studies, but association and colocalization cannot by themselves identify the causal molecular event [9]. A discriminating experiment must edit the focal variant while holding genetic background constant, measure the predicted proteoforms directly, and test function under a demand that can reveal a latent deficit. A null result under unstressed conditions alone would not adequately test the stress-dependent extension.

## 2. Knowledge gap and contribution

Scoping searches conducted on 18 December 2026 using the terms *sarcalumenin SRL rs58255304*, *sarcalumenin alternative splicing long isoform*, and *SRL rs9924822 QRS duration* identified relevant work on sarcalumenin biology, cardiac proteoforms, and electrocardiographic genetics, but no published direct isogenic test of rs58255304. This scoping result is not proof of novelty. Before experimental unblinding, the review will be expanded across PubMed, Europe PMC, Google Scholar, bioRxiv, medRxiv, and citation chains using variant synonyms and SRL transcript identifiers. Any directly overlapping work will be incorporated without changing the registered outcomes.

Alternative splicing can generate spatially and functionally distinct cardiac proteoforms, making isoform-resolved protein measurement essential [10]. The planned work addresses four gaps: causality of the focal allele; direct detection of full-length and shortened long-form sarcalumenin; separation of RNA effects from protein effects; and discrimination between constitutive and stress-dependent functional consequences.

The work is also a methodological demonstration for AI-assisted science. The unit of evaluation is not whether an AI system can produce a plausible narrative, but whether its conjecture survives independent implementation, direct molecular measurement, causal perturbation, and prospective decision rules. A clear refutation is a useful scientific result rather than a failed project.

## 3. Hypotheses and outcomes

- **H1 — RNA processing:** Relative to DEL/DEL cells, INS/INS cells will show less full-exon long-form SRL RNA and greater use of the upstream splice site that restores frame.
- **H2 — Proteoforms:** INS/INS cells will show less full-exon-encoded long sarcalumenin and a higher proportion of the shortened long proteoform.
- **H3 — Mechanism under demand:** Under sustained electrical demand, INS/INS cells will show reduced SERCA2a stability and impaired SERCA-dependent calcium reuptake relative to DEL/DEL cells; these differences will be smaller or absent under basal conditions.
- **H4 — Specificity:** Matched expression of the full-length long proteoform will rescue the molecular and functional phenotype more effectively than matched expression of the shortened proteoform.

H1 and H2 directly test the published conjecture; H3 and H4 test its proposed cardiac mechanism.

| Level | Endpoint | Interpretation |
|---|---|---|
| Primary | Full-exon-encoded long SRL protein normalized to total SRL in INS/INS versus DEL/DEL hiPSC-CMs under basal conditions | Direct molecular test of reduced full-length long-form sarcalumenin |
| Key secondary | Shortened long SRL proteoform as a fraction of total long SRL protein | Tests the predicted shift toward the shortened proteoform |
| Key secondary | Full-exon and upstream-splice SRL RNA measured by junction-specific assays and long-read sequencing | Distinguishes transcriptional, splicing, and decay effects |
| Mechanistic | SERCA2a protein half-life and abundance; SERCA-dependent calcium decay; caffeine-releasable SR calcium | Tests SERCA2a stabilization and calcium handling |
| Mechanistic | Genotype-by-demand interaction after sustained electrical pacing | Tests latent loss of cardiac reserve rather than only baseline phenotype |
| Specificity | Rescue by full-length versus shortened long-form constructs at matched expression | Separates SRL proteoform effects from editing and clone effects |

## 4. Study design

### 4.1 Experimental model

Human induced pluripotent stem cell-derived cardiomyocytes provide a human, editable system with measurable calcium cycling. Their immaturity is a material limitation, so differentiation, maturation, and measurement conditions will be standardized, and conclusions will be restricted to the model unless human myocardium validates the finding [11].

Two donor hiPSC backgrounds will be selected, one homozygous INS and one homozygous DEL at rs58255304. Reciprocal precision editing will generate DEL/DEL cells in the INS background and INS/INS cells in the DEL background. Two independently edited clones per genotype per background will be retained. This bidirectional design controls for donor background and reduces the probability that an editing-direction artifact explains the result.

If one reciprocal edit is unsuccessful after the prespecified editing window, the protocol permits completion with one reciprocal background plus an unedited donor panel for generalizability. This deviation will be labeled and will not be presented as equivalent to two reciprocal backgrounds.

### 4.2 Experimental unit and replication

The experimental unit is an independent differentiation batch, not an individual cell, imaging field, well, or technical assay replicate. The minimum design comprises 12 independent batches per genotype: two backgrounds × two clones × three independent differentiations. Aliquots from each batch are randomized to basal or sustained-demand conditions, creating paired stress comparisons. Technical replicates are averaged within batch before inference.

A blinded internal pilot after six batches per genotype will estimate batch-level variance without inspecting genotype effect estimates. If variance exceeds the planning assumption, the sample may be increased to a maximum of 18 batches per genotype. No other sample-size change is permitted without a dated protocol amendment and disclosure in the final report.

### 4.3 Experimental conditions

Cardiomyocytes will be matured under a fixed protocol and assayed at the same differentiation age. The basal condition is continuous 1 Hz electrical field stimulation. The sustained-demand condition is 3 Hz stimulation for 72 hours. Functional recordings will be made at a common acute measurement rate so that chronic adaptation is not confounded with the immediate effect of stimulation frequency.

Pilot calibration may lower the sustained frequency if prespecified viability thresholds are breached; the calibrated condition will be fixed before genotype labels are revealed.

### 4.4 Decision gates

1. **Identity and editing:** genotype, on-target sequence, karyotype, pluripotency before differentiation, cardiomyocyte purity, and mycoplasma status meet host-laboratory quality standards.
2. **Analytical validity:** junction assays and targeted proteomics detect synthetic or recombinant standards with acceptable linearity, specificity, and reproducibility before experimental samples are unblinded.
3. **Functional testing:** sustained demand produces acceptable viability and measurable calcium transients in both genotypes. Failure of this gate makes the stress extension inconclusive, not negative.

## 5. Computational reproducibility

Public-data work will reproduce the variant annotation, RNA-junction definitions, allele-specific analyses, and reported direction of effects using versioned references and openly documented workflows. GTEx and gnomAD are core resources for the original conjecture [12,13]. The analysis will record exact reference builds, transcript identifiers, accessions, inclusion criteria, code versions, and deviations.

Analyses of data already used by Anthropic will be labeled computational reproducibility. They are not independent validation and will not be counted as new biological evidence. A dataset will qualify as an external molecular replication only if its samples and measurements did not contribute to the conjecture and its analysis plan is fixed before genotype-outcome associations are inspected. If no such dataset is available, the paper will state that independent evidence comes from the new laboratory experiment alone.

The computational workflow will test alternative explanations that can be evaluated without individual-level controlled data: marker-variant dependence, transcript-annotation sensitivity, junction-mapping ambiguity, and robustness to mapping parameters. No genome-wide search for additional candidates will be folded into the confirmatory analysis. Any exploratory finding will be quarantined in a separately labeled section and will not influence the registered hypotheses.

## 6. Experimental methods

### 6.1 Genotyping and precision editing

Donor lines will be genotyped by PCR amplicon sequencing across rs58255304 and the linked marker region. Precision editing will use a validated CRISPR-based approach appropriate to a one-base insertion or deletion. Edited clones will undergo on-target sequencing across the full long-form exon and proximal splice region, copy-number and karyotype assessment, and screening of a prespecified set of high-ranked predicted off-target sites. Parental, mock-edited, and edited clones will be carried through identical culture and differentiation procedures.

Genotype groups will not be represented by a single clone. Concordance across reciprocal backgrounds and multiple clones is required for a strong causal interpretation. A result driven by one clone will be downgraded and investigated as a potential clonal artifact.

### 6.2 RNA isoform measurement

Total RNA will be extracted with DNase treatment. Junction-specific reverse-transcription digital PCR will quantify full-exon long-form transcripts, upstream-splice frame-restoring transcripts, total SRL transcripts, and short-form transcripts. Assays will be validated with allele-matched synthetic templates and no-reverse-transcriptase controls. Long-read cDNA or direct-RNA sequencing will be used on a prespecified subset to resolve full-length isoform structure and detect unanticipated splice products.

Nonsense-mediated decay will be evaluated by a time-matched translation-inhibition experiment in a mechanistic substudy, with appropriate toxicity controls. This experiment is explanatory and will not redefine the primary endpoint. Allele-specific RNA estimates will be reported separately from total transcript abundance so that altered decay and altered splicing are not conflated.

### 6.3 Isoform-resolved protein measurement

Targeted parallel-reaction-monitoring mass spectrometry will quantify peptides shared by SRL products, peptides specific to the long form, peptides in the region removed by upstream splicing, and, if a suitable junction peptide is generated, a peptide diagnostic of the shortened long proteoform. Heavy isotope-labeled peptide standards will support absolute or relative quantification. Target identity will be confirmed by retention time and fragment-ion concordance. Assay linearity, lower limits of quantification, digestion recovery, and carryover will be established before sample analysis.

Immunoblotting with validated N-terminal, deleted-region, and shared-region reagents will provide orthogonal evidence where antibody performance permits. A band at an expected molecular weight alone will not be considered isoform proof. The primary protein endpoint will be calculated from the targeted proteomic measurement; immunoblots will be supportive.

### 6.4 SERCA2a stability and abundance

SERCA2a abundance will be measured by quantitative immunoblot or targeted proteomics with total-protein normalization. SERCA2a stability will be estimated from a time-resolved translation-shutoff experiment, with viability and global-protein controls. Phospholamban, RyR2, calsequestrin, and NCX1 will be measured as secondary calcium-handling markers to detect broad remodeling rather than an isolated SERCA2a change. These additional markers are not independent confirmations of the primary hypothesis.

### 6.5 Calcium handling

Cytosolic calcium transients will be recorded using a validated fluorescent or genetically encoded indicator under constant temperature and acute pacing. Prespecified features are transient amplitude, time to peak, decay time constant, and diastolic calcium. Caffeine-evoked release will estimate SR calcium content. SERCA-dependent reuptake will be distinguished from extrusion and mitochondrial uptake using an established pharmacological dissection, including SERCA inhibition with appropriate vehicle controls.

Analysis will use batch-level summaries from all eligible cells, with cell-level distributions retained for transparency. Cells will not be selected on the basis of response direction. Prespecified quality thresholds will exclude only technical failures such as focus loss, indicator saturation, failure to capture pacing, or motion artifacts, applied identically across blinded groups.

### 6.6 Rescue and isoform specificity

INS/INS cells will receive constructs encoding the full-length 932-residue long proteoform, the predicted 857-residue shortened proteoform, or an empty-vector control. Expression will be matched between constructs and kept within a prespecified multiple of endogenous long-form abundance. The rescue experiment will use at least six independent differentiation batches per condition across multiple clones. The key contrast is full-length versus shortened construct at matched expression, not either construct versus an unmatched high-expression control.

Rescue of SERCA2a stability and calcium handling by the full-length construct, with weaker or absent rescue by the shortened construct, would support a proteoform-specific mechanism. Equivalent rescue by both constructs would instead favor an abundance-based mechanism. Lack of rescue despite verified expression will remain a valid negative mechanistic result and will prompt examination of model maturity, localization, and construct behavior rather than post hoc replacement of the endpoint.

## 7. Bias control and quality assurance

The protocol follows the principle that isogenic designs require transparent donor, variant, editing, differentiation, maturation, and functional reporting [14]. Mandatory controls are:

- **Allocation:** genotype and condition positions randomized across plates, with plate layout included in batch records.
- **Blinding:** an independent team member assigns coded labels; imaging, proteomic acquisition, and primary analysis occur without genotype labels.
- **Replication:** independent differentiation batches are the inferential unit; multiple clones and reciprocal backgrounds test robustness.
- **Assay controls:** synthetic nucleic-acid templates, heavy peptides, no-template and no-reverse-transcriptase controls, vehicle controls, and calibration curves as applicable.
- **Exclusions:** thresholds fixed before unblinding; excluded batches and reasons reported after analysis.
- **Deviations:** amendments dated, justified, and published; outcome changes after unblinding labeled exploratory.
- **Reagent provenance:** cell-line identifiers, editing reagents, antibodies, instrument settings, and software versions reported.

## 8. Statistical analysis plan

### 8.1 Primary model

Analyses will be implemented in a version-controlled script using raw-to-summary data without manual editing. Estimates will be reported with 95% confidence intervals and exact P values where applicable. Statistical significance will not be equated with biological importance.

The primary outcome will be log-transformed after addition of a validated small constant only if zeros occur. The primary contrast is INS/INS versus DEL/DEL under basal conditions. A linear mixed-effects model will include genotype as a fixed effect and background, clone within background-genotype, and differentiation batch as random effects where identifiable. The estimand is the geometric mean ratio of full-exon-encoded long SRL protein to total SRL. If model identifiability fails, a prespecified clone-level summary analysis will be used, with background treated as a blocking factor.

### 8.2 Secondary and mechanistic models

The shortened-proteoform fraction and junction-specific RNA outcomes will use analogous mixed models. Stress experiments will include fixed effects for genotype, sustained demand, and their interaction, with random effects for background, clone, and batch and a batch-level pairing term where required. The principal functional test is the genotype-by-demand interaction, followed by prespecified simple effects. Rescue models will include construct as a fixed effect and clone and batch as random effects.

### 8.3 Multiplicity, missing data, and robustness

No multiplicity adjustment is applied to the single primary endpoint. Key secondary molecular endpoints will be controlled within their family using Holm's procedure. Mechanistic and rescue outcomes will be reported with family-wise Holm-adjusted confidence statements or clearly labeled as estimation-focused if power is inadequate.

Missing observations will not be imputed for the primary analysis. Sensitivity analyses will include complete batches only, all available batches under a missing-at-random assumption, and exclusion of any batch failing prespecified technical criteria. Further analyses will test background-specific effects, reciprocal editing direction, clone influence, alternative normalization, and removal of extreme observations using a prespecified robust estimator. A sign reversal between backgrounds will be treated as evidence of heterogeneity rather than averaged away.

## 9. Interpretation and decision rules

| Finding | Required evidence | Scientific conclusion |
|---|---|---|
| Molecular support | INS/INS shows lower full-exon long SRL protein, a concordant increase in shortened long SRL, and directionally consistent RNA changes across both backgrounds | The central molecular conjecture is supported in the tested human cardiomyocyte model |
| Molecular refutation | The primary confidence interval excludes a prespecified reduction of 20% or more and the shortened-proteoform prediction is not observed | The conjecture is not supported at the tested sensitivity and conditions |
| Inconclusive molecular result | Assay sensitivity is inadequate or confidence intervals include both no effect and a 20% or greater reduction | No confirmatory claim; report precision and technical limits |
| Functional support | A genotype-by-demand interaction, concordant SERCA2a stability and calcium changes, and isoform-specific rescue | Supports the proposed SERCA2a-dependent stress mechanism |
| Molecular support without functional support | H1/H2 supported but H3/H4 not supported with adequate precision | RNA/protein effect and cardiac mechanism are separable; no stress phenotype is claimed |
| Heterogeneous result | Effect differs materially by background, clone, or editing direction | Causality is unresolved or context-dependent; report moderators rather than selecting a favorable subgroup |

The 20% threshold is a prespecified minimum effect for clear molecular support, not a claim that smaller effects are biologically irrelevant. Smaller effects will be estimated and reported, but the abstract will not describe the conjecture as decisively confirmed if the evidence is compatible with a trivial effect. Experimental support will be phrased as model- and condition-specific. The words *proof*, *validated geroprotector*, and *established longevity intervention* will not be used.

## 10. Limitations

HiPSC-CMs do not reproduce the full electrophysiological, structural, endocrine, and mechanical environment of the adult or aged human heart. Maturation can improve calcium cycling but does not remove this limitation. A common variant with small physiological effects may require a human tissue or population study for detection; a cellular null result can bound only the tested conditions.

Editing a single base tests the focal variant but does not recreate every regulatory feature of human myocardium. Proteoform-specific antibodies may be inadequate; targeted mass spectrometry therefore carries the primary protein burden, but splice-junction peptides may be difficult to detect. Exogenous rescue can mislocalize or overexpress a protein even when abundance is matched, so rescue is supporting rather than sole causal evidence.

The study does not test lifespan, healthspan, clinical outcomes, or therapeutic efficacy. QRS associations are motivation rather than a clinical endpoint. The proposed work cannot establish that rs58255304 explains age-related human cardiac decline. It can establish or reject a specific molecular mechanism and provide a rationale for subsequent human tissue, aged-animal, or genotype-stratified physiological studies.

## 11. Open science and data availability

Before experimental unblinding, the dated protocol, primary endpoint, sample-size rules, analysis models, and interpretation criteria will be deposited with a DOI or immutable timestamp. The public project will contain the computational workflow, reference manifests, editing and assay metadata, raw and processed nonidentifying laboratory data, analysis code, and a machine-readable deviations log. Controlled-access human data will be cited without redistribution. Raw imaging, proteomic files, and unfiltered batch-level observations will be retained and released with appropriate metadata.

The final preprint or article will report positive, negative, and inconclusive outcomes. This aligns with the Claude Conjectures model, under which experimental findings belong to the investigating laboratory and null results are useful [15]. Anthropic's grant program asks grantees to share results publicly within six months of the award; this project adopts that timeline as an open-science target [16].

## 12. Implications for geroscience

If the molecular and stress hypotheses are supported, the work would identify a common human genetic context in which sarcalumenin-dependent SERCA2a maintenance differs. That would motivate genotype-aware studies of cardiac reserve, sustained exercise, hypertension, and aging. Given prior evidence that SERCA function can influence age-associated muscle dysfunction, it could also generate testable intervention hypotheses [17]. It would not justify immediate claims that modifying SRL is safe or beneficial across tissues.

A molecularly supported but functionally negative result would still prevent an attractive genetic association from being overinterpreted and would define where sarcalumenin biology stops predicting cellular physiology. A molecular refutation would redirect attention toward linked variants, annotation artifacts, or context-specific processing. Each outcome produces reusable isoform maps, assays, and causal evidence relevant to both cardiovascular biology and the evaluation of AI-generated scientific hypotheses.

## References

1. Anthropic. *A common human frameshift may reduce and shorten the long form of the muscle protein sarcalumenin.* Claude Conjectures, Genome Gazing 281. Accessed 18 December 2026. https://conjectures.claude.com/genome-gazing/281
2. Yoshida M, et al. Impaired Ca2+ store functions in skeletal and cardiac muscle cells from sarcalumenin-deficient mice. *Journal of Biological Chemistry.* 2005;280:3500–3506. https://doi.org/10.1074/jbc.M406618200
3. Conte E, et al. Sarcoplasmic reticulum Ca2+ buffer proteins: a focus on the yet-to-be-explored role of sarcalumenin in skeletal muscle health and disease. *Cells.* 2023;12:715. https://doi.org/10.3390/cells12050715
4. Shimura M, et al. Sarcalumenin alleviates stress-induced cardiac dysfunction by improving Ca2+ handling of the sarcoplasmic reticulum. *Cardiovascular Research.* 2008;77:362–370. https://doi.org/10.1093/cvr/cvm019
5. Jiao Q, et al. Sarcalumenin is essential for maintaining cardiac function during endurance exercise training. *American Journal of Physiology-Heart and Circulatory Physiology.* 2009;297:H576–H582. https://doi.org/10.1152/ajpheart.00946.2008
6. Jiao Q, Takeshima H, Ishikawa Y, Minamisawa S. Sarcalumenin plays a critical role in age-related cardiac dysfunction due to decreases in SERCA2a expression and activity. *Cell Calcium.* 2012;51:31–39. https://doi.org/10.1016/j.ceca.2011.10.003
7. Cain BS, et al. Human SERCA2a levels correlate inversely with age in senescent human myocardium. *Journal of the American College of Cardiology.* 1998;32:458–467. https://doi.org/10.1016/S0735-1097(98)00233-2
8. Hamilton S, Terentyev D. Altered intracellular calcium homeostasis and arrhythmogenesis in the aged heart. *International Journal of Molecular Sciences.* 2019;20:2386. https://doi.org/10.3390/ijms20102386
9. Young WJ, et al. Genetic analyses of the electrocardiographic QT interval and its components identify additional loci and pathways. *Nature Communications.* 2022;13:5144. https://doi.org/10.1038/s41467-022-32821-z
10. Pandi B, et al. Tissue usage preference and intrinsically disordered region remodeling of alternative splicing derived proteoforms in the heart. *Journal of Proteome Research.* 2024;23:3161–3173. https://doi.org/10.1021/acs.jproteome.3c00789
11. Ernst P, et al. Cardiac calcium regulation in human induced pluripotent stem cell cardiomyocytes: implications for disease modeling and maturation. *Frontiers in Cell and Developmental Biology.* 2022;10:986107. https://doi.org/10.3389/fcell.2022.986107
12. GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. *Science.* 2020;369:1318–1330. https://doi.org/10.1126/science.aaz1776
13. Karczewski KJ, et al. The mutational constraint spectrum quantified from variation in 141,456 humans. *Nature.* 2020;581:434–443. https://doi.org/10.1038/s41586-020-2308-7
14. van der Wilt CN, et al. Setting the stage for cardiomyopathy gene editing trials: a systematic review of isogenic pair use in human induced pluripotent stem cell-derived cardiomyocyte research. *European Heart Journal Open.* 2026;6:oeaf161. https://doi.org/10.1093/ehjopen/oeaf161
15. Anthropic. *About Claude Conjectures.* Accessed 18 December 2026. https://conjectures.claude.com/about
16. Anthropic. *Claude Conjectures Grants FAQ.* Accessed 18 December 2026. https://conjectures.claude.com/grants-faq
17. Xu H, Van Remmen H. The sarcoendoplasmic reticulum calcium ATPase (SERCA) pump: a potential target for intervention in aging and skeletal muscle pathologies. *Skeletal Muscle.* 2021;11:25. https://doi.org/10.1186/s13395-021-00280-7
