# Preregistered causal test of a common human SRL frameshift affecting sarcalumenin isoforms and cardiac calcium handling

**Preregistered Experimental Protocol / Stage 1 Registered Report Proposal**  
Thale research program  
Protocol version 1.1 — 18 December 2026

> **Status:** No new experimental results are reported or implied. Formal Registered Report status requires journal peer review before confirmatory results are known. All confirmatory outcomes will be reported whether positive, negative, or inconclusive.

## Abstract

AI-generated biological conjectures are useful only if they can be converted into discriminating, reproducible experiments. This protocol specifies a causal test of Claude Conjecture Genome Gazing 281, which proposes that the common human SRL reference allele at rs58255304 reduces and shortens the long form of sarcalumenin [1]. The project separates allele-specific RNA processing, production of distinct sarcalumenin proteoforms, and functional effects on SERCA2a-dependent calcium handling under chronic tachycardic stress.

A sequence-level audit reconstructed four products: a 932-aa full-length long proteoform after the one-base deletion, an 857-aa upstream-splice proteoform matching RefSeq NM_001435440.1, a 486-aa reference-allele NMD-annotated product, and the 473-aa canonical short isoform. This audit exposed a critical assay constraint: tryptic PRM offers diagnostic candidates for the 932- and 486-aa products, but no suitable unique tryptic junction peptide for the 857-aa product under the initial 7–35-aa window. The primary protein endpoint therefore requires two concordant diagnostic peptides and orthogonal intact-protein evidence; the 857-aa product requires direct junction-aware detection.

The primary comparison is between reciprocal isogenic hiPSC-derived cardiomyocytes carrying the frame-disrupting reference allele and the frame-restoring deletion allele. The minimum design uses two donor backgrounds, three independently edited clones per genotype and background, and two independent differentiations per clone. Background is a fixed factor with a genotype-by-background interaction; clones provide genetic replication and batches provide experimental replication within clones. Power is planned using hierarchical simulations and blinded variance estimates rather than treating every batch as an independent genetic replicate.

The work tests a molecular mechanism and its functional extension. Relevance to cardiac aging and resilience is an interpretation and future research direction, not evidence of a geroprotective intervention. Public-data analyses are labeled computational reproducibility when they reuse datasets underlying the conjecture. All outcomes, including null and inconclusive findings, will be released.

**Keywords:** SRL; sarcalumenin; rs58255304; SERCA2a; cardiac resilience; alternative splicing; proteoforms; hiPSC-CM; prime editing; AI-generated hypotheses; preregistration

## 1. Significance and background

### 1.1 The conjecture

Claude Conjecture 281 concerns a one-base difference in a guanine run within an exon unique to the long form of SRL. The conjecture proposes that the reference state reduces long-form RNA, favors an upstream splice site that bypasses the frameshift, and leaves carriers with less full-length long-form sarcalumenin and predominantly a shortened proteoform [1].

Anthropic reports allele-specific RNA evidence, population-genetic data, long-read transcript evidence, plasma-peptide associations, and a small association with QRS duration [1]. These observations motivate an experiment but do not establish that rs58255304 itself is causal. Multiple linked variants could account for the human associations, and larger affinity-assay studies have reported opposite directions for some plasma-sarcalumenin associations [1].

### 1.2 Sarcalumenin and cardiac resilience

Sarcalumenin is a luminal sarcoplasmic-reticulum calcium-binding protein expressed in striated muscle. Long and short products arise through alternative RNA processing, and loss of sarcalumenin impairs calcium-store function in mouse muscle [2,3]. Sarcalumenin interacts with SERCA2a and can prolong SERCA2a protein stability. Sarcalumenin-deficient mice show exaggerated cardiac dysfunction after pressure overload and maladaptive responses to endurance training [4,5].

In senescent mice, sarcalumenin loss is associated with greater SERCA2 downregulation, cardiac stress, impaired exercise tolerance, and progressive dysfunction [6]. Human myocardial SERCA2a has been reported to decline with age, and altered calcium homeostasis is a recognized feature of cardiac aging [7,8]. These findings justify a geroscience hypothesis about cardiac reserve. They do not show that the human SRL variant changes lifespan or that sarcalumenin is a validated geroprotective target.

### 1.3 Why a causal human experiment is needed

The SRL locus has been implicated in electrocardiographic traits in large human genetic studies, but association and colocalization cannot identify the causal molecular event by themselves [9]. A discriminating experiment must edit the focal variant while holding genetic background constant, measure predicted proteoforms directly, and test function under a demand capable of revealing a latent deficit.

## 2. Sequence-level annotation and proteoform audit

The audit locks `NC_000016.10:g.4206759del` and `ENST00000572111.1:c.1411del` for the one-base DEL. Ensembl maps rs58255304 to a plus-strand C-run on GRCh38 chromosome 16; SRL is on the minus strand. Genomic, cDNA, CDS, and protein coordinates must therefore be declared separately in every assay file.

Direct translation of `ENST00000572111.1` produces the annotated 486-aa product. Deleting the cDNA base corresponding to `c.1411del` restores frame and produces 932 aa. Removing cDNA positions 1221–1446 produces the upstream-splice transcript and an 857-aa product exactly matching `NM_001435440.1` / `NP_001422369.1`. The short-form `ENST00000399609.7` translation is 473 aa [18–20].

The reconstructed 932-aa product differs from reviewed UniProt `Q86TD4-1` at residues 294 and 296, although the diagnostic C-terminal region is unchanged. Donor-specific haplotypes must therefore be sequenced and used in standards and rescue constructs rather than assuming a universal reference sequence.

The 932- and 857-aa products share a 404-aa prefix and a 453-aa suffix. The 932-aa product contains a 75-aa segment absent from the 857-aa product. Two tryptic peptides, `AEEPEEGHQGR` and `ESPIIVAQEETEDANEEAPLR`, are diagnostic candidates for the 932-aa product. `AEEPEEGHQGEGESHHCCPGR` is a candidate for the 486-aa frameshift product. No suitable unique tryptic 857-aa junction peptide was identified under the initial window. AspN candidate `DPQEAEEPQEGGAPQEGGEPQEEETE` spans the 857-aa junction but is long and acidic, creating substantial analytical risk.

These are sequence-derived candidates, not validated assays. The full audit and executable derivation are provided in `analysis/sequence_audit.md` and `analysis/derive_srl_products.py`.

## 3. Knowledge gap and contribution

Scoping searches conducted on 18 December 2026 identified relevant work on sarcalumenin biology, cardiac proteoforms, and electrocardiographic genetics, but no published direct isogenic test of rs58255304. This is not proof of novelty. Before experimental unblinding, the review will be expanded across PubMed, Europe PMC, Google Scholar, bioRxiv, medRxiv, and citation chains using variant synonyms and transcript identifiers.

Alternative splicing can generate distinct cardiac proteoforms, making isoform-resolved measurement essential [10]. The planned work addresses causality of the focal allele, direct detection of long-form products, separation of RNA and protein effects, and discrimination between constitutive and demand-dependent functional consequences.

The methodological contribution is deliberately narrow: determine whether one AI-generated biological conjecture survives independent implementation, direct molecular measurement, causal perturbation, and prospective decision rules. The project is not simultaneously a geroprotector-discovery study, a universal AI-laboratory benchmark, and a demonstration of human cardiac aging.

## 4. Hypotheses and outcomes

- **H1 — RNA processing:** INS/INS cells show less full-exon long-form SRL RNA and greater upstream splice-site use than DEL/DEL cells.
- **H2 — Proteoforms:** INS/INS cells show less orthogonally confirmed 932-aa sarcalumenin and a higher directly detected 857-aa fraction.
- **H3 — Mechanism under chronic demand:** Chronic tachycardic stress reveals reduced SERCA2a stability and impaired SERCA-dependent calcium reuptake in INS/INS cells; differences may be smaller or absent basally.
- **H4 — Specificity:** Full-length rescue exceeds shortened-proteoform rescue after matched abundance, localization, SR targeting, and stability are demonstrated.

| Level | Endpoint | Interpretation |
|---|---|---|
| Primary | Orthogonally confirmed 932-aa long SRL abundance normalized to total SRL in INS/INS versus DEL/DEL under basal conditions | Direct test of reduced intact full-length long-form protein |
| Key secondary | Directly detected 857-aa fraction; explicit 486-aa product search | Tests shortened-proteoform production and the alternative frameshift product |
| Key secondary | Full-exon and upstream-splice SRL RNA | Distinguishes splicing, abundance, and decay |
| Mechanistic | SERCA2a abundance and half-life; SERCA-dependent decay; SR calcium | Tests distinct biochemical and physiological mechanisms |
| Mechanistic | Genotype-by-chronic-stress interaction | Tests latent loss of reserve under tachycardic demand |
| Specificity | Full-length versus shortened rescue after localization and stability validation | Separates proteoform effects from editing, expression, and mislocalization |

## 5. Study design

### 5.1 Experimental model and line selection

Two donor hiPSC backgrounds will be selected, one homozygous INS and one homozygous DEL. Eligibility requires a verified rs58255304 genotype, local SRL haplotype sequence, normal quality control, reproducible cardiomyocyte differentiation, and acceptance of public protocol and null-result reporting. No specific donor line is claimed before a host laboratory verifies availability and quality.

Reciprocal editing will generate DEL/DEL cells in the INS background and INS/INS cells in the DEL background. Prime editing is the preferred strategy for the one-base homopolymer edit, subject to host-laboratory validation. An alternative precision method requires the same on-target structural standards and a dated protocol note.

### 5.2 Genetic and experimental replication

The minimum design uses **three independently edited clones per genotype per background** and **two independent differentiations per clone**, yielding 12 batches per genotype. Independently edited clones are the genetic replication units. Differentiation batches are experimental repeats within clones, not additional independent genetic replicates.

A blinded variance review may increase the design to four clones per genotype and background and three differentiations per clone, with a registered maximum of 24 batches per genotype. Expansion is guided by variance only, never by observed genotype effects. If the required precision cannot be achieved within this cap, the study is reported as underpowered or inconclusive rather than selectively expanding favorable groups.

### 5.3 Chronic tachycardic stress

The proposed 3 Hz, 72-hour exposure is a model of **chronic electrical pacing or tachycardic stress**, not physical exercise. Before genotype unblinding, the laboratory will fix pulse duration, voltage or current, waveform, capture-efficiency criteria, and continuous-capture verification. Viability, apoptosis, and general cellular-stress markers will distinguish specific SERCA-related effects from nonspecific injury.

Successful 3 Hz exposure requires sustained capture within the registered threshold and acceptable nonspecific injury in both genotypes. If these conditions fail, the frequency may be calibrated downward before unblinding. Failure to establish a valid stress model makes H3 inconclusive rather than negative. Functional recordings will use a common acute measurement rate after chronic exposure.

### 5.4 Decision gates

1. **Sequence gate:** donor haplotypes, transcript models, protein products, junctions, and assay sequences are locked.
2. **Editing gate:** genotype, on-target sequence, structural integrity, karyotype, pluripotency, differentiation purity, and mycoplasma status pass.
3. **Analytical gate:** diagnostic peptides, heavy standards, junction assays, and intact-protein methods meet prespecified analytical criteria.
4. **Stress gate:** capture, viability, apoptosis, and general-stress criteria are satisfied without genotype labels.

## 6. Experimental methods

### 6.1 Editing and structural quality control

Donor lines will undergo amplicon sequencing across rs58255304 and linked local variants. Editing of a repeated G/C sequence requires explicit allele-resolution criteria. On-target assessment will include long-range PCR, local amplicon sequencing, copy-number assessment, and a method capable of detecting large deletions, allele loss, and rearrangements. Ambiguous clones will be excluded before differentiation. Predicted off-target sites will be selected before editing and assayed consistently across clones.

Parental, mock-edited, and edited controls will be cultured and differentiated together. A result driven by one clone or one editing direction will be treated as a clonal or technical warning, not robust causal evidence.

### 6.2 RNA processing and NMD

Sequence-locked junction-specific digital PCR will quantify full-exon long-form transcripts, upstream-splice transcripts, total SRL, and short-form transcripts. Assays will use allele-matched synthetic templates, no-template controls, no-reverse-transcriptase controls, and specificity verification against the four expected products. Long-read sequencing will resolve full-length structure in a prespecified subset.

The NMD substudy is mechanistic and is not required for the primary endpoint. Translation inhibition alone will not be interpreted as specific NMD inhibition because it affects many cellular processes. An orthogonal perturbation, such as UPF1 or SMG1 suppression with appropriate controls, will be used where validated. Allele-specific RNA expression, splice-site usage, total RNA abundance, and transcript stability will be reported separately.

### 6.3 Proteoform measurement

The primary protein result requires two concordant 932-aa diagnostic peptides and orthogonal evidence of intact-protein integrity. Immunopurification followed by intact, top-down, middle-down, or equivalently validated size/sequence analysis will support intactness. A single retained-region peptide or shared C-terminal peptide is not sufficient.

The 857-aa product must be detected directly through a junction-aware assay. AspN-PRM is a candidate, not a validated solution. Estimating 857 aa as total SRL minus other products is not confirmatory. The 486-aa frameshift product will be sought explicitly with its diagnostic C-terminal peptide.

Heavy-standard response, retention time, fragmentation, linearity, lower limit of quantification, carryover, digestion recovery, and matrix effects will be established before unblinding. Search libraries will include donor-haplotype sequences, all reconstructed products, and common contaminants. If intact-protein or junction-specific validation fails, the corresponding protein endpoint is not evaluable. RNA will not be substituted silently.

### 6.4 SERCA2a and calcium handling

SERCA2a abundance and half-life are separate outcomes. Abundance will be measured by quantitative immunoblot or targeted proteomics with total-protein normalization. Stability will be estimated from a time-resolved translation-shutoff experiment with viability and global-protein controls. Phospholamban, RyR2, calsequestrin, and NCX1 are secondary markers of broad remodeling, not independent confirmations of H1 or H2.

Calcium-transient amplitude, time to peak, decay time constant, and diastolic calcium will be recorded under constant temperature and common acute pacing. Caffeine-evoked release will estimate SR calcium content. SERCA-dependent reuptake will be dissected with established pharmacological controls. Analysis will use batch-level summaries, with cell-level distributions retained. Exclusion is restricted to technical failures such as focus loss, saturation, pacing-capture failure, or motion artifacts under blinded identical thresholds.

### 6.6 Rescue validation

Rescue constructs will use donor-matched 932- and 857-aa sequences. Expression will be matched and kept within a prespecified multiple of endogenous long-form abundance. Before functional interpretation, the laboratory must verify subcellular localization, SR targeting, protein stability, and vector-related effects. Equal RNA or total protein expression alone is insufficient.

The key contrast is full-length versus shortened construct at matched abundance and validated localization. Rescue by both constructs would favor an abundance mechanism; superior full-length rescue would support a proteoform-specific mechanism. Lack of rescue despite verified localization and stability is a valid negative result. Failure to validate localization or stability makes rescue inconclusive.

## 7. Bias control

Allocation across plates will be randomized. Sample labels will conceal genotype during acquisition and primary analysis. Independent clones and reciprocal backgrounds provide genetic robustness; batches provide experimental replication. Exclusions and failed differentiations will be reported by coded group. Protocol amendments will be dated and public. Post-unblinding outcomes are exploratory.

## 8. Statistical analysis plan

### 8.1 Primary model

The primary outcome is analyzed on the log scale. The fixed-effects structure is:

`Y = intercept + genotype + background + genotype × background + random clone + random batch + error`.

Background is fixed because two backgrounds are insufficient to estimate a population-level random background variance reliably. Clone is nested within background and genotype. Batch is nested within clone unless a shared experimental batch is explicitly documented, in which case the actual crossed structure is modeled. The primary estimand is the average genotype effect across the two backgrounds. Background-specific effects and the interaction are always reported.

If the mixed model is not identifiable, the fallback is a conservative clone-level summary model with fixed genotype, background, and interaction. No model simplification may remove the interaction solely because it is non-significant.

### 8.2 Power and minimum effect

The minimum clear molecular effect is a 20% reduction on the ratio scale, subject to validation against assay precision and biological rationale. The registered decision uses confidence intervals: non-significance alone is not refutation.

The supplied simulation uses conservative clone-level summaries under a two-background factorial model. Under a planning effect of `abs(log(0.8))`, clone SD 0.10, and batch SD 0.10, two clones per cell with two batches yield about 50% power, whereas three clones with two batches yield about 80%. These values are scenarios, not empirical claims. Blinded technical-pilot estimates will define the final power report and may trigger the registered expansion to four clones or show that the planned study lacks sensitivity.

### 8.3 Multiplicity and sensitivity

The primary endpoint is singular. The molecular secondary family comprises direct 857-aa detection, 486-aa detection, and registered RNA outcomes. The mechanistic family comprises SERCA2a abundance, half-life, calcium decay, SR calcium, and the genotype-by-stress interaction. The rescue family comprises the registered molecular and functional rescue contrasts. Holm's procedure is applied within each family.

Missing observations are not imputed in the primary analysis. Mandatory sensitivity analyses include background-specific effects, leave-one-clone-out analysis, editing direction, alternative normalization, and robust estimation. Sign reversal across backgrounds is evidence of heterogeneity and cannot be averaged away.

## 9. Interpretation rules

| Finding | Required evidence | Conclusion |
|---|---|---|
| Molecular support | Concordant intact 932-aa reduction, direct 857-aa shift, and consistent RNA evidence across backgrounds | Molecular conjecture supported in the tested model |
| Molecular refutation | The 95% interval excludes a reduction of at least 20% and the 857-aa prediction is absent with adequate assay sensitivity | Conjecture not supported under tested conditions |
| Inconclusive | Assay validity fails or the interval includes both no effect and at least a 20% reduction | No confirmatory claim |
| Functional support | Genotype-by-stress interaction plus concordant SERCA2a, calcium, and valid isoform-specific rescue | Supports the proposed stress mechanism in the model |
| Molecular but not functional support | H1/H2 supported and H3/H4 rejected with adequate precision | Separate molecular and physiological conclusions |
| Heterogeneity | Material differences by background, clone, or editing direction | Context dependence or unresolved causality |

The work does not use *proof*, *validated geroprotector*, or *established longevity intervention*. Molecular, functional, and geroscience claims remain separate.

## 10. Limitations

HiPSC-CMs do not reproduce the adult or aged human heart. Chronic tachycardic pacing is not exercise or aging. A small common-variant effect may require human tissue or population studies. Single-base editing does not recreate every regulatory feature of a human haplotype, although it tests the focal allele directly. Proteoform assays may fail despite correct sequence derivation. Exogenous rescue remains vulnerable to mislocalization and altered stability even after controls.

The study does not test lifespan, healthspan, clinical outcomes, or therapeutic efficacy. Positive molecular and functional results would motivate human-tissue, aged-animal, or genotype-stratified physiological studies rather than establish clinical benefit.

## 11. Computational reproducibility and open science

Public-data analyses using datasets underlying the conjecture are computational reproducibility, not independent biological replication. External molecular replication requires unused samples and prospective outcome definitions. If no such dataset exists, independent evidence comes from the new experiment alone.

Every dataset record includes accession, download date, version, checksum where available, inclusion criteria, preprocessing, and exclusions. Key analyses will be independently implemented rather than merely replaying an existing pipeline. Alternative explanations include linked variants, mapping bias, annotation sensitivity, allele assignment, NMD, tissue composition, and batch effects.

The protocol, sequence manifests, power code, analysis workflows, deviations, and nonidentifying raw-to-summary data will be released. Controlled-access data will be cited without redistribution. Positive, negative, and inconclusive results receive equal reporting.

## 12. Timeline, budget, and submission readiness

The full critical path is revised to **nine months**. Months 0–2 cover sequence lock, host-specific editing design, assay development, and power pilots. Months 2–5 cover editing, structural QC, and analytical validation. Months 4–7 cover molecular and functional experiments and rescue. Months 7–9 cover locked analysis and the full report. If funded, a public technical or preliminary-progress package is targeted by month six, consistent with the program's open-progress expectation [16].

The initial $120,000 envelope remains a planning constraint, not a validated quotation. Before submission, the host laboratory must provide rates for personnel, editing, proteomics, intact-protein analysis, long-read sequencing, imaging, and repeat batches. If intact-protein validation or additional clones cannot be supported, the scope must be reduced transparently rather than weakening the endpoint silently.

Submission requires an eligible academic or nonprofit PI and institution, an actual executable laboratory plan, empirical assay validation, calibrated pacing, final simulation-based power analysis, and institutional approval. No host capability or track record is asserted in this protocol.

## 13. Geroscience implications

If molecular and functional hypotheses are supported, the work would identify a common human genetic context in which sarcalumenin-dependent SERCA2a maintenance differs. This would motivate genotype-aware studies of cardiac reserve and aging [17]. It would not establish that modifying SRL is safe or beneficial across tissues.

A molecularly supported but functionally negative result would limit overinterpretation of the genetic association. A molecular refutation would redirect attention toward linked variants, annotation artifacts, or context-specific processing. Each outcome contributes a sequence-locked molecular resource and a direct causal test of an AI-generated conjecture.

## References

1. Anthropic. *A common human frameshift may reduce and shorten the long form of the muscle protein sarcalumenin.* Claude Conjectures, Genome Gazing 281. https://conjectures.claude.com/genome-gazing/281
2. Yoshida M, et al. Impaired Ca2+ store functions in skeletal and cardiac muscle cells from sarcalumenin-deficient mice. *JBC.* 2005;280:3500–3506. https://doi.org/10.1074/jbc.M406618200
3. Conte E, et al. Sarcoplasmic reticulum Ca2+ buffer proteins: sarcalumenin in skeletal muscle health and disease. *Cells.* 2023;12:715. https://doi.org/10.3390/cells12050715
4. Shimura M, et al. Sarcalumenin alleviates stress-induced cardiac dysfunction by improving Ca2+ handling of the sarcoplasmic reticulum. *Cardiovascular Research.* 2008;77:362–370. https://doi.org/10.1093/cvr/cvm019
5. Jiao Q, et al. Sarcalumenin is essential for maintaining cardiac function during endurance exercise training. *AJP-Heart.* 2009;297:H576–H582. https://doi.org/10.1152/ajpheart.00946.2008
6. Jiao Q, et al. Sarcalumenin plays a critical role in age-related cardiac dysfunction due to decreases in SERCA2a expression and activity. *Cell Calcium.* 2012;51:31–39. https://doi.org/10.1016/j.ceca.2011.10.003
7. Cain BS, et al. Human SERCA2a levels correlate inversely with age in senescent human myocardium. *JACC.* 1998;32:458–467. https://doi.org/10.1016/S0735-1097(98)00233-2
8. Hamilton S, Terentyev D. Altered intracellular calcium homeostasis and arrhythmogenesis in the aged heart. *IJMS.* 2019;20:2386. https://doi.org/10.3390/ijms20102386
9. Young WJ, et al. Genetic analyses of the electrocardiographic QT interval and its components identify additional loci and pathways. *Nature Communications.* 2022;13:5144. https://doi.org/10.1038/s41467-022-32821-z
10. Pandi B, et al. Tissue usage preference and intrinsically disordered region remodeling of alternative splicing derived proteoforms in the heart. *Journal of Proteome Research.* 2024;23:3161–3173. https://doi.org/10.1021/acs.jproteome.3c00789
11. Ernst P, et al. Cardiac calcium regulation in human induced pluripotent stem cell cardiomyocytes. *Frontiers in Cell and Developmental Biology.* 2022;10:986107. https://doi.org/10.3389/fcell.2022.986107
12. GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. *Science.* 2020;369:1318–1330. https://doi.org/10.1126/science.aaz1776
13. Karczewski KJ, et al. The mutational constraint spectrum quantified from variation in 141,456 humans. *Nature.* 2020;581:434–443. https://doi.org/10.1038/s41586-020-2308-7
14. van der Wilt CN, et al. Setting the stage for cardiomyopathy gene editing trials. *European Heart Journal Open.* 2026;6:oeaf161. https://doi.org/10.1093/ehjopen/oeaf161
15. Anthropic. *About Claude Conjectures.* https://conjectures.claude.com/about
16. Anthropic. *Claude Conjectures Grants FAQ.* https://conjectures.claude.com/grants-faq
17. Xu H, Van Remmen H. The SERCA pump: a potential target for intervention in aging and skeletal muscle pathologies. *Skeletal Muscle.* 2021;11:25. https://doi.org/10.1186/s13395-021-00280-7
18. Ensembl. `ENST00000572111`, `ENST00000399609`, and Variant Recoder record for rs58255304. https://rest.ensembl.org/variant_recoder/human/rs58255304
19. NCBI RefSeq. `NM_001435440.1`, sarcalumenin transcript variant 4. https://www.ncbi.nlm.nih.gov/nuccore/NM_001435440.1
20. UniProt. `Q86TD4`, sarcalumenin, including reviewed isoforms. https://www.uniprot.org/uniprotkb/Q86TD4/entry
