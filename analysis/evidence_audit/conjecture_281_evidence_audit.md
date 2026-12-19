# Systematic evidence audit — Claude Conjecture Genome Gazing 281

**Audit date:** 18 December 2026  
**Canonical object:** [A common human frameshift may reduce and shorten the long form of the muscle protein sarcalumenin](https://conjectures.claude.com/genome-gazing/281)  
**Citation metadata, as published:** author *Claude*; publication *Claude Conjectures*; publisher Anthropic; publication date **17 December 2026**. The catalog display ordinal is Conjecture XVIII, which is not used as an identifier here.  
**Scope:** reference sequence, population genetics, human RNA, proteomics, QRS genetics, SRL–SERCA2a biology, and splicing mechanism relevant to Thale.

> This audit does not modify PREREG v1.2, H1–H4, endpoints, or decision rules. Reanalysis of a dataset used by the conjecture is **computational reproducibility**, not independent biological replication. The conjecture page is a non-peer-reviewed scientific source containing new analyses and literature-derived evidence; those two layers are audited separately.

The persistent study identifier is **Genome Gazing 281**, matching the canonical URL and repository identifier. Display or catalog ordinals are not used as persistent study identifiers.

## Executive assessment

The conjecture is scientifically credible as a **human-genetic and molecular hypothesis**, but its evidentiary layers are uneven:

1. **Strongly reproduced here:** the gnomAD genotype counts, the published plasma mass-spectrometry associations, the QRS catalog record, and the Open Targets 26.09 colocalization values.
2. **Previously reproduced offline in Thale:** the 932-, 857-, 486-, and 473-aa reference-relative products and the exact one-base deletion representation.
3. **Biologically supported but not proteoform-specific:** sarcalumenin knockout and aging studies support an SRL–SERCA2a stress/aging axis, but they do not show that the 932-aa and 857-aa human proteoforms differ in function.
4. **Not independently recomputed here:** the 0.39 allele-specific exon ratio, the allele-assigned splice-read counts, the 6%/16% and 13%/32% in-frame RNA percentages, and the long-read 695/759 result. The public projects are identifiable, but the exact 140-sample manifest, donor deduplication, allele-assignment code, and long-read source manifest are not supplied on the conjecture page.
5. **Causality remains unresolved:** the QRS/left-ventricle exon colocalization has H4 = 0.9963335, but rs58255304 itself has posterior probability 0.2400639 and CLPP = 0.2037822. High H4 is not variant-level causal identification.
6. **QRS denominators and scale resolved in the primary supplement:** Young et al. Supplementary Data 8 reports **142,414** as the rs58255304 multi-ancestry variant-specific N, **172,518** as its European variant-specific N, and separate raw-ms and inverse-normalized effects. The GWAS Catalog's **212,199** is the study-wide European maximum, not a contradictory variant-specific denominator.

The experimental contribution of Thale therefore remains well defined: reciprocal editing can test causality at the frameshift while directly measuring RNA amount, splice-route choice, proteoform abundance, SERCA2a stability, and calcium handling as distinct outcomes.

## Evidence-status definitions

- **Recomputed from primary public data:** independently recalculated from the same public source used by the conjecture; this is not biological replication.
- **Verified in primary supplement/publication:** the exact source record supports the claim.
- **Directionally supported by a public summary:** a related QTL or association is verified, but it is not the same estimand.
- **Arithmetic/internal check only:** reported numbers are internally consistent, but underlying observations were not rederived.
- **Not independently reproduced:** required raw data, sample manifest, code, or source record was insufficient for rederivation.
- **Context only:** literature supports a mechanism in another system or genotype, not the specific human proteoform claim.

The row-level audit is in [`claim_evidence_matrix.csv`](claim_evidence_matrix.csv).

## 1. Reference sequence and predicted proteoforms

The Thale offline sequence audit previously verified the VCF allele `chr16:4206754 TC>T`, HGVS `NC_000016.10:g.4206759del`, the annotated CDS start, and four sequence-locked products:

| Product | Length | Interpretation |
|---|---:|---|
| DEL full-exon long form | 932 aa | Reading frame restored by the one-base deletion |
| Upstream-splice long form | 857 aa | Exact match to `NP_001422369.1`; bypasses the frameshift |
| INS/reference full-exon translation | 486 aa | Premature-stop/NMD-frame product; actual expression unknown |
| Canonical short form | 473 aa | Distinct short SRL isoform |

These are reference-relative molecular reconstructions, not measurements of protein abundance. The conjecture’s statement that 695 of 759 reference-assigned adult long reads encode an approximately 857-aa product is arithmetically 91.57%, consistent with the displayed 92%, but the reads and sample manifest were not reanalyzed here. The claimed 125/126 nonhuman-primate concordance also remains unrederived because the accession-level sequence set is not listed.

**Nomenclature rule:** use **INS/reference** for the allele carrying the extra guanine and **DEL** for the one-base deletion. Do not use “WT” and “mutant” without defining reference, ancestral, and donor-haplotype states.

## 2. Population genetics — recomputed from gnomAD v4.1.1

`verify_gnomad.py` queries the public gnomAD v4.1.1 chromosome-16 genomes and exomes VCFs and recovers genotype counts from `AN`, `AC`, and deletion-homozygote counts. All principal counts reported by the conjecture were reproduced exactly before rounding.

| Dataset/group | Genotyped N | INS/INS observed | INS/INS % | Conjecture |
|---|---:|---:|---:|---:|
| Genomes, all | 75,984 | 17,298 | 22.7653% | 22.8% |
| African | 20,727 | 1,282 | 6.1852% | 6.2% |
| Non-Finnish European | 33,957 | 8,989 | 26.4717% | 26.5% |
| South Asian | 2,410 | 950 | 39.4191% | 39.4% |
| East Asian | 2,581 | 1,349 | 52.2666% | 52.3% |
| Exomes, all | 152,292 | 46,065 | 30.2478% | 30.2% |

The genome deletion-allele frequency is 0.5447726, so the reference/insertion frequency is 0.4552274, consistent with the stated approximately 45%. These percentages describe the genotyped datasets and their ancestry composition, **not worldwide prevalence**.

For `rs201805957`, the public VCFs report 7 alternative-allele homozygotes in genomes and 56 in exomes, totaling **63**, exactly as stated in the conjecture’s limitation. This observation weakens any expectation of a severe, fully penetrant phenotype in INS/INS individuals, but it does not exclude subtle or stress-dependent effects.

A nominal chi-square Hardy–Weinberg check gives p = 0.0446 in the South Asian genome group and non-significant values in the other displayed ancestry groups. This is not strong evidence of genotyping failure after considering four groups, and the blanket phrase “matched Hardy–Weinberg expectation in each group” is too strong without the exact test and multiplicity convention. The pooled multi-ancestry genome set is strongly non-HWE, as expected when allele frequencies differ across ancestry groups; that pooled test is not a valid quality-control conclusion.

## 3. Human RNA evidence

### 3.1 Conjecture-specific analyses not yet recomputed

| Reported result | Audit outcome | Main limitation |
|---|---|---|
| REF/DEL long-exon read ratio 0.39, 95% interval 0.35–0.44, 58 heterozygotes | Not independently recomputed | Exact 58-donor subset and per-read counts are not supplied |
| Control-exon allelic ratios 1.04–1.08 | Not independently recomputed | Control variant list and mapping-bias controls are required |
| Full-exon reads: 45 INS versus 3,649 DEL | Not independently recomputed | Different allele assignability and NMD/mapping effects must be modeled |
| Upstream-route reads: 665 INS versus 143 DEL | Not independently recomputed | Only 31% of upstream reads versus 79% of full-exon reads were allele-assignable |
| In-frame long-form RNA: 6% versus 16% in skeletal muscle; 13% versus 32% in ventricle | Not independently recomputed | Homozygote sample counts and uncertainty are not displayed |
| Adult long reads: 695/759 shortened products | Arithmetic check only | Long-read run/sample manifest and classification code are absent |

The page itself states that the 10% heterozygote cutoff and upstream-splice analysis were exploratory. These results are therefore hypothesis-generating, not preregistered effect estimates. The alternative 4–5% calling threshold yielded 61 heterozygotes and should be reported alongside the primary 58-donor result when the analysis is reproduced.

The four named short-read projects currently contain **190 runs and 184 unique BioSamples**, totaling **806,618 MB** and **2.610 trillion bases** before the conjecture’s tissue/donor filtering. `inventory_sra.py` and the committed RunInfo summary document this scale. They do not validate the selected 140 samples. A reproducible rerun needs a frozen `run_id → BioSample → donor → tissue → genotype → inclusion/exclusion` table before outcome analysis.

### 3.2 Public QTL summaries verified in Open Targets 26.09

Two related public signals were verified:

- The GTEx v10 left-ventricle long-exon QTL has lead `rs58255304`, deletion-allele beta **+0.432024**, p = **1.989 × 10⁻⁵²**. Because the conjecture assigns lower long-exon RNA to INS/reference, the direction is compatible with its model. This is an exon-level association, not direct proof of the upstream junction.
- The FUSION skeletal-muscle Leafcutter cluster `16:4204634:4206953:clu_2522_-` has lead `rs9924822`, alternate-C beta **−0.798262**, p = **7.544 × 10⁻²⁸**, n = 288. This is directionally compatible with greater upstream-route use on the linked reference background, but it is not a heart-specific estimate and is not led by rs58255304.

The FUSION endpoint uses 4206953 while the locked Thale junction is written `chr16:4204634-4206952:-`. These are alternative intron/exon-boundary conventions around the same donor boundary; every future table must declare whether coordinates denote the last exonic base or the first intronic base.

**Required technical controls for a full rerun:** WASP or an equivalent allele-mapping-bias correction; DNA-based genotypes where available; linked-marker phasing; coverage and assignability reported separately by junction; donor-level mixed models rather than pooled-read pseudoreplication; and negative-control exons/variants prespecified before inspection.

## 4. Proteomics evidence

### 4.1 Plasma mass spectrometry — verified in the primary supplement

The exact SRL rows were extracted from Supplementary Table workbook `41588_2025_2413_MOESM10_ESM.xlsx` accompanying Suhre et al. (2025), PMID 41310232, DOI [10.1038/s41588-025-02413-w](https://doi.org/10.1038/s41588-025-02413-w).

| Readout | Variant/effect allele | N | Beta | P value |
|---|---|---:|---:|---:|
| SRL protein, Tarkin | rs9924822-T | 1,200 | −0.4502 | 9.526 × 10⁻³¹ |
| `ALYADTAPQDK` peptide, Tarkin | rs9924822-T | 1,187 | **−0.465252** | **1.894787 × 10⁻³²** |
| SRL protein, QMDiab | rs9924822-T | 303 | −0.4029 | 1.103 × 10⁻⁷ |

Thus the conjecture’s approximately **−0.47 SD** and **2 × 10⁻³²** are accurate roundings. However:

1. the tested variant is the linked missense marker **rs9924822**, not rs58255304;
2. `ALYADTAPQDK` lies upstream of the competing splice sites and does **not** distinguish 932-aa from 857-aa protein;
3. plasma abundance is not cardiac proteoform abundance, SR localization, or SERCA2a stability;
4. the conjecture itself reports larger affinity-assay studies with the opposite direction for partly linked alleles. Those records were not rederived here and must be compared by exact variant, phase, ancestry, assay, and protein reagent before describing them as a direct contradiction.

The tissue-peptide claims from 44 muscle samples/12 donors, 12 ventricles, and 75 atria remain unreproduced because the source accession and peptide-level tables are not identified on the page. No current evidence demonstrates the 857-aa junction or establishes a 932:857 protein ratio in human myocardium.

## 5. QRS association and colocalization

### 5.1 Direct GWAS Catalog verification

For `GCST90179162`, the GWAS Catalog reports **212,199 European-ancestry participants**, QRS duration, and an rs58255304 association of **+0.0267 units per deletion allele**, 95% interval **[0.019, 0.034]**, p = **2 × 10⁻¹²**. The primary Young et al. supplement now resolves both the scale and the denominators.

`verify_young_qrs.py` checks the exact rs58255304 rows in Supplementary Data 8 and Data 6 from workbook `41467_2022_32821_MOESM4_ESM.xlsx` (SHA-256 `367cfe9c1cd5624470ef659298c6cf07e628fa836bf53924842d8d7f0e516051`). Supplementary Data 8, row 139, reports effect allele **T (DEL)**, other allele **TC (INS/reference)**, EAF 0.4881, **β = +0.0267 SD**, SE 0.0038, p = **2.487 × 10⁻¹²**, and **β = +0.2097 ms** in the separate untransformed meta-analysis. Thus INS/reference corresponds to approximately **−0.2097 ms per allele**, verifying the conjecture’s direction and rounded millisecond value.

The publication analyzed both raw millisecond phenotypes and rank-based inverse-normal-transformed phenotypes. The SD and ms estimates are separate meta-analyses; one is not arithmetically converted from the other.

The sample sizes refer to different analysis levels:

| Quantity | N | Interpretation |
|---|---:|---|
| Multi-ancestry rs58255304 result, Data 8 | 142,414 | Correct denominator for the displayed multi-ancestry DEL effects |
| European rs58255304 result, Data 8 | 172,518 | Variant-specific European denominator; p = 8.795 × 10⁻¹¹ |
| European conditional table, Data 6 | 171,334 | Separate conditional-analysis table denominator; do not mix with Data 8 |
| Study-wide European maximum, main Table 1/GWAS Catalog | 212,199 | Maximum meta-analysis size, not the rs58255304-specific denominator |

The original 142,414-versus-212,199 discrepancy is therefore resolved as **variant-specific multi-ancestry N versus study-wide European maximum**, not silently averaged or treated as equivalent.

The 3 December 2026 [author correction](https://doi.org/10.1038/s41467-026-80240-1) changes “Morten Salling Olesen” to “Morten S. Olesen.” It does **not** alter the QRS results.

### 5.2 Fine-mapping and colocalization — verified in Open Targets 26.09

For the QRS credible set:

- rs58255304 is the lead variant;
- its posterior inclusion probability is **0.2400639**;
- the left-ventricle long-exon comparison has **H4 = 0.9963335**;
- the corresponding rs58255304 **CLPP = 0.2037822**;
- only two variants colocalize in that comparison.

**Interpretation:** H4 supports a shared signal between QRS and exon use. It does not show that rs58255304 is the causal variant. A lead-variant PIP of 0.240 and CLPP of 0.204 leave substantial probability on linked alternatives. Reporting H4 alone is therefore incomplete; PIP and CLPP are required for variant-level interpretation.

### 5.3 Independent re-verification, 19 December 2026

The committed Open Targets values were re-queried against the live public GraphQL endpoint one day after the original audit run, independently of `verify_opentargets.py`, to confirm that `raw/opentargets_2609_verification.json` records real API responses rather than transcribed or derived numbers. Every value reproduced at full stored precision:

| Quantity | Committed | Live re-query |
|---|---|---|
| rs58255304 PIP, QRS credible set | 0.24006392786424513 | 0.24006392786424513 |
| QRS / LV-exon H4 | 0.9963335329220955 | 0.9963335329220955 |
| QRS / LV-exon H3 | 0.0036664670779046177 | 0.0036664670779046177 |
| rs58255304 CLPP | 0.20378223219875422 | 0.20378223219875422 |
| QRS beta, standard error | 0.0267, 0.0037955876597465955 | 0.0267, 0.0037955876597465955 |
| Colocalising variants | 2 | 2 |

The colocalisation method is reported as `COLOC_PIP_ECAVIAR`. The Hardy–Weinberg tests of section 2 were also recomputed independently from the committed gnomAD genotype counts, returning p = 0.0446 for the South Asian genome group and p = 4.6 × 10⁻¹¹⁴ for the pooled multi-ancestry set, confirming both the nominal South Asian deviation and that the pooled test reflects ancestry structure rather than genotyping failure.

This establishes source fidelity only. It does not add biological evidence, and it does not change the interpretation above: a high H4 with a lead-variant PIP of 0.240 still leaves variant-level causality unresolved.

Heart-rate and multi-trait HCM associations in the same linked region are supportive locus context only. They are not evidence that editing rs58255304 will change heart rate, cardiomyopathy, or clinical outcomes.

## 6. SRL–SERCA2a and geroscience literature

| Source | Verified finding | What it does not establish |
|---|---|---|
| Yoshida et al. 2005, DOI [10.1074/jbc.M406618200](https://doi.org/10.1074/jbc.M406618200) | SRL-deficient mice show impaired SR calcium uptake and cardiomyocyte calcium transients | Human rs58255304 causality or a 932/857 difference |
| Shimura et al. 2008 (online 2007), DOI [10.1093/cvr/cvm019](https://doi.org/10.1093/cvr/cvm019) | SRL interacts with SERCA2a, prolongs SERCA2a half-life in transfected HEK293T cells, and limits pressure-overload SERCA2a loss in mice | Native human-cardiomyocyte proteoform specificity |
| Jiao et al. 2009, DOI [10.1152/ajpheart.00946.2008](https://doi.org/10.1152/ajpheart.00946.2008) | After 12-week endurance training, SERCA2a protein fell 30% in SRL-knockout hearts and rose 59% in WT hearts | That chronic 3-Hz pacing reproduces exercise or that human INS/INS equals knockout |
| Jiao et al. 2012, DOI [10.1016/j.ceca.2011.10.003](https://doi.org/10.1016/j.ceca.2011.10.003) | Senescent SRL-knockout mice show greater SERCA2 loss, progressive dysfunction, and ER-stress markers | A human anti-aging intervention or geroprotector |

Jiao et al. 2012 is directly relevant to the geroscience rationale and should be included in Related Work. It strengthens the proposition that SRL may affect age-related cardiac reserve, while also making the central translational gap explicit: **whole-gene knockout/aging phenotypes cannot be equated with a common human proteoform shift.**

## 7. G-run and competing-donor mechanism

Wang et al. 2006, DOI [10.1016/j.molcel.2006.05.018](https://doi.org/10.1016/j.molcel.2006.05.018), verified that exonic splicing silencers placed between competing splice sites commonly inhibit the intron-proximal site. This provides a plausible mechanism by which a stronger silencer between two SRL 5′ splice sites could favor the upstream bypass route.

Rimoldi et al. 2013, DOI [10.1371/journal.pone.0059333](https://doi.org/10.1371/journal.pone.0059333), shows that G-runs in an FGG pseudoexon can act as either enhancers or silencers and that hnRNP F promoted inclusion in that system. It does not show that the SRL G-run binds hnRNP F/H or acts as a silencer.

The completed SpliceAI/Pangolin/MMSplice/AlphaGenome analysis is directionally compatible with the conjecture’s INS-versus-DEL splice-route model, but it is exploratory computation. Model agreement is not independent biological confirmation. The G-run mechanism requires minigene/native-locus perturbation, length-matched G-run edits, and direct binding or functional perturbation; it is not established by motif presence or predictor agreement.

## 8. Publication-safe conclusions

Supported wording:

- “The common DEL allele restores the reading frame of the 932-aa SRL product relative to the GRCh38 INS allele.”
- “Public human genetic, RNA, and plasma-proteomic associations are compatible with altered long-form SRL production and splice-route use.”
- “The locus shows strong QRS/exon-QTL colocalization, but variant-level causality remains unresolved.”
- “SRL-knockout models motivate a test of SERCA2a stability under sustained demand and aging, but do not establish human proteoform-specific effects.”

Unsupported wording:

- “rs58255304 has been proven to cause the RNA, protein, or QRS effect.”
- “The 857-aa protein has been directly quantified in human heart.”
- “The 0.39 RNA ratio and long-read percentages have been independently replicated.”
- “The plasma peptide proves selective loss of 932-aa protein.”
- “SRL is a validated geroprotector” or “chronic pacing is an aging model.”

## 9. Required validation ladder

1. **Computational reproducibility:** release the exact 140-sample and long-read manifests, frozen inclusion/exclusion rules, read-level allele assignments, donor-level model, mapping-bias controls, and all exploratory-versus-preset analyses. These items are itemized, prioritized, and bounded against the controlled-access limit in the [data and code request](data_request_conjecture_281.md).
2. **Causal RNA test:** reciprocal isogenic editing with direct full-exon and upstream-junction assays; local haplotypes sequenced; linked variants held constant.
3. **Protein identity:** independent 932-specific peptides plus intact/size-resolved evidence; direct 857-junction detection; explicit search for the 486-aa product.
4. **Mechanistic specificity:** matched-abundance, SR-localized 932 and 857 rescue; SERCA2a abundance and half-life measured separately.
5. **Stress physiology:** calibrated chronic pacing with capture, viability, apoptosis, synchrony, and nonspecific-stress controls; SERCA-dependent decay, SR calcium load, waves, and relaxation measured without conflating technical replicates with clones.
6. **Geroscience interpretation:** only after molecular and functional results, and explicitly as cardiac-resilience relevance rather than proof of geroprotection.

## Reproduction

```bash
python3 -m pip install -r analysis/evidence_audit/requirements-evidence.txt

# Direct public VCF recomputation; writes compact derived counts.
python3 analysis/evidence_audit/verify_gnomad.py \
  --output analysis/evidence_audit/raw/gnomad_verification.json

# Version-pinned Open Targets 26.09 queries and assertions.
python3 analysis/evidence_audit/verify_opentargets.py \
  --output-dir analysis/evidence_audit/raw

# Direct GWAS Catalog study and association records.
python3 analysis/evidence_audit/verify_gwas.py \
  --output-dir analysis/evidence_audit/raw

# Requires the 1.1-MB Young supplementary workbook, not committed.
python3 analysis/evidence_audit/verify_young_qrs.py \
  --xlsx 41467_2022_32821_MOESM4_ESM.xlsx \
  --output analysis/evidence_audit/raw/young_qrs_supplement_verification.json

# Public SRA RunInfo inventory; does not download RNA reads.
python3 analysis/evidence_audit/inventory_sra.py \
  --output-dir analysis/evidence_audit/raw

# Requires the 20.1-MB Suhre supplementary workbook, not committed.
python3 analysis/evidence_audit/extract_suhre_srl.py \
  --xlsx 41588_2025_2413_MOESM10_ESM.xlsx \
  --output analysis/evidence_audit/raw/suhre_srl_verification.json
```

Source versions, access URLs, and checksums are locked in [`source_manifest.json`](source_manifest.json). Dynamic source changes must trigger a new dated audit rather than silent replacement of committed evidence.
