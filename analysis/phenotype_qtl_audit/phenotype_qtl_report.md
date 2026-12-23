# SRL phenotype and QTL audit: rs58255304 and LD proxy rs9924822

Offline, deterministic rebuild: `/workspace/.venv-thale-srl/bin/python analysis/phenotype_qtl_audit/run_phenotype_qtl_audit.py`. All numbers below are read from primary snapshots in [`snapshots/`](snapshots/) (URL, UTC fetch time and SHA-256 per file in [`snapshot_manifest.csv`](snapshot_manifest.csv)). This audit is isolated from `analysis/public_evidence/`, `analysis/prehost_design/` and PREREG v1.2.

## 0. Allele orientation (used for every effect below)

| Variant | Allele | Coding meaning | Product route |
|---|---|---|---|
| rs58255304 (`16-4206754-TC-T`) | REF `TC` (+) = `CCCCC` | INS, 5-G coding | frameshift route, SRL-486 |
| rs58255304 | ALT `T` (+) = `CCCC` | DEL, 4-G coding | intact ORF, SRL-932 |
| rs9924822 (`16:4207285 T>C`) | REF `T` | co-inherited with **INS** | INS haplotype |
| rs9924822 | ALT `C` | co-inherited with **DEL** | DEL haplotype |

Sources report effects for the ALT allele of each variant, so rs58255304 effects are per DEL and rs9924822 effects are per C (= DEL haplotype). Where a source labels the effect allele explicitly (GWAS Catalog, Suhre), that label is used instead.

## 1. LD phase rs58255304 <-> rs9924822 (verified from phased haplotypes)

1000 Genomes phase 3 phased genotypes (GRCh37 chr16 VCF; only the two extracted records are committed in `snapshots/kgp3_phased_haplotypes_rs58255304_rs9924822.json`):

| Group | Haplotypes | INS + rs9924822-T | DEL + rs9924822-C | INS + rs9924822-C | DEL + rs9924822-T | Coupled fraction | r2 |
|---|---|---|---|---|---|---|---|
| ALL | 5008 | 2509 | 2490 | 5 | 4 | 0.9982 | 0.9928 |
| AFR | 1322 | 286 | 1031 | 3 | 2 | 0.9962 | 0.9780 |
| AMR | 694 | 430 | 264 | 0 | 0 | 1.0000 | 1.0000 |
| EAS | 1008 | 679 | 328 | 1 | 0 | 0.9990 | 0.9955 |
| EUR | 1006 | 508 | 495 | 1 | 2 | 0.9970 | 0.9881 |
| SAS | 978 | 606 | 372 | 0 | 0 | 1.0000 | 1.0000 |

**Phase: INS (5-G, SRL-486 route) travels with rs9924822-T; DEL (4-G, SRL-932) travels with rs9924822-C.** In 1000G ALL, 4999 of 5008 haplotypes carry the coupled configuration (99.82%); r2 = 0.9928. Ensembl REST pairwise LD gives D' = 1.0 in CEU, YRI, CHB and FIN. This agrees with the committed archaic-genome calls (all three high-coverage archaic hominins are DEL/DEL and rs9924822 C/C) and with the committed superpopulation r2 values (0.988-1.000). The prior repo reported r2/D' only, not phase; phase is added here, not changed.

Consequence for earlier statements: the Suhre plasma association reported per rs9924822-T is an **INS-haplotype** effect, and the FUSION upstream-junction sQTL beta of -0.798262 per rs9924822-C is a **DEL-haplotype** effect (DEL lower upstream-junction usage), consistent with the prior audit wording.

## 2. Reconciliation with prior repo evidence

| Locked prior claim | Prior value | This audit | Match |
|---|---|---|---|
| GTEx v10 LV long-exon QTL lead rs58255304, DEL beta +0.432024, p 1.989e-52 | [0.432024, 1.9889999628067016e-52] | [0.432024, 1.9889999628067016e-52] | yes |
| FUSION skeletal-muscle LeafCutter upstream junction lead rs9924822, ALT-C beta -0.798262 | -0.798262 | -0.798262 | yes |
| QRS GCST90179162 rs58255304 PIP 0.2400639; beta +0.0267 per DEL | [0.24006392786424513, 0.0267] | [0.24006392786424513, 0.0267] | yes |
| QRS / LV exon colocalization H4 0.9963335, CLPP 0.2037822 | [0.9963335329220955, 0.20378223219875422] | [0.9963335329220955, 0.20378223219875422] | yes |

No discrepancy with locked claims was found. Prior work already covered QRS, the LV long-exon QTL, the FUSION upstream-junction sQTL, the Suhre plasma pQTL and LD r2; this audit adds the broader credible-set, FinnGen, GTEx gene/junction/transcript, ClinVar, constraint and PRIDE layers.

## 3. Open Targets Platform 26.09 (GraphQL v4)

- `credibleSets(variantIds)`: 60 credible sets contain rs58255304 and 57 contain rs9924822 (63 unique). Full table: [`opentargets_credible_sets.csv`](opentargets_credible_sets.csv).
- Swapped-allele IDs `16_4206754_T_TC` and `16_4207285_C_T` return `variant: null`; the region filter `credibleSets(regions: ...)` returned 0 rows for every region-string format tried, so region overlap was assessed through variant membership instead.
- Target `ENSG00000185739`: `drugAndClinicalCandidates` count = 0; 89 credible sets are indexed under the target.
- `associatedDiseases` with `enableIndirect: true` returns 11,584 rows topped by ontology-propagated rare muscle/cardiac diseases; this is not variant-level evidence. With `enableIndirect: false` there are 193 direct associations; those with a GWAS credible-set score are: atrial fibrillation (0.495); Umbilical hernia (0.463); hypertrophic cardiomyopathy (0.427); urolithiasis (0.396); alcohol drinking (0.396); hypertensive disorder (0.352); response to xenobiotic stimulus (0.352); benign prostatic hyperplasia (0.303); mixed connective tissue disease (0.300); atrial flutter (0.094); Varicose veins (0.085); Ascher syndrome (0.065); prostate carcinoma (0.039). These are gene-level L2G-weighted scores, not rs58255304 effect estimates.

### 3.1 GWAS / pQTL credible sets containing rs58255304 or rs9924822

| Study | Trait | Type | Lead | rs58255304 beta per DEL | PIP | p | rs9924822 beta per C (DEL hap.) | PIP | p | Lead p | L2G top |
|---|---|---|---|---|---|---|---|---|---|---|---|
| GCST90860250 | Circulating ITGB6 levels | gwas | rs9924822 | NA | 0.179 | NA | -0.06363 | 0.494 | 5.00e-28 | 5.00e-28 | SRL:0.805 |
| GCST90476338 | heart rate (HR, mean, inv-normal transformed) | gwas | rs9930802 | -0.01206 | 0.041 | NA | -0.01195 | 0.023 | NA | 8.62e-22 | SRL:0.722 |
| UKB_PPP_EUR_ITGB6_P18564_OID20493_v1 | ITGB6:P18564:OID20493:v1 | pqtl | rs5815197 | +0.04088 | 0.064 | NA | +0.04104 | 0.080 | NA | 7.68e-15 | - |
| GCST90476334 | heart rate (HR, maximum, inv-normal transformed) | gwas | rs8046884 | -0.00885 | 0.010 | NA | NA | - | NA | 1.02e-13 | SRL:0.718; MGRN1:0.067 |
| GCST90179162 | QRS duration | gwas | rs58255304 | +0.02670 | 0.240 | 2.00e-12 | NA | 0.132 | NA | 2.00e-12 | SRL:0.786 |
| GCST90692895 | Pulse rate, automated reading (UKB data field 102) | gwas | rs889807 | NA | - | NA | -0.00937 | 0.017 | 1.33e-10 | 7.46e-12 | SRL:0.692 |
| GCST90691730 | Pulse rate, automated reading (UKB data field 102) | gwas | rs60533028 | -0.00911 | 0.014 | 4.91e-10 | -0.00934 | 0.032 | 1.98e-10 | 1.90e-11 | SRL:0.681 |
| GCST90435257 | Hypertrophic cardiomyopathy (MTAG) | gwas | rs28575249 | NA | 0.012 | NA | NA | - | NA | 7.98e-10 | SRL:0.703; MGRN1:0.077 |
| GCST90624412 | Atrial fibrillation | gwas | rs11640587 | NA | - | NA | -0.00379 | 0.052 | 4.96e-07 | 1.23e-07 | SRL:0.705 |

Interpretation:
- **QRS duration (GCST90179162)** is the only GWAS credible set led by rs58255304: beta +0.0267 per DEL, PIP 0.240, reproducing the locked audit (PIP 0.2400639, H4 0.9963335 with the LV exon QTL).
- **Heart rate (mean, max) and pulse rate**: credible sets contain rs58255304/rs9924822 but are led by other variants; beta per DEL is negative (about -0.009 to -0.012), PIP <= 0.041. Locus-level association, not variant attribution.
- **Atrial fibrillation (GCST90624412)**: lead rs11640587, lead p 1.2e-7 (not genome-wide significant); rs9924822-C beta -0.0038, p 5.0e-7, PIP 0.052. Suggestive only.
- **Hypertrophic cardiomyopathy MTAG (GCST90435257)**: lead rs28575249, p 8e-10; neither rs58255304 nor rs9924822 has a beta reported in the locus, PIP 0.012 for rs58255304.
- **Circulating ITGB6 levels (GCST90860250)** and **UKB-PPP ITGB6 pQTL**: led by rs9924822 (p 5e-28) and rs5815197 respectively. ITGB6 is a different protein; L2G assigns the GWAS signal to SRL (0.805). Plasma ITGB6 is not an SRL measurement.
- No credible set for heart failure, lipids, longevity/frailty or blood pressure contains either variant in Open Targets 26.09.

### 3.2 Molecular QTL credible sets (Open Targets) for transcript/exon/splicing phenotypes

Selected rows (effect per DEL allele or per rs9924822-C):

| Study | Biosample | Phenotype | Lead | rs58255304 beta per DEL | p | PIP | rs9924822 beta per C | p |
|---|---|---|---|---|---|---|---|---|
| gtex-v10_leafcutter_muscle_16_4204634_4206727_clu_1745_- | skeletal muscle tissue | 16:4204634:4206727:clu_1745_- | rs58255304 | +1.2041 | 1.60e-254 | 0.999 | NA | NA |
| gtex-v10_tx_muscle_enst00000572111 | skeletal muscle tissue | ENST00000572111 | rs58255304 | +1.0006 | 5.15e-222 | 0.989 | NA | NA |
| gtex-v10_exon_muscle_ensg00000185739_13_16_4206727_4208104 | skeletal muscle tissue | ENSG00000185739.13_16_4206727_4208104 | rs58255304 | +0.5980 | 1.34e-126 | 0.934 | +0.5963 | 1.70e-125 |
| gtex-v10_txrev_muscle_ensg00000185739_grp_2_contained_enst00000399609 | skeletal muscle tissue | ENSG00000185739.grp_2.contained.ENST00000399609 | rs9924822 | -1.0982 | 5.91e-218 | 0.053 | -1.0979 | 7.78e-218 |
| gtex-v10_tx_heart_atrial_appendage_enst00000399609 | right atrium auricular region | ENST00000399609 | rs58255304 | -0.7563 | 5.22e-89 | 0.710 | -0.7558 | 2.19e-88 |
| gtex-v10_exon_heart_atrial_appendage_ensg00000185739_13_16_4206727_4208104 | right atrium auricular region | ENSG00000185739.13_16_4206727_4208104 | rs58255304 | +0.5004 | 3.99e-86 | 0.647 | +0.5005 | 6.14e-86 |
| gtex-v10_tx_heart_left_ventricle_enst00000572111 | left ventricle myocardium | ENST00000572111 | rs58255304 | +0.5451 | 5.82e-69 | 0.943 | +0.5419 | 7.24e-68 |
| gtex-v10_txrev_heart_left_ventricle_ensg00000185739_grp_2_contained_enst00000572111 | left ventricle myocardium | ENSG00000185739.grp_2.contained.ENST00000572111 | rs58255304 | +0.8578 | 8.10e-74 | 0.796 | +0.8574 | 2.55e-73 |
| gtex-v10_exon_heart_left_ventricle_ensg00000185739_13_16_4206727_4208104 | left ventricle myocardium | ENSG00000185739.13_16_4206727_4208104 | rs58255304 | +0.4320 | 1.99e-52 | 0.663 | +0.4321 | 3.80e-52 |
| gtex-v10_leafcutter_heart_left_ventricle_16_4204634_4206727_clu_1628_- | left ventricle myocardium | 16:4204634:4206727:clu_1628_- | rs9924822 | +0.7861 | 7.85e-37 | 0.303 | +0.7902 | 3.82e-37 |
| fusion_leafcutter_muscle_naive_16_4204634_4206953_clu_2522_- | skeletal muscle tissue | 16:4204634:4206953:clu_2522_- | rs9924822 | -0.7944 | 1.32e-27 | 0.176 | -0.7983 | 7.54e-28 |
| gtex-v10_ge_heart_left_ventricle_ensg00000185739 | left ventricle myocardium | ENSG00000185739 | rs13334805 | NA | NA | - | +0.1222 | 4.41e-08 |

The transcript `ENST00000572111` is the long-exon transcript (NMD-annotated on the reference; DEL restores the 932-aa ORF) and `ENST00000399609` is the canonical short 473-aa transcript. DEL is associated with higher long-transcript and long-exon signal and lower short-transcript signal, consistent with the splice-route model; these are RNA-level associations.

## 4. GWAS Catalog

The legacy REST API `/gwas/rest/api/` returns HTTP 410 (retired); the replacement `/gwas/rest/api/v2/` was used. Associations: rs58255304 = 1, rs9924822 = 2, mapped gene SRL = 41 (includes neighbouring-gene mappings such as ADCY9).

| Query | Accession | Trait | p | Beta | Effect allele | Coding state |
|---|---|---|---|---|---|---|
| rs58255304 | GCST90179162 | QRS duration | 2.00e-12 | 0.0267 unit increase | rs58255304-T | DEL |
| rs9924822 | GCST90860250 | Circulating ITGB6 levels | 5.00e-28 | 0.0636344 unit decrease | rs9924822-? | rs9924822 effect allele not reported ('?') |
| rs9924822 | GCST90570758 | I3L4D6 protein level (protein group normalized intensity) | 6.00e-38 | 0.4351016 unit decrease | rs9924822-T | INS-haplotype (rs9924822-T) |

Mapped-gene SRL associations: 41; genome-wide significant (p < 5e-8) = 26; suggestive (5e-8 <= p < 1e-5) = 15. The Catalog holds curated associations and is not a full summary-statistics PheWAS, so absence from the Catalog is not evidence of absence.

| Accession | Trait | p | Beta | Effect allele | GRCh38 | Mapped genes |
|---|---|---|---|---|---|---|
| GCST90249653 | Sarcalumenin levels | 5.00e-43 | 0.186 unit increase | rs9922726-A | 16:4207280 | SRL |
| GCST90570758 | I3L4D6 protein level (protein group normalized intensity) | 6.00e-38 | 0.4351016 unit decrease | rs9924822-T | 16:4207285 | SRL |
| GCST90860250 | Circulating ITGB6 levels | 5.00e-28 | 0.0636344 unit decrease | rs9924822-? | 16:4207285 | SRL |
| GCST90476338 | heart rate (HR, mean, inv-normal transformed) | 3.00e-26 | 0.03413 unit increase | rs75928020-G | 16:4233041 | SRL |
| GCST90471027 | VASN protein levels | 1.00e-19 | 0.7081119 unit decrease | rs557289345-A | 16:4154599 | ADCY9; SRL |
| GCST90475148 | Bicarbonate (mean, inv-norm transformed) | 1.00e-17 | 0.02283 unit increase | rs438900-T | 16:4130962 | ADCY9; SRL |
| GCST90086507 | Serum levels of protein SRL | 1.00e-15 | 0.146264 unit decrease | rs28575249-A | 16:4216061 | SRL |
| GCST90479519 | Bicarbonate (mean, inv-norm transformed) | 2.00e-13 | 0.01966 unit increase | rs438900-T | 16:4130962 | ADCY9; SRL |
| GCST90479518 | Bicarbonate (maximum, inv-norm transformed) | 2.00e-13 | 0.0189 unit increase | rs438900-T | 16:4130962 | ADCY9; SRL |
| GCST012227 | Hip circumference adjusted for BMI | 6.00e-13 | 0.0245224 unit increase | rs79525044-G | 16:4227476 | SRL |
| GCST90179162 | QRS duration | 2.00e-12 | 0.0267 unit increase | rs58255304-T | 16:4206755 | SRL |
| GCST90468177 | Pulse rate (UKB data field 102) | 5.00e-12 | 0.013799861 unit decrease | rs60533028-G | 16:4211781 | SRL |
| GCST90662896 | Fasting blood glucose | 9.00e-12 | 0.0193 unit decrease | rs72764661-T | 16:4179341 | ADCY9; SRL |
| GCST90480666 | heart rate (HR, mean, inv-normal transformed) | 1.00e-11 | 0.02374 unit increase | rs75928020-G | 16:4233041 | SRL |
| GCST012229 | Hip index | 2.00e-10 | 0.0226873 unit increase | rs79525044-G | 16:4227476 | SRL |
| GCST010321 | PR interval | 2.00e-10 | 0.5 ms increase | rs79321945-C | 16:4232283 | SRL |
| GCST006585 | Blood protein levels | 6.00e-10 | 0.15032765 unit increase | rs8046884-C | 16:4219557 | SRL |
| GCST90435257 | Hypertrophic cardiomyopathy (MTAG) | 8.00e-10 | 0.122 unit increase | rs28575249-G | 16:4216061 | SRL |
| GCST90019509 | Glycated hemoglobin levels | 3.00e-09 | 0.0168 unit increase | rs369290886-TTTTTTTG | 16:4179381 | ADCY9; SRL |
| GCST90002396 | Mean reticulocyte volume | 6.00e-09 | 0.013207739 unit decrease | rs4786466-A | 16:4184916 | ADCY9; SRL |
| GCST90565843 | Height (baseline) | 8.00e-09 | 0.0292921 unit decrease | rs75687346-G | 16:4227579 | SRL |
| GCST012227 | Hip circumference adjusted for BMI | 9.00e-09 | 0.0200788 unit increase | rs11863444-T | 16:4231388 | SRL |
| GCST90133352 | Left ventricular end diastolic volume | 1.00e-08 | 0.035 unit decrease | rs77545585-C | 16:4242001 | SRL |
| GCST90267389 | Descending aorta strain | 3.00e-08 | 0.0374477 unit decrease | rs11864324-T | 16:4231390 | SRL |
| GCST90018939 | Varicose veins | 3.00e-08 | 0.0619 unit increase | rs4786476-A | 16:4229044 | SRL |
| GCST010340 | Total PHF-tau (SNP x SNP interaction) | 4.00e-08 | - | rs2531999-?; rs4121687-? | 16:4120522; 18:46732500 | ADCY9; SRL; ST8SIA5 |
| GCST90245848 | Height | 5.00e-08 | 0.0073 unit increase | rs17256385-C | 16:4158420 | ADCY9; SRL |
| GCST90271558 | Random glucose levels | 1.00e-07 | 0.002155304 unit decrease | rs2018506-C | 16:4177921 | ADCY9; SRL |
| GCST90271557 | Random glucose levels | 2.00e-07 | 0.0022 unit decrease | rs2018506-C | 16:4177921 | ADCY9; SRL |
| GCST90293091 | Breast dense area | 8.00e-07 | - | rs151220291-? | 16:4241662 | SRL |
| GCST002500 | QT interval | 9.00e-07 | 0.55 unit increase | rs7195486-C | 16:4205179 | SRL |
| GCST90492714 | Citrate levels | 1.00e-06 | 0.5045 unit increase | rs7196914-G | 16:4144687 | ADCY9; SRL |
| GCST90133838 | Dehydroisoandrosterone sulfate (DHEA-S) levels in elite athletes | 3.00e-06 | 0.2955853 unit increase | rs868302-? | 16:4207685 | SRL |
| GCST90128553 | Pallidum volume change rate | 5.00e-06 | 3.4686 mm3/year decrease | rs7186566-T | 16:4131086 | ADCY9; SRL |
| GCST001762 | Obesity-related traits | 5.00e-06 | 0.03 pg/mL increase | rs75825892-A | 16:4207312 | SRL |
| GCST90503422 | CST5 levels | 6.00e-06 | 4.545 z score decrease | rs233175-? | 16:4155838 | ADCY9; SRL |
| GCST010007 | Weight gain in amisulpride-treated first-episode psychosis | 6.00e-06 | 0.5878 unit increase | rs76356591-T | 16:4137064 | ADCY9; SRL |
| GCST004459 | Fibroblast growth factor basic levels | 6.00e-06 | 0.0835 SD units decrease | rs28859154-C | 16:4127763 | ADCY9; SRL |
| GCST90100527 | Serum manganese levels | 8.00e-06 | 0.214 unit increase | rs2018513-C | 16:4177904 | ADCY9; SRL |
| GCST009391 | Metabolite levels | 9.00e-06 | 0.26490536 unit decrease | rs2531999-? | 16:4120522 | ADCY9; SRL |
| GCST006479 | Diverticular disease | 9.00e-06 | 0.0025997 unit decrease | rs153035-A | 16:4163368 | ADCY9; SRL |

Cardiac/muscle/ageing check in the Catalog: QRS duration (rs58255304-T = DEL, +0.0267, p 2e-12); heart rate and pulse rate, PR interval, QT interval (suggestive, p 9e-7, rs7195486), LV end-diastolic volume and HCM (MTAG) are mapped to SRL but at other lead variants whose phase with rs58255304 was not evaluated here. No longevity/frailty association is listed.

## 5. FinnGen

FinnGen PheWeb releases r13, r12 and r11 all returned HTTP 200 for `16:4206754:TC:T` and `16:4207285:T:C`; the swapped ID `16:4206754:T:TC` returns 404. The variant endpoint lists every endpoint but returns beta/p only for p < 0.05 (largest returned p < 0.05); `null` therefore means p >= 0.05, not missing data.

| Release_variant | Endpoints listed | With p<0.05 | Top endpoint | Min p | p<1e-5 | p<5e-8 | Bonferroni 0.05/listed | Pass Bonferroni |
|---|---|---|---|---|---|---|---|---|
| r13_rs58255304 | 2754 | 160 | RX_STATIN | 2.98e-04 | 0 | 0 | 1.82e-05 | 0 |
| r13_rs9924822 | 2754 | 162 | RX_STATIN | 2.73e-04 | 0 | 0 | 1.82e-05 | 0 |
| r12_rs58255304 | 2470 | 143 | RX_STATIN | 3.65e-04 | 0 | 0 | 2.02e-05 | 0 |
| r12_rs9924822 | 2470 | 148 | RX_STATIN | 3.39e-04 | 0 | 0 | 2.02e-05 | 0 |
| r11_rs58255304 | 2444 | 148 | F5_MILDRET | 3.60e-04 | 0 | 0 | 2.05e-05 | 0 |
| r11_rs9924822 | 2444 | 148 | F5_MILDRET | 3.77e-04 | 0 | 0 | 2.05e-05 | 0 |

**No FinnGen association reaches suggestive (1e-5), genome-wide (5e-8) or Bonferroni significance for either variant in r11, r12 or r13.** In r13 the smallest p is 2.98e-04 for statin medication (rs58255304, beta -0.0174 per DEL).

FinnGen r13 focus endpoints (beta per DEL for rs58255304; per rs9924822-C = DEL haplotype):

| Phenocode | Endpoint | rs58255304 beta | p | rs9924822 beta | p | Cases/controls |
|---|---|---|---|---|---|---|
| I9_AF | Atrial fibrillation and flutter | NA | NA | NA | NA | 67783/241269 |
| I9_HEARTFAIL | Heart failure, strict | NA | NA | NA | NA | 41591/458595 |
| I9_CHD | Major coronary heart disease event | NA | NA | NA | NA | 90714/409472 |
| I9_MI_STRICT | Myocardial infarction, strict | NA | NA | NA | NA | 33297/396043 |
| I9_HYPTENS | Hypertension | NA | NA | NA | NA | 162639/337464 |
| I9_CARDMYO | Cardiomyopathy | NA | NA | NA | NA | 8015/367731 |
| I9_HYPERTROCARDMYOP | Hypertrophic cardiomyopathy | -0.0980 | 7.27e-03 | -0.0978 | 7.38e-03 | 1520/498666 |
| I9_DILATED_CARDIOMYOPATHY | Dilated cardiomyopathy | +0.0539 | 9.48e-03 | +0.0538 | 9.58e-03 | 4757/495429 |
| I9_AVBLOCK | AV-block | -0.0415 | 9.67e-03 | -0.0413 | 9.93e-03 | 8716/367731 |
| I9_CONDUCTIO | Conduction disorders | -0.0277 | 2.24e-02 | -0.0275 | 2.34e-02 | 15325/367731 |
| CARDIAC_ARRHYTM | Cardiac arrhythmias | NA | NA | NA | NA | 98498/273194 |
| I9_LBBB | Left bundle-branch block | NA | NA | NA | NA | 3046/367731 |
| I9_RBBB | Right bundle-branch block | NA | NA | NA | NA | 1469/367731 |
| RX_STATIN | Statin medication | -0.0174 | 2.98e-04 | -0.0175 | 2.73e-04 | 203299/296887 |
| E4_HYPERCHOL | Pure hypercholesterolaemia | -0.0155 | 2.94e-02 | -0.0155 | 2.89e-02 | 48649/411530 |
| I9_CAVS_OPERATED | Calcific aortic valvular stenosis, operated | -0.0361 | 4.68e-03 | -0.0361 | 4.65e-03 | 13490/486696 |
| FG_CVD | Cardiovascular diseases (excluding rheumatic etc) | -0.0118 | 1.70e-02 | -0.0119 | 1.67e-02 | 258917/241269 |

Nominal (p < 0.05) cardiac signals exist for hypertrophic cardiomyopathy (beta -0.098 per DEL), dilated cardiomyopathy (+0.054), AV block (-0.041) and conduction disorders (-0.028), but none survives multiple testing. AF, heart failure, CHD, MI, hypertension, cardiomyopathy (combined), arrhythmias and bundle-branch blocks have no returned statistics (p >= 0.05). No longevity or lifespan endpoint appears in the FinnGen r13 endpoint list; the only death-related endpoints listed (alcohol-related death, fetal death, prolonged pregnancy) have no returned statistics (p >= 0.05).

## 6. GTEx

GTEx API v2. In v10 the rs58255304 record has `snpId = '.'`, so lookups used `variantId=chr16_4206754_TC_T_b38`. NES values are per ALT allele: rs58255304 NES per DEL; rs9924822 NES per C (DEL haplotype).

### 6.1 Gene-level eQTL for SRL

| Dataset | Tissue | Significant variant rows | Best variant | Best NES | Best p | rs58255304 NES per DEL | rs9924822 NES per C |
|---|---|---|---|---|---|---|---|
| gtex_v10 | Heart_Left_Ventricle | 15 | chr16_4211063_A_G_b38 (rs6500589) | +0.107 | 1.45e-07 | +0.083, p=1.28e-05 | +0.084, p=1.15e-05 |
| gtex_v10 | Heart_Atrial_Appendage | 140 | chr16_4192027_A_T_b38 (rs10852642) | -0.120 | 6.81e-11 | +0.082, p=1.21e-05 | +0.083, p=1.03e-05 |
| gtex_v10 | Muscle_Skeletal | 2 | chr16_4214222_C_G_b38 (rs11640587) | -0.125 | 6.28e-09 | not significant | not significant |
| gtex_v10 | Artery_Tibial | 12 | chr16_4243963_T_G_b38 (rs11864851) | -0.158 | 2.06e-06 | not significant | not significant |
| gtex_v10 | Testis | 46 | chr16_4218897_A_G_b38 (rs8046435) | +0.169 | 3.93e-07 | +0.152, p=5.73e-06 | +0.152, p=5.73e-06 |
| gtex_v10 | Thyroid | 39 | chr16_4216524_A_C_b38 (rs11866456) | +0.436 | 6.66e-14 | +0.120, p=1.43e-04 | not significant |
| gtex_v8 | Heart_Left_Ventricle | 27 | chr16_4211063_A_G_b38 (rs6500589) | +0.145 | 1.01e-10 | +0.094, p=5.08e-06 | +0.093, p=6.09e-06 |
| gtex_v8 | Heart_Atrial_Appendage | 75 | chr16_4192027_A_T_b38 (rs10852642) | -0.112 | 2.90e-07 | not significant | not significant |
| gtex_v8 | Muscle_Skeletal | 1 | chr16_4214222_C_G_b38 (rs11640587) | -0.123 | 4.62e-08 | not significant | not significant |
| gtex_v8 | Artery_Tibial | 12 | chr16_4243963_T_G_b38 (rs11864851) | -0.172 | 1.49e-06 | not significant | not significant |
| gtex_v8 | Testis | 23 | chr16_4218897_A_G_b38 (rs8046435) | +0.175 | 2.41e-06 | +0.175, p=4.73e-06 | +0.174, p=5.17e-06 |
| gtex_v8 | Thyroid | 22 | chr16_4218800_G_A_b38 (rs11859130) | +0.404 | 3.04e-10 | not significant | not significant |

Gene-level SRL expression shows only small effects for rs58255304 (NES about +0.08 in heart LV/AA in v10), and neither variant is the best gene-level eQTL in heart or skeletal muscle. GTEx v8 independent (conditional) eQTLs list rs58255304 as a secondary skeletal-muscle signal (rank 2, NES +0.140, p 3.6e-6) behind rs11640587; the v10 independent-eQTL endpoint returned 0 rows.

### 6.2 Splicing QTL (LeafCutter) for SRL

| Dataset | Tissue | Junction | Annotation | Best significant variant | rs58255304 NES per DEL | rs9924822 NES per C | Best is rs58255304/rs9924822 |
|---|---|---|---|---|---|---|---|
| gtex_v10 | Artery_Tibial | chr16:4204634:4206727 | full long-exon route: donor 4206727 (long-exon end) -> acceptor 4204634 | chr16_4206754_TC_T_b38 | +0.587, p=5.75e-40 | +0.583, p=2.40e-39 | yes |
| gtex_v10 | Artery_Tibial | chr16:4204634:4242007 | long-exon skipping: first exon (ends 4242007) -> 4204634 (short-isoform route) | chr16_4207285_T_C_b38 | -0.383, p=1.15e-12 | -0.385, p=9.58e-13 | yes |
| gtex_v10 | Artery_Tibial | chr16:4208104:4242007 | first exon (ends 4242007) -> long-exon start 4208104 (long-exon inclusion, 5' side) | chr16_4206062_A_G_b38 | +0.194, p=8.43e-06 | +0.194, p=8.25e-06 | no |
| gtex_v10 | Heart_Atrial_Appendage | chr16:4192964:4193386 | junction 4192964-4193386 | chr16_4924304_C_A_b38 | not significant | not significant | no |
| gtex_v10 | Heart_Atrial_Appendage | chr16:4192964:4195553 | junction 4192964-4195553 | chr16_4924304_C_A_b38 | not significant | not significant | no |
| gtex_v10 | Heart_Atrial_Appendage | chr16:4204634:4206727 | full long-exon route: donor 4206727 (long-exon end) -> acceptor 4204634 | chr16_4206754_TC_T_b38 | +1.280, p=9.60e-119 | +1.281, p=3.01e-118 | yes |
| gtex_v10 | Heart_Atrial_Appendage | chr16:4204634:4206953 | upstream-splice route (SRL-857): alternative acceptor 4206953 -> 4204634 | chr16_4206754_TC_T_b38 | -0.542, p=4.80e-28 | -0.541, p=8.84e-28 | yes |
| gtex_v10 | Heart_Atrial_Appendage | chr16:4204634:4213706 | 4204634 -> 4213706 (alternative junction) | chr16_4204757_A_T_b38 | -0.215, p=8.35e-07 | -0.210, p=1.60e-06 | no |
| gtex_v10 | Heart_Atrial_Appendage | chr16:4204634:4242007 | long-exon skipping: first exon (ends 4242007) -> 4204634 (short-isoform route) | chr16_4207285_T_C_b38 | -0.722, p=4.35e-42 | -0.728, p=7.84e-43 | yes |
| gtex_v10 | Heart_Atrial_Appendage | chr16:4208104:4242007 | first exon (ends 4242007) -> long-exon start 4208104 (long-exon inclusion, 5' side) | chr16_4207285_T_C_b38 | +0.759, p=1.25e-38 | +0.761, p=9.73e-39 | yes |
| gtex_v10 | Heart_Atrial_Appendage | chr16:4213835:4242007 | first exon -> 4213835 (alternative junction) | chr16_4204724_A_G_b38 | -0.199, p=2.43e-06 | -0.195, p=3.97e-06 | no |
| gtex_v10 | Heart_Left_Ventricle | chr16:4204634:4206727 | full long-exon route: donor 4206727 (long-exon end) -> acceptor 4204634 | chr16_4207285_T_C_b38 | +1.020, p=5.63e-60 | +1.024, p=1.99e-60 | yes |
| gtex_v10 | Heart_Left_Ventricle | chr16:4204634:4206953 | upstream-splice route (SRL-857): alternative acceptor 4206953 -> 4204634 | chr16_4206754_TC_T_b38 | -0.331, p=4.23e-19 | -0.331, p=4.85e-19 | yes |
| gtex_v10 | Heart_Left_Ventricle | chr16:4204634:4242007 | long-exon skipping: first exon (ends 4242007) -> 4204634 (short-isoform route) | chr16_4208172_T_C_b38 | -0.690, p=1.05e-32 | -0.692, p=6.67e-33 | no |
| gtex_v10 | Heart_Left_Ventricle | chr16:4208104:4242007 | first exon (ends 4242007) -> long-exon start 4208104 (long-exon inclusion, 5' side) | chr16_4206754_TC_T_b38 | +0.515, p=5.42e-20 | +0.515, p=6.09e-20 | yes |
| gtex_v10 | Muscle_Skeletal | chr16:4204634:4206727 | full long-exon route: donor 4206727 (long-exon end) -> acceptor 4204634 | chr16_4206754_TC_T_b38 | +1.399, p=2.43e-305 | +1.395, p=1.08e-300 | yes |
| gtex_v10 | Muscle_Skeletal | chr16:4204634:4206953 | upstream-splice route (SRL-857): alternative acceptor 4206953 -> 4204634 | chr16_4206754_TC_T_b38 | -1.120, p=7.26e-171 | -1.116, p=8.40e-169 | yes |
| gtex_v10 | Muscle_Skeletal | chr16:4204634:4208416 | 4204634 -> 4208416 (alternative junction) | chr16_4205353_C_G_b38 | -0.226, p=2.22e-08 | -0.227, p=2.00e-08 | no |
| gtex_v10 | Muscle_Skeletal | chr16:4204634:4213706 | 4204634 -> 4213706 (alternative junction) | chr16_4205568_TG_T_b38 | -0.488, p=6.43e-31 | -0.488, p=6.03e-31 | no |
| gtex_v10 | Muscle_Skeletal | chr16:4204634:4217675 | 4204634 -> 4217675 (alternative junction) | chr16_4207285_T_C_b38 | -0.176, p=3.63e-06 | -0.180, p=2.15e-06 | yes |
| gtex_v10 | Muscle_Skeletal | chr16:4204634:4242007 | long-exon skipping: first exon (ends 4242007) -> 4204634 (short-isoform route) | chr16_4206754_TC_T_b38 | -1.076, p=3.18e-131 | -1.072, p=8.19e-130 | yes |
| gtex_v10 | Muscle_Skeletal | chr16:4208104:4242007 | first exon (ends 4242007) -> long-exon start 4208104 (long-exon inclusion, 5' side) | chr16_4206754_TC_T_b38 | +1.072, p=9.54e-129 | +1.071, p=2.04e-128 | yes |
| gtex_v10 | Muscle_Skeletal | chr16:4213835:4242007 | first exon -> 4213835 (alternative junction) | chr16_4207285_T_C_b38 | -0.377, p=6.90e-20 | -0.378, p=5.13e-20 | yes |
| gtex_v8 | Heart_Atrial_Appendage | chr16:4204634:4206727 | full long-exon route: donor 4206727 (long-exon end) -> acceptor 4204634 | chr16_4206754_TC_T_b38 | +0.989, p=9.72e-59 | +0.987, p=5.21e-58 | yes |
| gtex_v8 | Heart_Left_Ventricle | chr16:4204634:4206727 | full long-exon route: donor 4206727 (long-exon end) -> acceptor 4204634 | chr16_4207285_T_C_b38 | +0.636, p=4.80e-34 | +0.637, p=4.52e-34 | yes |
| gtex_v8 | Muscle_Skeletal | chr16:4204634:4206727 | full long-exon route: donor 4206727 (long-exon end) -> acceptor 4204634 | chr16_4206754_TC_T_b38 | +1.269, p=9.26e-186 | +1.264, p=2.33e-183 | yes |

Junction annotation uses the committed exon coordinates of `ENST00000572111.1`/`ENST00000399609.7` and the repo splice-triangulation definition of the upstream route (alternative acceptor at 4206953; LeafCutter coordinate 4206953 corresponds to the locked junction `4204634-4206952:-`).

**Yes: rs58255304 (or its proxy rs9924822) is the best significant sQTL variant for the key SRL junctions in skeletal muscle, heart LV and heart AA**, with DEL associated with:
- higher usage of the full long-exon junction 4204634-4206727 (skeletal muscle NES +1.399, p 2.4e-305; heart AA +1.280, p 9.6e-119; heart LV +1.020, p 5.6e-60);
- lower usage of the upstream-splice junction 4204634-4206953, the SRL-857 route (skeletal muscle -1.120, p 7.3e-171; heart AA -0.542, p 4.8e-28; heart LV -0.331, p 4.2e-19);
- lower usage of the long-exon-skipping junction 4204634-4242007, the short-isoform route (skeletal muscle -1.076, p 3.2e-131; heart AA -0.722; heart LV -0.690, where the best variant is rs889807);
- higher usage of the long-exon 5' junction 4208104-4242007.

These are junction-usage associations in bulk tissue, not protein measurements, and LD prevents assigning causality to rs58255304 rather than rs9924822.

### 6.3 Expression (GTEx v10 medians)

| Tissue | Gene TPM | ENST00000572111.1 (long) TPM | ENST00000399609.7 (short 473) TPM | ENST00000537996.1 TPM | Junction reads 4204635-4206726 | Junction reads 4208105-4242006 | Junction reads 4204635-4242006 (skip) |
|---|---|---|---|---|---|---|---|
| Heart_Left_Ventricle | 169.102 | 3.39 | 116.17 | 0.0 | 6.0 | 14.0 | 122.0 |
| Heart_Atrial_Appendage | 142.926 | 3.16 | 94.965 | 0.0 | 14.0 | 14.0 | 115.0 |
| Muscle_Skeletal | 241.098 | 10.2 | 158.52 | 0.0 | 46.0 | 45.0 | 315.0 |
| Artery_Tibial | 24.8717 | 0.59 | 14.075 | 0.11 | 1.0 | 1.0 | 20.0 |
| Artery_Coronary | 14.3253 | 0.28 | 8.29 | 0.0 | 1.0 | 0.0 | 10.0 |

GTEx reference lists only ENST00000572111.1, ENST00000399609.7, ENST00000537996.1 for SRL. There is no separate transcript model for the 932-aa DEL product or the 857-aa upstream-splice product, and the upstream-route junction is not present in the GTEx junction-expression table (it appears only in LeafCutter sQTL phenotypes). Transcript TPM values therefore cannot separate SRL-932 from SRL-857 or SRL-486. The short 473-aa transcript dominates annotated transcript abundance in heart and skeletal muscle.

## 7. ClinVar

`SRL[gene]` returns 125 records, of which 77 have `gene_sort = SRL` (the rest are multi-gene CNVs or neighbouring genes). Direct queries for rs58255304 and rs9924822 return 0 and 0 records.

| Germline classification (gene_sort = SRL) |
|---|
| (no classification): 6 |
| Benign: 2 |
| Likely benign: 3 |
| Pathogenic: 1 |
| Uncertain significance: 65 |

The only Pathogenic record is a multi-gene 16p13.3 copy-number gain (VCV000688768, 12 genes listed), not an SRL-specific variant. No ClinVar record mentions rs58255304 or rs9924822, and no SRL single-nucleotide record is classified Pathogenic or Likely Pathogenic. All SRL SNVs are submitted on NM_001098814.2 numbering. ClinVar therefore provides no clinical classification of the common frameshift allele.

## 8. gnomAD v4.1 constraint and transcript consequences

| Metric | Value |
|---|---|
| pLI | 0.000104742 |
| LOEUF (oe_lof_upper) | 0.8247 |
| oe_lof (obs/exp) | 0.5821 (23/39.51) |
| lof_z | 2.228 |
| oe_mis | 0.9741 (592/607.76) |
| mis_z | 0.273 |
| oe_syn | 1.1459 |
| syn_z | -1.341 |
| flags | none |

pLI is ~0.0001 and LOEUF is 0.825, so SRL is **not** a strongly LoF-constrained gene; observed LoF is 23 vs 39.5 expected. This is gene-level constraint on the canonical model and does not by itself establish tolerance of the long-isoform frameshift, but it is consistent with a common frameshift allele being tolerated.

| Variant | Transcript | Canonical | Consequence | HGVSc | HGVSp | LOFTEE lof | LOFTEE flags | LOFTEE filter |
|---|---|---|---|---|---|---|---|---|
| rs58255304 | ENST00000399609.7 | yes | intron_variant | c.62-2121del | - | null | null | null |
| rs58255304 | ENST00000537996.1 | no | intron_variant | c.-65-2121del | - | null | null | null |
| rs58255304 | ENST00000572111.1 | no | frameshift_variant | c.1411del | p.Glu471ArgfsTer463 | null | null | null |
| rs9924822 | ENST00000399609.7 | yes | intron_variant | c.62-2651A>G | - | null | null | null |
| rs9924822 | ENST00000537996.1 | no | intron_variant | c.-65-2651A>G | - | null | null | null |
| rs9924822 | ENST00000572111.1 | no | missense_variant | c.881A>G | p.Asn294Ser | null | null | null |

gnomAD annotates rs58255304 as a frameshift (`c.1411del`, `p.Glu471ArgfsTer463`) only on `ENST00000572111.1`; on the canonical short transcript `ENST00000399609.7` it is intronic. **LOFTEE fields are null**, so no HC/LC, PHYLOCSF or END_TRUNC label is available. rs9924822 is a missense change `p.Asn294Ser` on `ENST00000572111.1` and intronic on the canonical short transcript; this matches the repo note that residue 294 differs between UniProt and the GRCh38-derived sequence.

## 9. PRIDE metadata (metadata only; no RAW files downloaded)

| Accession | Title | Organisms | Organism part | Experiment | Instrument | Files | Size | Publication |
|---|---|---|---|---|---|---|---|---|
| PXD041837 | Involvement of extracellular vesicles in the progression, diagnosis, treatment, and prevention of whole-body ionizing radiation-induced immune dysfunction. | Homo sapiens (human); Mus musculus (mouse) | Blood plasma | Shotgun proteomics | Q Exactive HF | FASTA=2; OTHER=2; RAW=47; SEARCH=2 | FASTA=0.03; OTHER=0.41; RAW=39.79; SEARCH=24.90 | Seim RF, Herring LE, Mordant AL, Willis ML, Wallet SM, Coleman LG, Maile R. Involvement of extracellular vesicles in the progression, diagnosis, treatment, and prevention of whole-body ionizing radiation-induced immune dysfunction. Front Immunol. 2023 14:1188830 |
| PXD001527 | Proteomics of muscle chronological ageing in post-menopausal women | Homo sapiens (human) | Skeletal muscle | Gel-based experiment | LTQ Velos | PEAK=34; RAW=35; SEARCH=31 | PEAK=2.06; RAW=2.97; SEARCH=0.01 | Gueugneau M, Coudy-Gandilhon C, Gourbeyre O, Chambon C, Combaret L, Polge C, Taillandier D, Attaix D, Friguet B, Maier AB, Butler-Browne G, Béchet D. Proteomics of muscle chronological ageing in post-menopausal women. BMC Genomics. 2014 Dec 23;15(1):1165 |

- **PXD041837** is plasma extracellular-vesicle shotgun proteomics from humans and mice after irradiation/burn injury (Q Exactive HF, trypsin, carbamidomethyl-Cys fixed). It is **not heart or muscle tissue** and is not worth re-searching for cardiac SRL proteoforms.
- **PXD001527** is a gel-based (2D-PAGE) proteomic study of vastus lateralis skeletal muscle ageing in post-menopausal women (LTQ Velos). It is human skeletal muscle but gel-based, with spot-level identification, so it is **low priority**: at best it could show SRL presence, not resolve proteoforms.
- Neither dataset is a human heart proteome. The earlier public-evidence note that both projects matched the keyword 'sarcalumenin' stands; the tissue attribution is corrected/refined here.

## 10. Figure

![SRL phenotype and QTL overview](figures/srl_phenotype_qtl_overview.png)

Files: [`figures/srl_phenotype_qtl_overview.png`](figures/srl_phenotype_qtl_overview.png), [`figures/srl_phenotype_qtl_overview.svg`](figures/srl_phenotype_qtl_overview.svg). Panel A: GTEx v10 sQTL NES per DEL for four annotated SRL junctions in skeletal muscle, heart LV, heart AA and tibial artery. Panel B: betas for GWAS/pQTL credible sets in Open Targets containing either variant.

## 11. Limits

- Association is not causation; rs58255304 and rs9924822 are nearly perfectly coupled, so QTL/GWAS signals cannot single out the frameshift.
- Open Targets credible-set membership is not the same as genome-wide significance for the queried variant; variant-level p values are often not reported in locus rows.
- FinnGen PheWeb hides results with p >= 0.05; GTEx significant-pair endpoints list only significant associations.
- No result here measures SRL protein proteoforms.
