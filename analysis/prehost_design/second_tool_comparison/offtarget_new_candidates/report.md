# GRCh38 off-target screen: new PrimeDesign PE3/PE3b ngRNAs and 4 distant PrimeDesign spacers

## Кратко (RU)

- Проверены **27 последовательностей**: новые PE3/PE3b ngRNA из PrimeDesign, 4 дальних спейсера PrimeDesign (`AGGGAATTAATTCCTACCCT`, `TAGGGAATTAATTCCTACCC`, `CAGTGAGACCCTGGATATGA`, `GTCCATGGGCAGTGAGACCC`; первые два PrimeDesign также предлагает как PE3 ngRNA на −34…−36 нт) и 3 контрольных pegRNA-спейсера из репо. Использован уже готовый `blastn-short` (`raw/blastn_short_raw.tsv`, BLAST заново не запускался) плюс **полный перебор** всех 195 последовательностей GRCh38 no-alt на C (`exhaustive_grch38_scan.c`, ~12 с).
- **Контроли воспроизведены.** BLAST-счётчики для `AGCCCGAGGAGGGACATCAG`, `GGAGCCCGAGGAGGGACATC`, `GAGCCCGAGGAGGGACATCA`, `CCTACCCTGGGCAACAATGA` и `CTACCCTGGGCAACAATGAT` полностью совпадают с `editing_spacer_offtargets.csv` репо (5/5). У лида `AGCCCGAGGAGGGACATCAG` подтверждён seed-exact 3-mm NGG-хит `chr13:59128596 (+, TGG, mm=3, seed_mm=0)` в lncRNA `ENSG00000288015`; `GGAGCCCGAGGAGGGACATC` — 0 seed-exact NGG офф-таргетов и два 2-mm NGG (`chr3:123378569`, `chr4:10064132`); `GAGCCCGAGGAGGGACATCA` — 2-mm `chr11:36114255` и seed-exact 3-mm `chr7:128240999`.
- **BLAST ⊂ полный перебор:** ни одного хита «только BLAST». Полный перебор добавил 753 хита: 752 с 3 несовпадениями (338 NGG + 414 NAG) и **один 2-mm NGG**, который `word_size=7` пропустил: `CCCTACACACAAGACTTCCA` → `chr9:114030585 (−, AGG, mm=2, seed_mm=1, ZNF618)`, несовпадения в позициях 7 и 14 (совпадающие участки ≤6 нт).
- **Лучший PE3b:** `TCCCCcTGATGTCCCTCCTC` (DEL→INS, +9 нт): 0 офф-таргетов NGG с ≤2 mm, 0 seed-exact 3-mm NGG, нет перекрытия с частыми нецелевыми SNP донора (перекрывает только сам целевой C-run `rs58255304`). Остальные три PE3b-варианта хуже: у `CCTCCCCTGATGTCCCTCCT` есть 1-mm NGG `chr11:126592706` (KIRREL3), у `CTCCCCTGATGTCCCTCCTC` и `CTCCCCCTGATGTCCCTCCT` — по 2–3 2-mm NGG, и все три перекрывают `rs76859811` (MAF 15.7%).
- **Лучшие PE3 ngRNA (оба направления, без частых SNP донора):** `ACTCTGTATTCAATTCCTCC` (+70 нт; 0 NGG ≤2 mm, 1 seed-exact 3-mm: `chrX:12922423`, TLR8) и `CCCCTACACACAAGACTTCC` (−93/−92 нт; 0 NGG ≤2 mm, 1 seed-exact 3-mm, интергенный). Чистые по офф-таргетам `AGGGAATTAATTCCTACCCT` / `TAGGGAATTAATTCCTACCC` (0 NGG ≤2 mm, 0 seed-exact) стоят всего в −34…−36 нт, это ближе классического окна PE3. `GACTCTGTATTCAATTCCTC` (+69) хуже: 2-mm seed-exact NGG `chr3:59383593`.
- Репозиторий не менялся (HEAD `6cbdf93`, чистое дерево). Все результаты — вычислительные предсказания, не клеточные измерения.

## 1. Scope and methods

- Reference: NCBI `GCA_000001405.15_GRCh38_no_alt_analysis_set` (`/workspace/srl_grch38_ref/GRCh38_no_alt.fna`, 195 sequences, 3,099,922,541 bases). The locus `chr16:4206300–4207200` is byte-identical to the repo FASTA `analysis/prehost_design/editing/grch38_chr16_4206300_4207200.fasta`.
- BLAST: reused `raw/blastn_short_raw.tsv` (344,659 lines; blastn 2.16.0+, `blastn-short`, word_size 7, dust no, soft_masking false, evalue 1000, max_target_seqs 50000, perc_identity 75). Hit parsing is the repo logic from `build_editing_offtarget.py` (ungapped; 20-nt protospacer + 3-nt PAM; ≤3 mismatches; PAM NGG/NAG; 12-nt PAM-proximal seed = positions 9–20; on-target locus `chr16:4206600–4206900`). Query IDs `sp_{i}_{seq}` were mapped to sequences by the sequence embedded in the ID (27 unique).
- Exhaustive: `exhaustive_grch38_scan.c` (gcc 14.2.0, `-O3 -march=native -pthread`), one streaming pass per sequence for all 27 spacers, both strands, 2-bit packed rolling window, PAM checked before mismatch counting, XOR+popcount for mismatches, 23-nt protospacer+PAM windows containing N skipped. Every exhaustive hit was re-derived from the genome in Python (protospacer, PAM, mm, seed) and matched the C output exactly. Runtime ~12.0 s wall.
- `pos_1based` = 1-based plus-strand start of the protospacer (repo convention).
- Donor variants: `analysis/donor_haplotype_screening/overlapping_variants_all.csv`; overlap tested for protospacer and PAM. DEL-allele-only PE3b versions were mapped back to GRCh38 coordinates (+1 for positions ≥ 4206759). "Common" = `max_any_maf` ≥ 1%.
- Gene annotation: Ensembl REST `GET /overlap/region/human/{region}?feature=gene` for 95 off-target regions (NGG ≤2 mm, NGG 3 mm seed-exact, NAG ≤2 mm).

## 2. Off-target counts (off-target = outside chr16:4206600–4206900)

| query | sequence | role | ngRNA type / nick dist. | BLAST NGG mm0/1/2/3 | Exh. NGG mm0/1/2/3 | BLAST NGG seed0 (<=3mm) | Exh. NGG seed0 (<=3mm) | BLAST NAG mm0/1/2/3 | Exh. NAG mm0/1/2/3 | Exh. total OT | exh_only | blast_only | repo BLAST counts identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| sp_0_AAGGGACGGGGTTGCTGTTA | AAGGGACGGGGTTGCTGTTA | lead_PE3_PE3b_ngRNA_new | PE3 INS:-54;DEL:-53 | 0/0/0/1 | 0/0/0/7 | 0 | 0 | 0/0/0/1 | 0/0/0/6 | 13 | 11 | 0 | n/a (not in repo) |
| sp_1_AATGCAGCTGCCCAAGGGAC | AATGCAGCTGCCCAAGGGAC | lead_PE3_PE3b_ngRNA_new | PE3 INS:-67;DEL:-66 | 0/0/3/14 | 0/0/3/26 | 4 | 4 | 0/0/0/3 | 0/0/0/11 | 40 | 20 | 0 | n/a (not in repo) |
| sp_2_ACTCTGTATTCAATTCCTCC | ACTCTGTATTCAATTCCTCC | lead_PE3_PE3b_ngRNA_new | PE3 INS:70;DEL:70 | 0/0/0/5 | 0/0/0/16 | 1 | 1 | 0/0/5/5 | 0/0/5/44 | 65 | 50 | 0 | n/a (not in repo) |
| sp_3_AGCCCGAGGAGGGACATCAG | AGCCCGAGGAGGGACATCAG | control_repo_pegRNA_spacer | - | 0/0/0/1 | 0/0/0/6 | 1 | 1 | 0/0/1/1 | 0/0/1/13 | 20 | 17 | 0 | True |
| sp_4_AGGGAATTAATTCCTACCCT | AGGGAATTAATTCCTACCCT | distant_PrimeDesign_spacer_new;lead_PE3_PE3b_ngRNA_new | PE3 INS:-35;DEL:-34 | 0/0/0/2 | 0/0/0/8 | 0 | 0 | 0/0/0/5 | 0/0/0/14 | 22 | 15 | 0 | n/a (not in repo) |
| sp_5_AGGGAGAATGCAGCTGCCCA | AGGGAGAATGCAGCTGCCCA | lead_PE3_PE3b_ngRNA_new | PE3 INS:-73;DEL:-72 | 0/0/1/12 | 0/0/1/32 | 3 | 3 | 0/0/2/11 | 0/0/2/42 | 77 | 51 | 0 | n/a (not in repo) |
| sp_6_ATCCAGGGTCTCACTGCCCA | ATCCAGGGTCTCACTGCCCA | lead_PE3_PE3b_ngRNA_new | PE3 INS:47;DEL:47 | 0/1/5/6 | 0/1/5/41 | 2 | 2 | 0/0/2/7 | 0/0/2/22 | 71 | 50 | 0 | n/a (not in repo) |
| sp_7_ATGCAGCTGCCCAAGGGACG | ATGCAGCTGCCCAAGGGACG | lead_PE3_PE3b_ngRNA_new | PE3 INS:-66;DEL:-65 | 0/0/1/7 | 0/0/1/16 | 0 | 0 | 0/0/0/5 | 0/0/0/13 | 30 | 17 | 0 | n/a (not in repo) |
| sp_8_CAAGGGACGGGGTTGCTGTT | CAAGGGACGGGGTTGCTGTT | lead_PE3_PE3b_ngRNA_new | PE3 INS:-55;DEL:-54 | 0/0/1/2 | 0/0/1/7 | 1 | 1 | 0/0/1/5 | 0/0/1/11 | 20 | 11 | 0 | n/a (not in repo) |
| sp_9_CAGTGAGACCCTGGATATGA | CAGTGAGACCCTGGATATGA | distant_PrimeDesign_spacer_new | - | 0/0/0/6 | 0/0/0/19 | 1 | 1 | 0/0/1/10 | 0/0/1/30 | 50 | 33 | 0 | n/a (not in repo) |
| sp_10_CCCCTACACACAAGACTTCC | CCCCTACACACAAGACTTCC | lead_PE3_PE3b_ngRNA_new | PE3 INS:-93;DEL:-92 | 0/0/0/3 | 0/0/0/8 | 1 | 1 | 0/0/1/6 | 0/0/1/15 | 24 | 14 | 0 | n/a (not in repo) |
| sp_11_CCCTACACACAAGACTTCCA | CCCTACACACAAGACTTCCA | lead_PE3_PE3b_ngRNA_new | PE3 INS:-92;DEL:-91 | 0/0/0/0 | 0/0/1/5 | 0 | 0 | 0/0/1/3 | 0/0/1/9 | 16 | 12 | 0 | n/a (not in repo) |
| sp_12_CCTACCCTGGGCAACAATGA | CCTACCCTGGGCAACAATGA | lead_ngRNA_already_screened_in_repo | PE3 INS:-23;DEL:-22 | 0/1/0/5 | 0/1/0/10 | 1 | 1 | 0/0/3/115 | 0/0/3/130 | 144 | 20 | 0 | True |
| sp_13_CCTCCCCTGATGTCCCTCCT | CCTCCCCTGATGTCCCTCCT | lead_PE3_PE3b_ngRNA_new | PE3b-nonseed INS:8 | 0/1/2/2 | 0/1/2/24 | 0 | 0 | 0/0/1/4 | 0/0/1/28 | 56 | 46 | 0 | n/a (not in repo) |
| sp_14_CTACCCTGGGCAACAATGAT | CTACCCTGGGCAACAATGAT | lead_ngRNA_already_screened_in_repo | PE3 INS:-22;DEL:-21 | 0/0/3/6 | 0/0/3/17 | 3 | 3 | 0/0/3/14 | 0/0/3/21 | 44 | 18 | 0 | True |
| sp_15_CTCCCCCTGATGTCCCTCCT | CTCCCCCTGATGTCCCTCCT | lead_PE3_PE3b_ngRNA_new | PE3b-nonseed DEL:8 | 0/0/3/8 | 0/0/3/22 | 0 | 0 | 0/0/0/7 | 0/0/0/22 | 47 | 29 | 0 | n/a (not in repo) |
| sp_16_CTCCCCTGATGTCCCTCCTC | CTCCCCTGATGTCCCTCCTC | lead_PE3_PE3b_ngRNA_new | PE3b-nonseed INS:9 | 0/0/2/9 | 0/0/2/31 | 0 | 0 | 0/0/1/4 | 0/0/1/29 | 63 | 47 | 0 | n/a (not in repo) |
| sp_17_CTCCTCTGCCTTCATATCCA | CTCCTCTGCCTTCATATCCA | lead_PE3_PE3b_ngRNA_new | PE3 INS:32;DEL:32 | 0/0/1/6 | 0/0/1/20 | 0 | 0 | 0/0/3/12 | 0/0/3/45 | 69 | 47 | 0 | n/a (not in repo) |
| sp_18_GAATGCAGCTGCCCAAGGGA | GAATGCAGCTGCCCAAGGGA | lead_PE3_PE3b_ngRNA_new | PE3 INS:-68;DEL:-67 | 0/0/2/7 | 0/0/2/26 | 3 | 3 | 0/0/0/10 | 0/0/0/31 | 59 | 40 | 0 | n/a (not in repo) |
| sp_19_GACTCTGTATTCAATTCCTC | GACTCTGTATTCAATTCCTC | lead_PE3_PE3b_ngRNA_new | PE3 INS:69;DEL:69 | 0/0/2/19 | 0/0/2/39 | 1 | 1 | 0/0/1/7 | 0/0/1/24 | 66 | 37 | 0 | n/a (not in repo) |
| sp_20_GAGCCCGAGGAGGGACATCA | GAGCCCGAGGAGGGACATCA | control_repo_pegRNA_spacer | - | 0/0/1/7 | 0/0/1/16 | 1 | 1 | 0/0/1/4 | 0/0/1/15 | 33 | 20 | 0 | True |
| sp_21_GCTCCTCTGCCTTCATATCC | GCTCCTCTGCCTTCATATCC | lead_PE3_PE3b_ngRNA_new | PE3 INS:31;DEL:31 | 0/0/0/6 | 0/0/0/22 | 1 | 1 | 0/0/4/5 | 0/0/4/15 | 41 | 26 | 0 | n/a (not in repo) |
| sp_22_GGAGCCCGAGGAGGGACATC | GGAGCCCGAGGAGGGACATC | control_repo_pegRNA_spacer | - | 0/0/2/7 | 0/0/2/20 | 0 | 0 | 0/0/2/4 | 0/0/2/12 | 36 | 21 | 0 | True |
| sp_23_GGGAGAATGCAGCTGCCCAA | GGGAGAATGCAGCTGCCCAA | lead_PE3_PE3b_ngRNA_new | PE3 INS:-72;DEL:-71 | 0/0/0/18 | 0/0/0/26 | 3 | 3 | 0/0/1/6 | 0/0/1/20 | 47 | 22 | 0 | n/a (not in repo) |
| sp_24_GTCCATGGGCAGTGAGACCC | GTCCATGGGCAGTGAGACCC | distant_PrimeDesign_spacer_new | - | 0/0/1/11 | 0/0/1/28 | 1 | 1 | 0/0/2/5 | 0/0/2/18 | 49 | 30 | 0 | n/a (not in repo) |
| sp_25_TAGGGAATTAATTCCTACCC | TAGGGAATTAATTCCTACCC | distant_PrimeDesign_spacer_new;lead_PE3_PE3b_ngRNA_new | PE3 INS:-36;DEL:-35 | 0/0/0/4 | 0/0/0/8 | 0 | 0 | 0/0/0/5 | 0/0/0/15 | 23 | 14 | 0 | n/a (not in repo) |
| sp_26_TCCCCCTGATGTCCCTCCTC | TCCCCCTGATGTCCCTCCTC | lead_PE3_PE3b_ngRNA_new | PE3b-nonseed DEL:9 | 0/0/0/3 | 0/0/0/15 | 0 | 0 | 0/0/0/2 | 0/0/0/25 | 40 | 35 | 0 | n/a (not in repo) |

## 3. Control verification

| control spacer | repo top_offtargets | BLAST (this run) identical to repo counts | exhaustive NGG mm0/1/2/3 | exhaustive seed-exact NGG ≤3mm |
|---|---|---|---|---|
| AGCCCGAGGAGGGACATCAG | chr13:59128596(+,NGG,mm=3,seed_mm=0); chr8:93877861(-,NAG,mm=2,seed_mm=1); chr7:2888078(+,NAG,mm=3,seed_mm=2) | yes | 0/0/0/6 | 1 (chr13:59128596, ENSG00000288015 lncRNA) |
| GGAGCCCGAGGAGGGACATC | chr3:123378569(-,NGG,mm=2,seed_mm=2); chr4:10064132(-,NGG,mm=2,seed_mm=2); chr11:70171137(-,NGG,mm=3,seed_mm=1) | yes | 0/0/2/20 | 0 |
| GAGCCCGAGGAGGGACATCA | chr11:36114255(-,NGG,mm=2,seed_mm=1); chr7:128240999(+,NGG,mm=3,seed_mm=0); chr12:117215172(+,NGG,mm=3,seed_mm=2) | yes | 0/0/1/16 | 1 (chr7:128240999, ENSG00000289434 lncRNA) |

The exhaustive scan keeps the same ≤2 mm and seed-exact hits but adds 3-mm hits that word_size=7 misses, so exhaustive 3-mm counts and exhaustive "top 3" lists can differ from the repo (e.g. lead spacer: 6 vs 1 NGG 3-mm hits). Repo-comparable numbers are the BLAST columns. The two repo ngRNAs `CCTACCCTGGGCAACAATGA` and `CTACCCTGGGCAACAATGAT` also reproduce the repo counts exactly.

## 4. Notable off-targets (exhaustive; NGG ≤2 mm or NGG 3 mm with seed_mm = 0)

| sequence | notable off-targets: NGG <=2 mm or NGG 3 mm seed-exact (locus, strand, PAM, mm, seed_mm, source, Ensembl genes) |
|---|---|
| AAGGGACGGGGTTGCTGTTA | none |
| AATGCAGCTGCCCAAGGGAC | chr11:31730571(+,TGG,mm=3,seed_mm=0,both,ELP4-AS1[lncRNA],ELP4[protein_coding]); chr17:65292422(-,AGG,mm=2,seed_mm=1,both,intergenic); chr18:34745676(-,AGG,mm=3,seed_mm=0,both,DTNA-AS1[lncRNA],DTNA[protein_coding]); chr6:152713596(-,AGG,mm=3,seed_mm=0,both,MYCT1[protein_coding]); chr8:58629982(-,TGG,mm=3,seed_mm=0,both,NSMAF[protein_coding]); chrX:91600276(-,TGG,mm=2,seed_mm=1,both,intergenic); chrY:4841516(-,TGG,mm=2,seed_mm=1,both,intergenic) |
| ACTCTGTATTCAATTCCTCC | chrX:12922423(+,TGG,mm=3,seed_mm=0,both,TLR8[protein_coding]) |
| AGCCCGAGGAGGGACATCAG | chr13:59128596(+,TGG,mm=3,seed_mm=0,both,ENSG00000288015[lncRNA]) |
| AGGGAATTAATTCCTACCCT | none |
| AGGGAGAATGCAGCTGCCCA | chr1:21901699(+,GGG,mm=3,seed_mm=0,both,HSPG2[protein_coding]); chr1:206517024(-,TGG,mm=2,seed_mm=2,both,RASSF5[protein_coding]); chr2:129263812(+,TGG,mm=3,seed_mm=0,both,LINC01854[lncRNA]); chr6:31640386(+,AGG,mm=3,seed_mm=0,both,BAG6[protein_coding]) |
| ATCCAGGGTCTCACTGCCCA | chr1:73600670(-,AGG,mm=2,seed_mm=1,both,ENSG00000298086[lncRNA]); chr1:228475313(-,TGG,mm=2,seed_mm=2,both,intergenic); chr10:121102718(+,GGG,mm=1,seed_mm=0,both,intergenic); chr2:29758484(+,TGG,mm=2,seed_mm=1,both,ALK[protein_coding]); chr5:173550961(+,TGG,mm=2,seed_mm=2,both,intergenic); chr6:146029819(-,GGG,mm=3,seed_mm=0,both,GRM1[protein_coding]); chr6:157700182(-,TGG,mm=2,seed_mm=2,both,intergenic) |
| ATGCAGCTGCCCAAGGGACG | chr10:132243112(-,AGG,mm=2,seed_mm=2,both,STK32C[protein_coding]) |
| CAAGGGACGGGGTTGCTGTT | chr1:228146445(-,GGG,mm=2,seed_mm=1,both,GUK1[protein_coding]); chr17:17697703(+,AGG,mm=3,seed_mm=0,both,ENSG00000294573[lncRNA],RAI1[protein_coding]) |
| CAGTGAGACCCTGGATATGA | chr7:90866487(+,CGG,mm=3,seed_mm=0,both,CDK14[protein_coding]) |
| CCCCTACACACAAGACTTCC | chr11:128039798(+,TGG,mm=3,seed_mm=0,both,intergenic) |
| CCCTACACACAAGACTTCCA | chr9:114030585(-,AGG,mm=2,seed_mm=1,exhaustive_only,ZNF618[protein_coding]) |
| CCTACCCTGGGCAACAATGA | chr16:50262173(-,GGG,mm=1,seed_mm=1,both,ADCY7[protein_coding]); chr5:85250063(-,TGG,mm=3,seed_mm=0,both,intergenic) |
| CCTCCCCTGATGTCCCTCCT | chr11:126592706(-,GGG,mm=1,seed_mm=1,both,KIRREL3-AS1[lncRNA],KIRREL3[protein_coding]); chr2:43034575(+,GGG,mm=2,seed_mm=1,both,LINC01819[lncRNA],LINC02580[lncRNA]); chr9:128124414(-,GGG,mm=2,seed_mm=2,both,PTGES2[protein_coding]) |
| CTACCCTGGGCAACAATGAT | chr12:78106787(+,AGG,mm=2,seed_mm=2,both,NAV3[protein_coding]); chr18:21943936(-,TGG,mm=2,seed_mm=0,both,intergenic); chr3:43257515(+,TGG,mm=3,seed_mm=0,both,ENSG00000301412[lncRNA]); chr3:115696863(-,GGG,mm=2,seed_mm=1,both,ENSG00000289153[lncRNA],GAP43[protein_coding]); chr3:153091275(+,AGG,mm=3,seed_mm=0,both,intergenic) |
| CTCCCCCTGATGTCCCTCCT | chr8:142193928(-,TGG,mm=2,seed_mm=2,both,ENSG00000287332[lncRNA],ENSG00000289338[lncRNA]); chr8:143226174(+,GGG,mm=2,seed_mm=1,both,ENSG00000299497[lncRNA]); chrY:20467487(+,TGG,mm=2,seed_mm=2,both,TTTY10[lncRNA]) |
| CTCCCCTGATGTCCCTCCTC | chr18:77443177(+,AGG,mm=2,seed_mm=1,both,ENSG00000264015[lncRNA]); chr4:183297971(-,TGG,mm=2,seed_mm=1,both,WWC2[protein_coding]) |
| CTCCTCTGCCTTCATATCCA | chr15:90093051(-,AGG,mm=2,seed_mm=2,both,IDH2[protein_coding]) |
| GAATGCAGCTGCCCAAGGGA | chr2:20421772(+,GGG,mm=3,seed_mm=0,both,ENSG00000303360[lncRNA]); chr3:159794826(+,GGG,mm=3,seed_mm=0,both,IQCJ-SCHIP1[protein_coding],SCHIP1[protein_coding]); chr5:154823585(+,AGG,mm=3,seed_mm=0,both,FAXDC2[protein_coding]); chr6:136162921(-,TGG,mm=2,seed_mm=1,both,PDE7B-AS1[lncRNA],PDE7B[protein_coding]); chr6:148716246(-,AGG,mm=2,seed_mm=2,both,intergenic) |
| GACTCTGTATTCAATTCCTC | chr16:66258888(-,TGG,mm=2,seed_mm=2,both,ENSG00000305055[lncRNA]); chr3:59383593(-,AGG,mm=2,seed_mm=0,both,CFAP20DC-DT[lncRNA],ENSG00000243903[lncRNA]) |
| GAGCCCGAGGAGGGACATCA | chr11:36114255(-,TGG,mm=2,seed_mm=1,both,LDLRAD3[protein_coding]); chr7:128240999(+,AGG,mm=3,seed_mm=0,both,ENSG00000289434[lncRNA]) |
| GCTCCTCTGCCTTCATATCC | chr17:47702340(-,TGG,mm=3,seed_mm=0,both,TBKBP1[protein_coding]) |
| GGAGCCCGAGGAGGGACATC | chr3:123378569(-,TGG,mm=2,seed_mm=2,both,ADCY5[protein_coding]); chr4:10064132(-,AGG,mm=2,seed_mm=2,both,SLC2A9-AS1[lncRNA]) |
| GGGAGAATGCAGCTGCCCAA | chr1:25279085(+,GGG,mm=3,seed_mm=0,both,RHD[protein_coding],RSRP1[protein_coding]); chr1:25414239(-,GGG,mm=3,seed_mm=0,both,RHCE[protein_coding]); chr16:87849195(+,GGG,mm=3,seed_mm=0,both,SLC7A5[protein_coding]) |
| GTCCATGGGCAGTGAGACCC | chr16:89571573(-,AGG,mm=3,seed_mm=0,both,intergenic); chr8:139745161(-,TGG,mm=2,seed_mm=2,both,TRAPPC9[protein_coding]) |
| TAGGGAATTAATTCCTACCC | none |
| TCCCCCTGATGTCCCTCCTC | none |

## 5. Donor variant overlaps and allele mapping

`TCCCCcTGATGTCCCTCCTC` (PrimeDesign, DEL→INS, lowercase `c` marking the extra C of the INS reference C-run) uppercases to `TCCCCCTGATGTCCCTCCTC`, which matches GRCh38 `chr16:4206754–4206773 (+)` exactly (PAM GGG at 4206774–4206776). Its PE3b counterparts: `CTCCCCCTGATGTCCCTCCT` = INS reference `4206753–4206772`; `CCTCCCCTGATGTCCCTCCT` and `CTCCCCTGATGTCCCTCCTC` exist only on the DEL allele (absent from GRCh38; 0 on-target hits in GRCh38 as expected).

| sequence | role | locus match (INS ref / DEL allele) | common donor variants (maxMAF>=1%) overlapping protospacer/PAM | PrimeDesign non_target_donor_vars |
|---|---|---|---|---|
| AAGGGACGGGGTTGCTGTTA | lead_PE3_PE3b_ngRNA_new | chr16:4206691(+) / DEL:4206691(+) | rs13334805(protospacer,maxMAF=0.491803) | rs13334805(pos=4206704,maf=0.4918) |
| AATGCAGCTGCCCAAGGGAC | lead_PE3_PE3b_ngRNA_new | chr16:4206678(+) / DEL:4206678(+) | none | none |
| ACTCTGTATTCAATTCCTCC | lead_PE3_PE3b_ngRNA_new | chr16:4206815(+) / DEL:4206814(+) | none | none |
| AGCCCGAGGAGGGACATCAG | control_repo_pegRNA_spacer | chr16:4206759(-) / DEL:4206758(-) | rs58255304(protospacer,maxMAF=0.498823) | - |
| AGGGAATTAATTCCTACCCT | distant_PrimeDesign_spacer_new;lead_PE3_PE3b_ngRNA_new | chr16:4206710(+) / DEL:4206710(+) | none | none |
| AGGGAGAATGCAGCTGCCCA | lead_PE3_PE3b_ngRNA_new | chr16:4206672(+) / DEL:4206672(+) | none | none |
| ATCCAGGGTCTCACTGCCCA | lead_PE3_PE3b_ngRNA_new | chr16:4206792(+) / DEL:4206791(+) | rs558099301(protospacer,maxMAF=0.010417) | rs558099301(pos=4206794,maf=0.0104) |
| ATGCAGCTGCCCAAGGGACG | lead_PE3_PE3b_ngRNA_new | chr16:4206679(+) / DEL:4206679(+) | none | none |
| CAAGGGACGGGGTTGCTGTT | lead_PE3_PE3b_ngRNA_new | chr16:4206690(+) / DEL:4206690(+) | rs13334805(protospacer,maxMAF=0.491803) | rs13334805(pos=4206704,maf=0.4918) |
| CAGTGAGACCCTGGATATGA | distant_PrimeDesign_spacer_new | chr16:4206788(-) / DEL:4206787(-) | rs558099301(protospacer,maxMAF=0.010417) | - |
| CCCCTACACACAAGACTTCC | lead_PE3_PE3b_ngRNA_new | chr16:4206652(+) / DEL:4206652(+) | none | none |
| CCCTACACACAAGACTTCCA | lead_PE3_PE3b_ngRNA_new | chr16:4206653(+) / DEL:4206653(+) | none | none |
| CCTACCCTGGGCAACAATGA | lead_ngRNA_already_screened_in_repo | chr16:4206722(+) / DEL:4206722(+) | none | none |
| CCTCCCCTGATGTCCCTCCT | lead_PE3_PE3b_ngRNA_new | - / DEL:4206752(+) | rs58255304(protospacer(DEL allele, mapped to GRCh38),maxMAF=0.498823); rs76859811(protospacer(DEL allele, mapped to GRCh38),maxMAF=0.157407) | rs76859811(pos=4206753,maf=0.1574) |
| CTACCCTGGGCAACAATGAT | lead_ngRNA_already_screened_in_repo | chr16:4206723(+) / DEL:4206723(+) | none | none |
| CTCCCCCTGATGTCCCTCCT | lead_PE3_PE3b_ngRNA_new | chr16:4206753(+) / - | rs58255304(protospacer,maxMAF=0.498823); rs76859811(protospacer,maxMAF=0.157407) | rs76859811(pos=4206753,maf=0.1574) |
| CTCCCCTGATGTCCCTCCTC | lead_PE3_PE3b_ngRNA_new | - / DEL:4206753(+) | rs58255304(protospacer(DEL allele, mapped to GRCh38),maxMAF=0.498823); rs76859811(protospacer(DEL allele, mapped to GRCh38),maxMAF=0.157407) | rs76859811(pos=4206753,maf=0.1574) |
| CTCCTCTGCCTTCATATCCA | lead_PE3_PE3b_ngRNA_new | chr16:4206777(+) / DEL:4206776(+) | rs558099301(protospacer,maxMAF=0.010417) | rs558099301(pos=4206794,maf=0.0104) |
| GAATGCAGCTGCCCAAGGGA | lead_PE3_PE3b_ngRNA_new | chr16:4206677(+) / DEL:4206677(+) | none | none |
| GACTCTGTATTCAATTCCTC | lead_PE3_PE3b_ngRNA_new | chr16:4206814(+) / DEL:4206813(+) | none | none |
| GAGCCCGAGGAGGGACATCA | control_repo_pegRNA_spacer | chr16:4206760(-) / DEL:4206759(-) | rs58255304(PAM,maxMAF=0.498823) | - |
| GCTCCTCTGCCTTCATATCC | lead_PE3_PE3b_ngRNA_new | chr16:4206776(+) / DEL:4206775(+) | rs558099301(protospacer,maxMAF=0.010417) | rs558099301(pos=4206794,maf=0.0104) |
| GGAGCCCGAGGAGGGACATC | control_repo_pegRNA_spacer | chr16:4206761(-) / DEL:4206760(-) | rs58255304(PAM,maxMAF=0.498823) | - |
| GGGAGAATGCAGCTGCCCAA | lead_PE3_PE3b_ngRNA_new | chr16:4206673(+) / DEL:4206673(+) | none | none |
| GTCCATGGGCAGTGAGACCC | distant_PrimeDesign_spacer_new | chr16:4206797(-) / DEL:4206796(-) | rs558099301(PAM,maxMAF=0.010417) | - |
| TAGGGAATTAATTCCTACCC | distant_PrimeDesign_spacer_new;lead_PE3_PE3b_ngRNA_new | chr16:4206709(+) / DEL:4206709(+) | none | none |
| TCCCCCTGATGTCCCTCCTC | lead_PE3_PE3b_ngRNA_new | chr16:4206754(+) / - | rs58255304(protospacer,maxMAF=0.498823) | none |

Summary: common-variant overlaps are `rs13334805` (maxMAF 0.492; `AAGGGACGGGGTTGCTGTTA`, `CAAGGGACGGGGTTGCTGTT`), `rs558099301` (maxMAF 0.0104; `ATCCAGGGTCTCACTGCCCA`, `CTCCTCTGCCTTCATATCCA`, `GCTCCTCTGCCTTCATATCC`; protospacer of distant spacer `CAGTGAGACCCTGGATATGA`; PAM of distant spacer `GTCCATGGGCAGTGAGACCC`), and `rs76859811` (maxMAF 0.157; PE3b `CCTCCCCTGATGTCCCTCCT`, `CTCCCCCTGATGTCCCTCCT`, `CTCCCCTGATGTCCCTCCTC`). `TCCCCCTGATGTCCCTCCTC` does not overlap `rs76859811` (4206753 is one base upstream of its protospacer start 4206754). All PE3b guides and the three control pegRNA spacers overlap the target C-run `rs58255304` by design. These results agree with PrimeDesign's `non_target_donor_vars` column. All other overlaps are rare variants (maxMAF < 0.1%).

## 6. Recommended pegRNA + ngRNA pairings (computational prioritisation only)

ngRNA choice is independent of which pegRNA spacer is used, except for PE3b, which depends on the editing direction.

| pegRNA spacer | direction | preferred ngRNA | alternatives | avoid |
|---|---|---|---|---|
| AGCCCGAGGAGGGACATCAG (lead; seed-exact 3-mm NGG chr13:59128596) | DEL→INS | PE3b `TCCCCCTGATGTCCCTCCTC` (+9) | PE3 `ACTCTGTATTCAATTCCTCC` (+70); PE3 `CCCCTACACACAAGACTTCC` (−92) | PE3b `CTCCCCcTGATGTCCCTCCT` (+8; rs76859811, 3×2-mm NGG); `GACTCTGTATTCAATTCCTC` (+69; 2-mm seed-exact) |
| AGCCCGAGGAGGGACATCAG | INS→DEL | PE3 `ACTCTGTATTCAATTCCTCC` (+70) | PE3 `CCCCTACACACAAGACTTCC` (−93); `AGGGAATTAATTCCTACCCT` / `TAGGGAATTAATTCCTACCC` (−34..−36, clean but close) | PE3b `CCTCCCCTGATGTCCCTCCT` (1-mm NGG KIRREL3, rs76859811); `CTCCCCTGATGTCCCTCCTC` (2×2-mm NGG, rs76859811) |
| GGAGCCCGAGGAGGGACATC (HEK293T top; 0 seed-exact NGG) | DEL→INS | PE3b `TCCCCCTGATGTCCCTCCTC` (+9) | PE3 `ACTCTGTATTCAATTCCTCC` (+70); `CCCCTACACACAAGACTTCC` (−92) | same as above |
| GGAGCCCGAGGAGGGACATC | INS→DEL | PE3 `ACTCTGTATTCAATTCCTCC` (+70) | PE3 `CCCCTACACACAAGACTTCC` (−93) | same as above |

Rationale: among ngRNAs without common non-target donor SNPs, `TCCCCCTGATGTCCCTCCTC`, `ACTCTGTATTCAATTCCTCC`, `CCCCTACACACAAGACTTCC`, `AGGGAATTAATTCCTACCCT` and `TAGGGAATTAATTCCTACCC` have 0 NGG off-targets with ≤2 mismatches in the exhaustive scan; the −34..−36 nt pair is close to the pegRNA nick. `AAGGGACGGGGTTGCTGTTA` is also clean off-target but overlaps `rs13334805` (MAF ~49%). PE3b is only allele-specific for DEL→INS here. Donor haplotype/phasing should still be checked before ordering.

Distant pegRNA spacers (if considered as pegRNAs): `AGGGAATTAATTCCTACCCT` and `TAGGGAATTAATTCCTACCC` are clean (0 NGG ≤2 mm, 0 seed-exact, no common donor SNP); `CAGTGAGACCCTGGATATGA` (0 NGG ≤2 mm, 1 seed-exact 3-mm chr7:90866487 CDK14, overlaps rs558099301) and `GTCCATGGGCAGTGAGACCC` (1×2-mm NGG chr8:139745161 TRAPPC9, 1 seed-exact 3-mm, rs558099301 in PAM) are weaker.

## 7. Caveats

- These are sequence-based, ungapped, reference-genome (GRCh38) predictions for SpCas9 NGG/NAG PAMs. They do not measure cellular cleavage, chromatin accessibility, or cell-type effects, and they ignore indels/bulges and non-reference donor variants at off-target sites.
- Empirical methods (GUIDE-seq, CIRCLE-seq, CHANGE-seq, DISCOVER-seq, amplicon sequencing of nominated sites) are needed to confirm off-target activity in the actual hiPSC/hiPSC-CM donor background. For prime editing, the pegRNA nick and the ngRNA nick have different consequences, and off-target editing also depends on RT-template homology.
- NAG PAMs are included for completeness; NAG sites are generally cleaved less efficiently than NGG.
- 3-mm counts depend on the search method: repo/BLAST counts (word_size 7) undercount 3-mm hits; exhaustive counts are complete for ungapped ≤3 mm.
- Ensembl annotation reflects current Ensembl gene models; "intergenic" means no overlapping gene model in that release.

## 8. Files

- `exhaustive_grch38_scan.c` (the compiled binary is not committed; rebuild with `gcc -O3 -march=native -pthread -o exhaustive_grch38_scan exhaustive_grch38_scan.c`), `screen_new_candidates_grch38.py`, `summarize_offtarget_screen.py`
- `candidate_offtarget_summary.csv` — per-candidate BLAST vs exhaustive vs repo counts, allele mapping, donor overlaps
- `offtarget_hits_detailed.tsv` — all hits ≤3 mm NGG/NAG with `source` = both / blast_only / exhaustive_only and Ensembl genes for annotated regions
- `metadata_screen.json` — versions, flags, reference, SHA-256 of inputs, runtime
- `raw/` — `blastn_short_raw.tsv.gz` (gzip-compressed 27.4 MB raw `blastn-short` output; uncompressed SHA-256 `94bb8e3af01cd3fee1501e0422f4c71d6620ae303ec362379401f7a8e7f74348`), `exhaustive_hits.tsv`, `spacers_27.txt`, `ensembl_gene_overlap.json`
