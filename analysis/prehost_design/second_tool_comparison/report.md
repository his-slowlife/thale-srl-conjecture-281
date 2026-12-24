# Independent Second-Tool Comparison for SRL (`rs58255304`) Prime-Editing pegRNAs

**Date:** 2026-12-24 (Asia/Saigon, UTC+7)  
**Source repository (read-only when run):** `his-slowlife/thale-srl-conjecture-281` (HEAD `6cbdf93`)  
**Locus & edit:** GRCh38 `chr16:4206300–4207200` (901 nt), `rs58255304` (`NC_000016.10:g.4206759del`, homopolymer `TCCCCC` at `4206754–4206759`), evaluated in both reciprocal edit directions: `INS_reference_to_DEL` (5-C → 4-C) and `DEL_to_INS_reference` (4-C → 5-C).  
**Status:** Computational pre-host cross-check only. **In-silico design/efficiency predictions are NOT cellular editing-efficiency, byproduct, or off-target safety measurements.**


> **Repository note (24 December 2026).** This report was written before the follow-up GRCh38 off-target screen of the new PrimeDesign PE3/PE3b ngRNAs and the four distant PrimeDesign spacers. That screen (repo-parameter `blastn-short` plus an exhaustive ungapped scan of all 195 GRCh38 no-alt sequences) is reported in [`offtarget_new_candidates/report.md`](offtarget_new_candidates/report.md) and supersedes the statements below that those sequences were "not yet" screened. Two further statements below are corrected there: the PE3 ngRNA `GACTCTGTATTCAATTCCTC` (+69 nt) has a 2-mismatch seed-exact NGG hit at `chr3:59383593` and should be avoided, and `CCCTACACACAAGACTTCCA` has a 2-mismatch NGG hit at `chr9:114030585` that `word_size=7` BLAST missed. Raw tool outputs are committed gzip-compressed under `raw_outputs/`; see the directory notes at the end of this file. All results remain computational predictions only.

---

## Краткое резюме (RU)

Последняя незакрытая вычислительная проверка из `analysis/prehost_design/README.md` и `protocol/study.yml:240` выполнена с использованием **двух независимых опубликованных инструментов** на залоченной последовательности `chr16:4206300–4207200`:
1. **PrimeDesign** (`pinellolab/PrimeDesign`, commit `e4fdb31`, *Nature Communications* 2021; двойная лицензия AGPL-3.0 для некоммерческих исследований / коммерческая лицензия MIT–MGH) — независимый перебор pegRNA, аннотация разрушения PAM и подбор nicking sgRNA (PE3/PE3b).
2. **PRIDICT2.0** (`uzh-dqbm-cmi/PRIDICT2`, commit `c133c35`, *Nature Biotechnology* 2023/2024; лицензия **MIT**) — опубликованный 5-fold ансамбль глубоких нейросетей (модели HEK293T и K562) для предсказания эффективности редактирования pegRNA.

### Главные выводы
1. **100% совпадение по обнаружению спейсеров (3 из 3 инструментов):** в направлении `INS_reference_to_DEL` наш скрипт, PrimeDesign (по умолчанию) и PRIDICT2.0 независимо находят **одни и те же 10 спейсеров SpCas9 NGG** (10/10); в направлении `DEL_to_INS_reference` — **одни и те же 9 спейсеров** (9/9; 10-й спейсер `GCCCGAGGAGGGACATCAGG` исчезает, поскольку его PAM `GGG` разрушается самой делецией — PrimeDesign явно помечает его `PAM_disrupted`). В расширенной сетке (RTT до 50 nt) PrimeDesign совпадает со всеми 87/87 и 78/78 парами (spacer, PBS, RTT) нашего инвентаря и добавляет 4 удалённых спейсера (>30 nt от ника, без офф-таргет скрининга GRCh38).
2. **Сильное согласие по лиду `AGCCCGAGGAGGGACATCAG` в модели PRIDICT2.0 K562 и появление сильной альтернативы `GGAGCCCGAGGAGGGACATC` в модели HEK293T:**
   - В модели **PRIDICT2.0 K562** наш текущий лид по минимизации офф-таргетов **`AGCCCGAGGAGGGACATCAG` занимает 1-е место в ОБОИХ направлениях**: `INS→DEL` score **17.65** (#1/1,530, 90.9-й перцентиль; PBS=15, RTT=13) и `DEL→INS` score **34.75** (#1/1,377, 96.2-й перцентиль; PBS=10, RTT=14). Корреляция Спирмена между `-algorithmic_screen_rank` репо и K562-оценкой высока и статистически значима: по спейсерам ρ = **+0.7576** (p = 0.0111) для `INS→DEL` и ρ = **+0.9167** (p = 0.0005) для `DEL→INS`.
   - В модели **PRIDICT2.0 HEK293T** 1-е место в обоих направлениях занимает соседний минус-спейсер **`GGAGCCCGAGGAGGGACATC`** (дистанция 4 nt, PAM `AGG`; `INS→DEL` score **77.18**, #1/1,530, PBS=15, RTT=18; `DEL→INS` score **74.50**, #1/1,377, PBS=15, RTT=16). По уже выполненному в репо GRCh38 BLAST-скринингу он имеет **0 seed-exact NGG офф-таргетов** (`ot_ngg_seed0_mm_le3 = 0`, в отличие от `AGCCCGAGGAGGGACATCAG` с попаданием `chr13:59128596 (+, NGG, mm=3, seed_mm=0)`), но 2 не-seed-exact попадания с 2 заменами (`chr3:123378569`, `chr4:10064132`). Лучший HEK-балл на спейсер не коррелирует с эвристическим рангом репо (ρ = −0.21 / −0.20), поскольку HEK-модель также высоко оценивает дальние плюс-спейсеры (`CCTACCCTGGGCAACAATGA`, 73.57), которым K562 ставит провальные баллы (1.78).
   - **Практическая рекомендация для хост-лаборатории:** включить в первичный лабораторный скрининг (мини-панель epegRNA) **оба** минус-спейсера — **`AGCCCGAGGAGGGACATCAG`** (лид K562 + минимум NGG ≤2mm офф-таргетов) и **`GGAGCCCGAGGAGGGACATC`** (лид HEK293T + 0 seed-exact NGG офф-таргетов), плюс резервный **`GAGCCCGAGGAGGGACATCA`** (в топ-3 K562 и топ-3 HEK для `INS→DEL`).
3. **Критически важный вывод по длине RTT:** наш генератор `build_editing_inventory.py` перебирал только длинные RTT **{30, 40, 50} nt**, тогда как PRIDICT2.0 для кластера ближних минус-спейсеров (дистанция 2–4 nt) устойчиво отдаёт пик эффективности на **коротких RTT 13–21 nt** (post-edit homology overhang 11–16 nt). Поэтому при заказе синтеза хост-лаборатории следует титровать **RTT 13–20 nt** наряду с 30 nt (и использовать epegRNA `tevopreQ1`/`mpknot`).
4. **Донорские варианты и PE3/PE3b nicking-гиды:**
   - RTT всех топовых минус-pegRNA перекрывает частый SNP **`rs76859811`** (`chr16:4206753`, C/A, max MAF **15.74%**, в 1 п.н. от `TCCCCC`) — генотипирование и фазировка реальной донорской линии hiPSC обязательны до синтеза RTT.
   - PrimeDesign подобрал PE3b-nonseed ngRNA `TCCCCcTGATGTCCCTCCTC` (+9 nt, без перекрытия частых нецелевых SNP в `DEL→INS`) и PE3 ngRNA в позициях +69/+70 nt (`GACTCTGTATTCAATTCCTC`, `ACTCTGTATTCAATTCCTCC`) и −65..−93 nt без перекрытия частых SNP; кандидаты на +31/+32/+47 nt перекрывают `rs558099301` (MAF 1.04%), а на −53..−55 nt — `rs13334805` (MAF 49.18%). **Внимание:** для новых ngRNA полногеномный GRCh38 BLAST офф-таргет скрининг ещё **не проводился**.
5. **Устойчивость к выравниванию гомополимера:** перенос позиции делеции с правовыровненной HGVS `chr16:4206759` на левовыровненную `chr16:4206755` не меняет лидеров PRIDICT2.0 ни в HEK293T (`GGAGCCCGAGGAGGGACATC`: 77.18 vs 76.20), ни в K562 (`AGCCCGAGGAGGGACATCAG`: 17.65 vs 13.48).

---

## 1. Independent Tools, Versions, and Licensing

| Tool | Reference | Repository & Exact Commit | License & Use Restriction | Execution Mode |
|---|---|---|---|---|
| **PrimeDesign** | Hsu et al., *Nat Commun* 12, 1034 (2021) | `pinellolab/PrimeDesign` (`e4fdb31c81cc`) | **Dual license:** AGPL-3.0 free for academic / non-commercial researchers; commercial/for-profit use requires a license from MIT/MGH | CLI `primedesign.py`: (A) default PBS/RTT 10–16 nt + PE3/PE3b ngRNAs (0–120 nt); (B) matched grid PBS `{10,12,15}` × RTT `{10,12,15,20,25,30,40,50}` |
| **PRIDICT2.0** | Mathis et al., *Nat Biotechnol* (2023/2024) | `uzh-dqbm-cmi/PRIDICT2` (`c133c35e2050`) | **MIT License** (permissive) | CLI `pridict2_pegRNA_design.py single --use_5folds` (5-fold ensemble, PyTorch 2.2.2 CPU, HEK293T & K562 models; default PBS 7–15 nt, RT overhang 3–19 nt, `windowsize_max=25`) |

*Technical note on PRIDICT2.0 U6 convention:* PRIDICT2.0 replaces the 5′-most base of `Spacer-Sequence` with `G` for U6 Pol III transcription (e.g., genomic `AGCCCGAGGAGGGACATCAG` is reported as `GGCCCGAGGAGGGACATCAG`). True 20-nt genomic protospacers were extracted directly from `wide_initial_target` via `protospacerlocation_only_initial` and verified base-for-base against `Spacer-Sequence[1:]`.

*Technical note on PRIDICT2.0 `--nicking` flag:* PRIDICT2.0's optional `--nicking` DeepSpCas9 module requires legacy TensorFlow 2.13 and was not enabled; PE3/PE3b nicking sgRNA enumeration was instead performed by PrimeDesign.

---

## 2. Candidate Discovery & Exact Overlap

| Metric | `INS_reference_to_DEL` (5-C → 4-C) | `DEL_to_INS_reference` (4-C → 5-C) |
|---|---:|---:|
| Repo (`6cbdf93`) passed pegRNAs / unique spacers | 87 / **10** | 78 / **9** |
| PrimeDesign (default PBS/RTT 10–16) pegRNAs / spacers / ngRNAs | 954 / **10** / 200 | 792 / **9** / 180 |
| PrimeDesign (matched grid PBS 10,12,15; RTT 10..50) pegRNAs / spacers | 204 / **14** | 177 / **13** |
| PRIDICT2.0 (5-fold) scored pegRNAs / unique spacers | 1,530 / **10** | 1,377 / **9** |
| **Spacer overlap: Repo vs PrimeDesign (default)** | **10 / 10 (100%)** | **9 / 9 (100%)** |
| **Spacer overlap: Repo vs PRIDICT2.0** | **10 / 10 (100%)** | **9 / 9 (100%)** |
| Exact `(spacer, PBS, RTT)` overlap: Repo vs PrimeDesign (matched) | **87 / 87 (100%)** | **78 / 78 (100%)** |
| Exact `(spacer, PBS, RTT)` overlap: Repo vs PRIDICT2.0 | 18 / 87 | 21 / 78 |
| Top-3 spacer overlap: Repo vs PRIDICT2.0 (K562 / HEK293T) | 2/3 (`AGCCCG…`, `GAGCCC…`) / 1/3 (`GAGCCC…`) | 3/3 (`AGCCCG…`, `GAGCCC…`, `GGAGCC…`) / 1/3 (`GGAGCC…`) |
| Top-5 spacer overlap: Repo vs PRIDICT2.0 (K562 / HEK293T) | 4/5 / 2/5 | 5/5 / 2/5 |

*Why exact `(spacer, PBS, RTT)` overlap with PRIDICT2.0 is only 18 and 21 rows:* Repo `build_editing_inventory.py` restricted RTT to `{30, 40, 50}` nt, whereas PRIDICT2.0 caps post-edit RT overhang at 19 nt (so for close nick-to-edit distances of 1–4 nt, PRIDICT2.0's maximum RTT is 21–24 nt, never reaching 30 nt; exact overlap occurs only on more distant spacers with nick-to-edit ≥ 12 nt).

*Four additional distant spacers proposed only by PrimeDesign `matched_grid_run` (RTT up to 50 nt, nick-to-edit > 30 nt):* `AGGGAATTAATTCCTACCCT`, `TAGGGAATTAATTCCTACCC`, `CAGTGAGACCCTGGATATGA` (overlaps `rs558099301`, MAF 1.04%), and `GTCCATGGGCAGTGAGACCC`. **Genome-wide GRCh38 BLAST off-target screening has NOT been run for these four distant spacers.**

---

## 3. Spacer-Level Comparison (All 10 Core Spacers)

### 3A. `INS_reference_to_DEL` (5-C → 4-C, `NC_000016.10:g.4206759del`)

| Genomic Spacer (5′→3′) | PAM | Repo Rank | PD Annot | PRIDICT2 Best HEK (Rank) | Best HEK PBS/RTT | PRIDICT2 Best K562 (Rank) | GRCh38 NGG ≤2mm / Seed-0 (≤3mm) | Non-Target Common Donor SNPs on Spacer |
|---|---|---:|---|---:|---|---:|---:|---|
| `GCCCGAGGAGGGACATCAGG` | GGG | #1 | `PAM_disrupted` | 66.16 (#227) | PBS=15, RTT=15 | 10.25 (#121) | 1 / 0 | none |
| **`AGCCCGAGGAGGGACATCAG`** | GGG | #10 | `PAM_intact` | 67.67 (#174) | PBS=10, RTT=13 | **17.65 (#1)** | **0 / 1** (`chr13:59128596`) | none |
| `GAGCCCGAGGAGGGACATCA` | GGG | #19 | `PAM_intact` | 73.55 (#38) | PBS=15, RTT=17 | 14.86 (#9) | 1 / 1 | none |
| **`GGAGCCCGAGGAGGGACATC`** | AGG | #28 | `PAM_intact` | **77.18 (#1)** | PBS=15, RTT=18 | 15.57 (#6) | **2 / 0** | none |
| `AAGGCAGAGGAGCCCGAGGA` | GGG | #37 | `PAM_intact` | 64.57 (#291) | PBS=12, RTT=26 | 12.24 (#49) | 4 / 2 | none |
| `GAAGGCAGAGGAGCCCGAGG` | AGG | #46 | `PAM_intact` | 62.46 (#391) | PBS=14, RTT=27 | 10.60 (#100) | 4 (incl. 1mm) / 5 | none |
| `TATGAAGGCAGAGGAGCCCG` | AGG | #55 | `PAM_intact` | 71.88 (#69) | PBS=14, RTT=32 | 4.44 (#682) | 2 / 2 | none |
| `CTACCCTGGGCAACAATGAT` | GGG | #64 | `PAM_intact` | 72.58 (#55) | PBS=14, RTT=38 | 1.51 (#1053) | 3 / 3 | none |
| `CCTACCCTGGGCAACAATGA` | TGG | #73 | `PAM_intact` | 73.57 (#37) | PBS=13, RTT=39 | 1.78 (#1014) | 1 (incl. 1mm) / 1 | none |
| `GACCCTGGATATGAAGGCAG` | AGG | #82 | `PAM_intact` | 68.09 (#166) | PBS=15, RTT=41 | 2.60 (#921) | 3 / 0 | `rs558099301` (MAF 1.04%) |

### 3B. `DEL_to_INS_reference` (4-C → 5-C)

| Genomic Spacer (5′→3′) | PAM | Repo Rank | PD Annot | PRIDICT2 Best HEK (Rank) | Best HEK PBS/RTT | PRIDICT2 Best K562 (Rank) | GRCh38 NGG ≤2mm / Seed-0 (≤3mm) | Non-Target Common Donor SNPs on Spacer |
|---|---|---:|---|---:|---|---:|---:|---|
| **`AGCCCGAGGAGGGACATCAG`** | GGG | #1 | `PAM_intact` | 67.56 (#129) | PBS=10, RTT=14 | **34.75 (#1)** | **0 / 1** (`chr13:59128596`) | none |
| `GAGCCCGAGGAGGGACATCA` | GGG | #10 | `PAM_intact` | 68.70 (#102) | PBS=15, RTT=15 | 31.92 (#15) | 1 / 1 | none |
| **`GGAGCCCGAGGAGGGACATC`** | AGG | #19 | `PAM_intact` | **74.50 (#1)** | PBS=15, RTT=16 | 32.57 (#11) | **2 / 0** | none |
| `AAGGCAGAGGAGCCCGAGGA` | GGG | #28 | `PAM_intact` | 64.97 (#227) | PBS=12, RTT=27 | 22.98 (#204) | 4 / 2 | none |
| `GAAGGCAGAGGAGCCCGAGG` | AGG | #37 | `PAM_intact` | 62.23 (#355) | PBS=14, RTT=30 | 21.21 (#277) | 4 (incl. 1mm) / 5 | none |
| `TATGAAGGCAGAGGAGCCCG` | AGG | #46 | `PAM_intact` | 72.88 (#13) | PBS=14, RTT=32 | 16.21 (#514) | 2 / 2 | none |
| `CTACCCTGGGCAACAATGAT` | GGG | #55 | `PAM_intact` | 72.30 (#26) | PBS=14, RTT=30 | 9.22 (#818) | 3 / 3 | none |
| `CCTACCCTGGGCAACAATGA` | TGG | #64 | `PAM_intact` | 73.15 (#9) | PBS=13, RTT=31 | 9.80 (#795) | 1 (incl. 1mm) / 1 | none |
| `GACCCTGGATATGAAGGCAG` | AGG | #73 | `PAM_intact` | 67.63 (#128) | PBS=15, RTT=42 | 9.86 (#792) | 3 / 0 | `rs558099301` (MAF 1.04%) |

---

## 4. Rank Correlations (Repo Heuristic vs PRIDICT2.0)

Positive correlation means higher-ranked repo candidates (smaller `algorithmic_screen_rank`, i.e., larger `-rank`) receive higher PRIDICT2.0 efficiency scores.

| Comparison | Direction | n | Spearman ρ (p-value) | Pearson r (p-value) |
|---|---|---:|---:|---:|
| `-repo_best_rank` vs PRIDICT2 Best K562 (spacer-level) | `INS→DEL` | 10 | **+0.7576** (0.0111) | **+0.8452** (0.0021) |
| `-repo_best_rank` vs PRIDICT2 Best K562 (spacer-level) | `DEL→INS` | 9 | **+0.9167** (0.0005) | **+0.9673** (<0.0001) |
| `-repo_best_rank` vs PRIDICT2 Median HEK (spacer-level) | `INS→DEL` | 10 | +0.6242 (0.0537) | +0.5911 (0.0719) |
| `-repo_best_rank` vs PRIDICT2 Median HEK (spacer-level) | `DEL→INS` | 9 | +0.6167 (0.0769) | +0.6014 (0.0867) |
| `-repo_best_rank` vs PRIDICT2 Best HEK (spacer-level) | `INS→DEL` | 10 | −0.2121 (0.5563) | −0.1405 (0.6986) |
| `-repo_best_rank` vs PRIDICT2 Best HEK (spacer-level) | `DEL→INS` | 9 | −0.2000 (0.6059) | −0.1873 (0.6294) |
| Exact `(spacer, PBS, RTT)` `-rank` vs PRIDICT2 K562 | `INS→DEL` / `DEL→INS` | 18 / 21 | **+0.7296** (0.0006) / **+0.6753** (0.0008) | **+0.8271** / **+0.8054** |
| Exact `(spacer, PBS, RTT)` `-rank` vs PRIDICT2 HEK | `INS→DEL` / `DEL→INS` | 18 / 21 | +0.0320 (0.90) / +0.2247 (0.33) | +0.0938 / +0.3357 |
| PRIDICT2 HEK vs K562 (all scored rows) | `INS→DEL` / `DEL→INS` | 1,530 / 1,377 | +0.5833 / +0.6695 | +0.5399 / +0.6374 |

---

## 5. Donor Common Variant Overlaps & PE3/PE3b ngRNA Findings

1. **RTT overlap with `rs76859811` (`chr16:4206753`, C/A, max MAF 15.74%):** Every top-5 PRIDICT2.0 pegRNA (both HEK293T and K562, both directions) on `AGCCCGAGGAGGGACATCAG` and `GGAGCCCGAGGAGGGACATC` has a **variant-free PBS** (0 non-target common SNPs) but an **RTT that spans `rs76859811`** (located 1 bp upstream of `TCCCCC`). Donor hiPSC Sanger/long-read genotyping and phasing at `rs76859811` + `rs58255304` are mandatory before oligo synthesis so the RTT matches the donor haplotype.
2. **PrimeDesign PE3 / PE3b nicking sgRNAs for lead spacer `AGCCCGAGGAGGGACATCAG`** (full list in `primedesign_lead_ngrnas.csv`):
   - **PE3b-nonseed (+9 nt, `DEL→INS` only):** `TCCCCcTGATGTCCCTCCTC` (PAM `GGG`, `4206754–4206773 (+)`) — **0 non-target common donor SNPs**; *off-target BLAST not yet run*. (The +8 nt PE3b-nonseed guide and both `INS→DEL` PE3b-nonseed guides overlap `rs76859811`, MAF 15.74%.)
   - **Clean-window PE3 candidates (+69/+70 nt, both directions):** `GACTCTGTATTCAATTCCTC` (PAM `CGG`, +69 nt) and `ACTCTGTATTCAATTCCTCC` (PAM `GGG`, +70 nt) — **0 common donor SNPs** and in the classic +40 to +90 nt PE3 window; *off-target BLAST not yet run*.
   - **Upstream PE3 candidates (−65 to −93 nt, both directions):** e.g., `GAATGCAGCTGCCCAAGGGA` (−68/−67 nt), `AGGGAGAATGCAGCTGCCCA` (−73/−72 nt) — **0 common donor SNPs**; *off-target BLAST not yet run*.
   - **Avoid without donor genotyping:** PE3 guides at +31/+32/+47 nt overlap `rs558099301` (`4206794`, MAF 1.04%); guides at −53/−54/−55 nt overlap `rs13334805` (`4206704`, MAF 49.18%).
3. **Homopolymer alignment sensitivity (`4206759` right-aligned vs `4206755` left-aligned, `INS→DEL`):** Top PRIDICT2.0 spacers are invariant (`GGAGCCCGAGGAGGGACATC` remains #1 HEK at 76.20 vs 77.18; `AGCCCGAGGAGGGACATCAG` remains #1 K562 at 13.48 vs 17.65). Left-alignment exposes 2 additional spacers (`CGAGGAGGGACATCAGGGGG`, `GAGGAGGGACATCAGGGGGA`, not off-target screened) and drops `GACCCTGGATATGAAGGCAG`.

---

## 6. Concrete Takeaways for `study.yml:240` & `analysis/prehost_design/README.md`

- The computational item *"independent prime-editing design tool comparison"* can now be moved from *"not yet performed"* to *"completed computational pre-host check (PrimeDesign + PRIDICT2.0 5-fold ensemble)"*, while explicitly retaining *"laboratory editing efficiency, byproduct/indel profiling, cellular off-target measurement (e.g., GUIDE-seq / targeted amplicon), and donor hiPSC genotyping/phasing"* as unperformed wet-lab requirements.
- Host-lab pilot synthesis should evaluate a **2-spacer (or 3-spacer) epegRNA mini-panel** combining:
  1. `AGCCCGAGGAGGGACATCAG` (PRIDICT2.0 K562 #1 in both directions; lowest GRCh38 NGG ≤2mm off-targets [0], with explicit `chr13:59128596` seed-exact 3-mm caveat),
  2. `GGAGCCCGAGGAGGGACATC` (PRIDICT2.0 HEK293T #1 in both directions; 0 seed-exact NGG off-targets, 2 non-seed 2-mm NGG hits),
  3. optionally `GAGCCCGAGGAGGGACATCA` (top-3 K562 in both directions),
  with **shorter RTT lengths (13–20 nt)** tested alongside 30 nt, epegRNA 3′ `tevopreQ1`/`mpknot` motifs, and GRCh38 off-target screening of any selected PE3/PE3b ngRNA before ordering.

---

## 7. Explicit Limitations

1. **In-silico models only:** PRIDICT2.0 was trained on HEK293T and K562 libraries (PE2-NGG / PEmax); human iPSC-derived cardiomyocytes (hiPSC-CMs) and undifferentiated hiPSCs differ in chromatin accessibility, DNA mismatch repair (MMR), and prime-editor delivery, so predicted scores cannot substitute for empirical editing and purity measurements.
2. **Off-target screening scope:** Only the 10 core spacers from `editing_spacer_offtargets.csv` have GRCh38 BLAST off-target screens. The 4 distant PrimeDesign matched-grid spacers, the 2 left-aligned homopolymer spacers, and all newly proposed PrimeDesign PE3/PE3b ngRNAs (except `CCTACCCTGGGCAACAATGA` and `CTACCCTGGGCAACAATGAT`) have **not** yet undergone GRCh38 BLAST off-target screening.
3. **No cellular safety claim:** Neither `AGCCCGAGGAGGGACATCAG` (carries seed-exact 3-mm NGG hit `chr13:59128596`) nor `GGAGCCCGAGGAGGGACATC` (carries two 2-mm NGG hits) should be called a "safe" or "clean" pegRNA prior to cellular validation.
4. **License note:** PRIDICT2.0 is MIT-licensed; PrimeDesign is AGPL-3.0 for academic/non-commercial research and requires a commercial license for for-profit use.

---

## 8. Files in this directory

- `run_independent_tools.py` — reproducible runner for PrimeDesign and PRIDICT2.0
- `analyze_comparison.py` — comparison, correlation, and donor-variant overlap script
- `build_provenance.py` & `environment_and_provenance.json` — exact versions, commits, licenses, inputs, and SHA-256 hashes
- `comparison_summary.json`, `spacer_level_comparison.csv`, `top_pegrna_consensus.csv`, `primedesign_lead_ngrnas.csv` — structured comparison outputs
- `raw_outputs/primedesign/` & `raw_outputs/pridict2/` — unmodified raw CSV/log outputs from both tools
- `report.md` — this report

## 7. Short-RTT (13–24 nt) Inventory & Donor-Compatibility Checklist

Compiled reproducibly from the committed PRIDICT2.0 raw outputs (`raw_outputs/pridict2/*.csv.gz`), exhaustive GRCh38 off-target table (`offtarget_new_candidates/candidate_offtarget_summary.csv`), and lead PrimeDesign ngRNAs via [`build_short_rtt_inventory.py`](build_short_rtt_inventory.py) → [`short_rtt_inventory.csv`](short_rtt_inventory.csv) (**495 rows**; PBS `{10, 12, 13, 14, 15}` nt, RTT `13–24` nt, top 3 consensus spacers, both directions plus left-aligned homopolymer sensitivity).

| Direction | Genomic Spacer (5′→3′) | Rows (RTT range) | Best PRIDICT2.0 HEK293T (PBS, RTT) | Best PRIDICT2.0 K562 (PBS, RTT) | `rs76859811` Overlap (`chr16:4206753`) | Notable GRCh38 Off-Targets (NGG ≤2 mm or seed-exact 3 mm) |
|---|---|---|---:|---:|---|---|
| `INS→DEL` (right-aligned) | `AGCCCGAGGAGGGACATCAG` | 45 (`13–21`) | **67.669** (`10, 17`) | **17.645** (`15, 13`) | 45/45 (100%) | 0 NGG ≤2 mm; 1 seed-exact 3 mm: `chr13:59128596` (`ENSG00000288015`) |
| `INS→DEL` (right-aligned) | `GGAGCCCGAGGAGGGACATC` | 55 (`13–23`) | **77.177** (`15, 19`) | **15.569** (`13, 18`) | 55/55 (100%) | 2 non-seed 2 mm: `chr3:123378569` (`ADCY5`), `chr4:10064132` (`SLC2A9-AS1`); 0 seed-exact |
| `INS→DEL` (right-aligned) | `GAGCCCGAGGAGGGACATCA` | 50 (`13–22`) | **73.551** (`15, 18`) | **14.861** (`14, 17`) | 50/50 (100%) | 1 2-mm: `chr11:36114255` (`LDLRAD3`); 1 seed-exact 3 mm: `chr7:128240999` (`ENSG00000289434`) |
| `INS→DEL` (left-aligned) | `AGCCCGAGGAGGGACATCAG` | 60 (`13–24`) | **68.371** (`10, 17`) | **13.483** (`15, 16`) | 60/60 (100%) | Same as above |
| `INS→DEL` (left-aligned) | `GGAGCCCGAGGAGGGACATC` | 60 (`13–24`) | **76.203** (`14, 19`) | **12.059** (`13, 18`) | 60/60 (100%) | Same as above |
| `INS→DEL` (left-aligned) | `GAGCCCGAGGAGGGACATCA` | 60 (`13–24`) | **71.801** (`15, 19`) | **11.184** (`14, 17`) | 60/60 (100%) | Same as above |
| `DEL→INS` | `AGCCCGAGGAGGGACATCAG` | 50 (`13–22`) | **67.563** (`10, 17`) | **34.750** (`10, 14`) | 50/50 (100%) | Same as above |
| `DEL→INS` | `GGAGCCCGAGGAGGGACATC` | 60 (`13–24`) | **74.505** (`15, 19`) | **32.567** (`12, 16`) | 60/60 (100%) | Same as above |
| `DEL→INS` | `GAGCCCGAGGAGGGACATCA` | 55 (`13–23`) | **68.703** (`15, 18`) | **31.919** (`14, 15`) | 55/55 (100%) | Same as above |

**Recommended paired PE3 / PE3b ngRNAs (all screened in `offtarget_new_candidates/`):**
- `TCCCCCTGATGTCCCTCCTC` (PE3b; 0 NGG ≤2 mm, 0 seed-exact 3 mm)
- `ACTCTGTATTCAATTCCTCC` (PE3 +56/+57; 0 NGG ≤2 mm, 1 seed-exact 3 mm at `chrX:12922423`, `TLR8`)
- `CCCCTACACACAAGACTTCC` (PE3 −75/−76; 0 NGG ≤2 mm, 1 seed-exact 3 mm at `chr11:128039798`, intergenic)

**Donor-compatibility checklist (UNRUN — mandatory before oligo synthesis):**
1. **Every single short-RTT candidate (`495/495`) spans `rs76859811` (`chr16:4206753`, C/A, MAF 0.1574).** Genotyping and phasing donor hiPSC lines at `rs58255304` and `rs76859811` is **unrun** and mandatory before ordering RTTs.
2. **Assay primer SNP screening is unrun on actual donor lines:** confirm reference-match (or redesign) at `rs2052326764` (`4206917`), `rs9932288` (`4207029`), `rs527672233` (`4207040`), and `rs146761878` (`4204549`) per [`../../donor_haplotype_screening/donor_haplotype_report.md`](../../donor_haplotype_screening/donor_haplotype_report.md).
3. **No wet-lab editing or cellular off-target validation** (GUIDE-seq / CIRCLE-seq / targeted amplicon sequencing) has been run.
