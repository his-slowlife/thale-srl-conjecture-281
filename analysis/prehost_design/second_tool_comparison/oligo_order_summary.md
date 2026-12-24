# Prime-Editing Oligo Order Summary (Pre-Host Editing Core Decision Sheet)

**Target locus:** GRCh38 `chr16:4206300–4207200`, `rs58255304` (`NC_000016.10:g.4206759del`, `TCCCCC` homopolymer at `4206754–4206759`), reciprocal edits `INS→DEL` (5-C→4-C) and `DEL→INS` (4-C→5-C).  
**Status:** **Computational ranking only.** No cellular editing efficiency, indel/byproduct profiling, or cellular off-target safety assay (GUIDE-seq / CHANGE-seq / targeted amplicon) has been performed. Do not order RTT oligos before completing the mandatory donor hiPSC genotyping/phasing gate below.

---

## 1. Recommended epegRNA Mini-Panel (Top 2 Competing Spacers + 1 Backup)

Use **epegRNA 3′ structural motifs** (`tevopreQ1` or `mpknot`) and titrate **short RTT lengths (13–24 nt)** from [`short_rtt_inventory.csv`](short_rtt_inventory.csv) (495 rows; PBS `{10, 12, 13, 14, 15}` nt) alongside the **30 nt** repository comparator.

| Priority | Genomic Spacer (5′→3′) | PRIDICT2.0 K562 Best (`INS→DEL` / `DEL→INS`) | PRIDICT2.0 HEK293T Best (`INS→DEL` / `DEL→INS`) | Recommended Short-RTT Window | GRCh38 Exhaustive Off-Target Flags (NGG ≤2 mm or seed-exact 3 mm) |
|---|---|---:|---:|---|---|
| **Lead A (K562 #1)** | `AGCCCGAGGAGGGACATCAG` | **17.65** (PBS 15, RTT 13) / **34.75** (PBS 10, RTT 14) | 67.67 (PBS 10, RTT 17) / 67.56 (PBS 10, RTT 17) | **13–21 nt** (+ 30 nt comparator) | 0 NGG ≤2 mm; **1 seed-exact 3-mm**: `chr13:59128596` (+, TGG, `ENSG00000288015` lncRNA) |
| **Lead B (HEK293T #1)** | `GGAGCCCGAGGAGGGACATC` | 15.57 (PBS 13, RTT 18) / 32.57 (PBS 12, RTT 16) | **77.18** (PBS 15, RTT 18–19) / **74.50** (PBS 15, RTT 16–19) | **13–24 nt** (+ 30 nt comparator) | **0 seed-exact NGG**; 2 non-seed 2-mm NGG: `chr3:123378569` (`ADCY5`), `chr4:10064132` (`SLC2A9-AS1`) |
| **Backup (Top-3 K562)** | `GAGCCCGAGGAGGGACATCA` | 14.86 (PBS 14, RTT 17) / 31.92 (PBS 14, RTT 15) | 73.55 (PBS 15, RTT 18) / 68.70 (PBS 15, RTT 18) | **13–23 nt** (+ 30 nt comparator) | 1 2-mm NGG: `chr11:36114255` (`LDLRAD3`); 1 seed-exact 3-mm: `chr7:128240999` (`ENSG00000289434`) |

*Full per-PBS/RTT table and sequences:* [`short_rtt_inventory.csv`](short_rtt_inventory.csv) and [`report.md`](report.md).

---

## 2. Recommended Paired PE3 / PE3b Nicking sgRNAs (Exhaustive GRCh38 Screened)

All candidates below were screened by both GRCh38 BLAST and exhaustive ≤3-mm NGG/NAG scan in [`offtarget_new_candidates/report.md`](offtarget_new_candidates/report.md):

| Direction | Nicking Strategy | ngRNA Spacer (5′→3′) | Nick Offset | Common Donor SNP Overlap | Exhaustive GRCh38 Off-Target Profile |
|---|---|---|---:|---|---|
| **`DEL→INS`** (preferred) | **PE3b** (allele-specific) | `TCCCCCTGATGTCCCTCCTC` | +9 nt | **None** (`rs76859811`-free) | **0 NGG ≤2 mm; 0 seed-exact 3-mm** |
| **`INS→DEL` / both** (primary) | **PE3** | `ACTCTGTATTCAATTCCTCC` | +70 nt | **None** | 0 NGG ≤2 mm; 1 seed-exact 3-mm (`chrX:12922423`, `TLR8`) |
| **`INS→DEL` / both** (backup) | **PE3** | `CCCCTACACACAAGACTTCC` | −92 / −93 nt | **None** | 0 NGG ≤2 mm; 1 seed-exact 3-mm (`chr11:128039798`, intergenic) |

**Explicitly AVOID ordering:**
- `GACTCTGTATTCAATTCCTC` (PE3 +69 nt): carries a **2-mm seed-exact NGG hit** at `chr3:59383593`.
- `CCTCCCCTGATGTCCCTCCT` (PE3b): carries a **1-mm NGG hit** in `KIRREL3` and overlaps `rs76859811`.
- `CCCTACACACAAGACTTCCA` (PE3): carries an exhaustive-only **2-mm NGG hit** at `chr9:114030585` (`ZNF618`, missed by BLAST `word_size=7`).

---

## 3. Mandatory Pre-Order Donor Genotyping & Phasing Gate (UNRUN)

1. **`rs58255304` + `rs76859811` phasing:** **495/495 (100%)** of short-RTT candidates in `short_rtt_inventory.csv` span `rs76859811` (`chr16:4206753`, C/A, max MAF **15.74%**, 1 bp from `TCCCCC`). Sanger or long-read amplicon phasing across `chr16:4,204,450–4,207,350` on the actual host hiPSC donor lines is **mandatory** before synthesizing RTT oligos so the RTT matches the donor haplotype.
2. **RNA assay primer SNP overlaps:** Verify donor genotypes (or redesign) at primer-overlap positions flagged in [`../../donor_haplotype_screening/donor_haplotype_report.md`](../../donor_haplotype_screening/donor_haplotype_report.md), including amplicons `Od0e787fb83f703a9` and `Oc37c768fd971b824` (`rs2052326764`, `rs9932288`, `rs527672233`, `rs146761878`).
3. **Post-editing QC:** Confirm on-target zygosity, absence of unintended indels/large deletions, and empirical off-target screening (GUIDE-seq / CHANGE-seq / targeted deep amplicon sequencing at flagged loci above) before proceeding to differentiation.

---

## 4. Licensing Firewall (Academic Lab vs Commercial CRO)

> **CRITICAL — Read before forwarding designs to an external CRO:**
> - **PRIDICT2.0** (`uzh-dqbm-cmi/PRIDICT2`, commit `c133c35`): **MIT License** — safe for both academic laboratories and commercial CROs.
> - **PrimeDesign** (`pinellolab/PrimeDesign`, commit `e4fdb31`): **Dual license — AGPL-3.0 for academic / non-commercial research; commercial / for-profit use requires a separate MIT/MGH commercial license.**
> - **Operational rule:** Academic / non-commercial host laboratories may use this entire package freely under its respective licenses. **Do NOT forward PrimeDesign-generated ngRNA/pegRNA outputs** (or AlphaFold Server outputs, which carry separate non-commercial Output Terms) **to a commercial CRO** without first confirming commercial licensing; restrict commercial-CRO transfers to MIT-licensed repository scripts and PRIDICT2.0 outputs.
