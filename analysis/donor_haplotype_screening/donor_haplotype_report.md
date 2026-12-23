# Donor Haplotype, Local LD, and Assay/pegRNA Variant-Overlap Screening

**Status:** computational public-reference screen (`public_reference_haplotype_and_ld_screen_no_donor_genotyping_performed`), queried **2026-12-21** against Ensembl REST API (GRCh38, 1000 Genomes Phase 3, gnomAD). **No donor hiPSC line has been genotyped here.**

**Reproduction script:** [`screen_donor_haplotypes.py`](screen_donor_haplotypes.py) (not rerun in CI because it queries the live Ensembl REST API; committed outputs are hash-checked in `analysis/consistency_tests.py`).

## 1. Key findings for host donor screening

Across `chr16:4,204,000–4,207,500` (GRCh38), Ensembl lists **1,742** variants, of which **168** overlap either the 140-bp editing window around `rs58255304` (`4206690–4206830`, containing all 10 unique passing pegRNA spacers) or the contiguously mapped RNA primer binding sites (`oligo_query_manifest.csv`). Of these, **12 variants have max population MAF ≥ 1%** in gnomAD or 1000 Genomes (full table: [`common_variants_maf_ge_1pct.csv`](common_variants_maf_ge_1pct.csv); all 168 overlapping variants: [`overlapping_variants_all.csv`](overlapping_variants_all.csv)).

### Common variants (MAF ≥ 1%) affecting selected primers or the editing window

| Variant | GRCh38 pos | Alleles | Max MAF (gnomAD/1000G) | Overlaps | Practical implication for host donor QC |
|---|---:|---|---:|---|---|
| `rs58255304` | 4,206,755–4,206,759 | CCCCC/CCC/CCCC | 0.4988 | Target edit site & passing spacers | Primary target frameshift; select one INS/INS and one DEL/DEL donor line |
| `rs76859811` | 4,206,753 | C/A | 0.1574 | Editing window (**1 bp from TC anchor**) | Directly adjacent to target edit; check donor genotype before ordering pegRNAs |
| `rs13334805` | 4,206,704 | G/A | 0.4918 | Editing window (51 bp from target) | Check donor genotype across pegRNA RTT/nicking-sgRNA footprint |
| `rs2052326764` | 4,206,917 | 148-bp repeat/indel | 0.4881 | **Selected dPCR left primer** (`Od0e787fb83f703a9`, `dpcr_rank_17` & `short_upstream_bypass`) | High-frequency structural/repeat variant in the acidic repeat exon; verify donor sequence across primer binding site |
| `rs9932288` | 4,207,029 | C/A/G/T | 0.0657 | **Selected dPCR left primer** (`Od0e787fb83f703a9`) | Confirm donor is reference-matched at primer site or select an alternative architecture |
| `rs527672233` | 4,207,040 | C/T | 0.0101 | **Selected dPCR left primer** (`Od0e787fb83f703a9`) | Confirm donor is reference-matched at primer site |
| `rs146761878` | 4,204,549 | T/C | 0.0373 | **Selected common right/RT primer** (`Oc37c768fd971b824`, shared by dPCR & RNA-seq) | Confirm donor is reference-matched at downstream RT/reverse primer site |
| `rs558099301` | 4,206,794 | C/T | 0.0104 | `short_full_exon_DEL` left primer & spacer `GACCCTGGATATGAAGGCAG` | Check donor genotype before using this spacer or short-route primer |
| `rs9924822` | 4,207,285 | T/A/C | 0.4982 | Candidate RNA-seq left primers (`rank_13`, `rank_14`; **not** `rank_1`) | In near-perfect LD with `rs58255304` (`r² = 0.988–1.000`); avoid primer architectures overlapping this site |
| `rs9922726` | 4,207,280 | A/C | 0.5000 | Candidate RNA-seq left primers (`rank_7/8/24/28`; **not** `rank_1`) | Avoid primer architectures overlapping this site |
| `rs186123843` | 4,204,546 | G/A | 0.0192 | Candidate targeted RNA-seq right primers (`rank_15/16/23/24/25/26`; **not** the selected common right/RT primer) | Check donor genotype if one of these candidate right primers is used |
| `rs60969882` | 4,207,221 | A/G | 0.0164 | Candidate targeted RNA-seq left primers (`rank_9/10/11/12/25/26/29/30`; **not** `rank_1`) | Check donor genotype if one of these candidate left primers is used |

## 2. Local LD structure around `rs58255304` (1000 Genomes Phase 3)

Full table (`r² ≥ 0.5`, ±25 kb): [`rs58255304_ld_1000g_r2_ge_05.csv`](rs58255304_ld_1000g_r2_ge_05.csv).

- Variants with `r² ≥ 0.5`: **EUR: 43**, **AFR: 8**, **EAS: 47**, **SAS: 47**, **AMR: 45**.
- The Suhre et al. plasma-peptide tag variant `rs9924822` is in near-perfect LD with `rs58255304` across all five superpopulations: **AFR `r² = 0.9956`**, **AMR `1.0000`**, **EAS `0.9955`**, **EUR `0.9881`**, **SAS `1.0000`** (`D' = 0.9960–1.0000`). This reinforces why genetic association studies cannot separate `rs58255304` from linked cis variants and why reciprocal isogenic editing is required.

## 3. Public reference hiPSC line screening checklist

Full table: [`public_ipsc_line_screening_checklist.csv`](public_ipsc_line_screening_checklist.csv).

**Zero** public reference hiPSC lines (KOLF2.1J, WTC-11, PGP1, H1/H9, HipSci panel) have a verified `rs58255304` genotype directly retrieved in this screen; raw WGS VCFs for those lines were not queried here and no genotype is inferred or guessed. Before committing donor lines, the host laboratory must perform **Sanger or long-read amplicon phasing** across `chr16:4,204,450–4,207,350` to confirm:
1. One homozygous `INS/INS` (`CCCCC`) donor background and one homozygous `DEL/DEL` (`CCCC`) donor background;
2. Absence of mismatches at `rs76859811` and across the selected pegRNA spacer/PAM/PBS/RTT footprint;
3. Absence of mismatches at the selected dPCR / targeted-RNA-seq primer and probe binding sites (especially `rs2052326764`, `rs9932288`, `rs146761878`).
