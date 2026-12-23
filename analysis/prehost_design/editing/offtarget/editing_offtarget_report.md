# Genome-Wide GRCh38 pegRNA Off-Target Screen & ViennaRNA Secondary-Structure Triage

**Status:** computational pre-host triage (`computational_offtarget_and_secondary_structure_triage_not_cellular_validation`). Not cellular off-target measurement (e.g., GUIDE-seq / CIRCLE-seq / targeted amplicon sequencing) and not editing-efficiency prediction.

**Reproduction script:** [`analysis/prehost_design/build_editing_offtarget.py`](../../build_editing_offtarget.py) (requires an external local GRCh38 BLAST database + FASTA and `ViennaRNA`; not rerun in CI, outputs hash-checked in `provenance.json` and `analysis/consistency_tests.py`).

## 1. Methods & Reference Build

- **Genome reference:** NCBI `GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz` (195 sequences: chr1–22, chrX, chrY, chrM, unlocalized/unplaced contigs, EBV; compressed SHA-256 `fb4243ebb014caf27111f24dd62b7ce42160f28581da6f8fcd6cba5977778d02`).
- **Off-target alignment:** `blastn: 2.16.0+` with `-task blastn-short -word_size 7 -dust no -soft_masking false -evalue 1000 -max_target_seqs 50000 -perc_identity 75` on all **10** unique 20-nt spacers across the **165** full-haplotype-reconstructed pegRNA candidates. Ungapped 20-nt protospacers + adjacent 3-nt PAMs were extracted from the reference FASTA, deduplicated by genomic coordinate/strand, and scored for total mismatches (0–3), 12-nt PAM-proximal seed mismatches, and canonical `NGG` vs non-canonical `NAG` PAMs (excluding the on-target `chr16:4206600-4206900` locus).
  - *Sensitivity note:* word_size=7 guarantees exact recall of all 0- and 1-mismatch 20-nt hits and nearly all 2-mismatch hits (a 2-mismatch hit with mismatches at positions 7 and 14 has max exact run 6 nt); gapped bulge off-targets are not scored.
- **Secondary-structure folding:** `ViennaRNA 2.8.0` (`RNA.fold_compound` MFE + partition function at 37 °C) on full 5′–3′ pegRNA transcripts (`spacer [20 nt] + canonical 76-nt SpCas9 scaffold + RTT + PBS`, without an epegRNA 3′ `tevopreQ1`/`mpknot` motif).

## 2. Genome-Wide Spacer Off-Target Summary (GRCh38)

Full table: [`editing_spacer_offtargets.csv`](editing_spacer_offtargets.csv).

| Spacer (5′→3′) | Passing pegRNAs | NGG 0mm | NGG 1mm | NGG 2mm | NGG 3mm | NGG seed 0mm (≤3mm) | NAG ≤2mm | Top off-target coordinates |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `AAGGCAGAGGAGCCCGAGGA` | 18 | 0 | 0 | 4 | 15 | 2 | 5 | chr15:28024147(-,NGG,mm=2,seed_mm=1); chr16:54909551(+,NGG,mm=2,seed_mm=1); chr16:54972699(-,NGG,mm=2,seed_mm=1) |
| `AGCCCGAGGAGGGACATCAG` | 18 | 0 | 0 | 0 | 1 | 1 | 1 | chr13:59128596(+,NGG,mm=3,seed_mm=0); chr8:93877861(-,NAG,mm=2,seed_mm=1); chr7:2888078(+,NAG,mm=3,seed_mm=2) |
| `CCTACCCTGGGCAACAATGA` | 18 | 0 | 1 | 0 | 5 | 1 | 3 | chr16:50262173(-,NGG,mm=1,seed_mm=1); chr5:85250063(-,NGG,mm=3,seed_mm=0); chr3:115696864(-,NGG,mm=3,seed_mm=1) |
| `CTACCCTGGGCAACAATGAT` | 18 | 0 | 0 | 3 | 6 | 3 | 3 | chr18:21943936(-,NGG,mm=2,seed_mm=0); chr3:115696863(-,NGG,mm=2,seed_mm=1); chr12:78106787(+,NGG,mm=2,seed_mm=2) |
| `GAAGGCAGAGGAGCCCGAGG` | 18 | 0 | 1 | 3 | 21 | 5 | 1 | chr9:87664142(-,NGG,mm=1,seed_mm=1); chr1:154544132(-,NGG,mm=2,seed_mm=1); chr19:36257534(-,NGG,mm=2,seed_mm=2) |
| `GACCCTGGATATGAAGGCAG` | 12 | 0 | 0 | 3 | 4 | 0 | 1 | chr10:48707414(-,NGG,mm=2,seed_mm=1); chr3:6144932(+,NGG,mm=2,seed_mm=1); chr6:38043690(-,NGG,mm=2,seed_mm=2) |
| `GAGCCCGAGGAGGGACATCA` | 18 | 0 | 0 | 1 | 7 | 1 | 1 | chr11:36114255(-,NGG,mm=2,seed_mm=1); chr7:128240999(+,NGG,mm=3,seed_mm=0); chr12:117215172(+,NGG,mm=3,seed_mm=2) |
| `GCCCGAGGAGGGACATCAGG` | 9 | 0 | 0 | 1 | 4 | 0 | 0 | chr8:93877860(-,NGG,mm=2,seed_mm=1); chr11:67610728(-,NGG,mm=3,seed_mm=1); chr14:94371856(-,NGG,mm=3,seed_mm=1) |
| `GGAGCCCGAGGAGGGACATC` | 18 | 0 | 0 | 2 | 7 | 0 | 2 | chr3:123378569(-,NGG,mm=2,seed_mm=2); chr4:10064132(-,NGG,mm=2,seed_mm=2); chr11:70171137(-,NGG,mm=3,seed_mm=1) |
| `TATGAAGGCAGAGGAGCCCG` | 18 | 0 | 0 | 2 | 11 | 2 | 3 | chr16:81586717(-,NGG,mm=2,seed_mm=0); chr8:74713022(+,NGG,mm=2,seed_mm=1); chr7:151731651(+,NGG,mm=3,seed_mm=0) |

### Key off-target findings
1. **Zero 0-mismatch NGG off-targets** across all 10 spacers.
2. **One spacer has zero NGG off-targets at ≤2 mismatches:** **`AGCCCGAGGAGGGACATCAG`** (18 candidates spanning both `DEL_to_INS_reference` and `INS_reference_to_DEL`, and already algorithmic rank #1 for `DEL_to_INS_reference`), with only 1 NGG off-target at 3 mismatches and 1 NAG off-target at ≤2 mismatches. **Caveat:** that single 3-mismatch NGG hit is **seed-exact**: `chr13:59128596 (+, NGG, mm=3, seed_mm=0)`, inside the lncRNA `ENSG00000288015`. Every candidate built on this spacer carries the `offtarget_ngg_seed_exact` triage flag, so “zero NGG off-targets at ≤2 mismatches” must not be read as a clean or safe pegRNA without cellular off-target validation.
3. **Two spacers carry 1-mismatch NGG off-targets** (`CCTACCCTGGGCAACAATGA` and `GAAGGCAGAGGAGCCCGAGG`) and should be deprioritized relative to `AGCCCGAGGAGGGACATCAG`.
4. **Cross-check with donor variant screening:** As shown in `analysis/donor_haplotype_screening/`, `GACCCTGGATATGAAGGCAG` also overlaps common SNP `rs558099301` (max MAF 1.04%), and `rs76859811` (max MAF 15.74%) lies 1 bp from `rs58255304`; donor phasing remains mandatory before synthesis.

## 3. pegRNA Secondary-Structure Folding Summary (ViennaRNA 2.8.0)

Full 165-row table: [`editing_offtarget_and_structure.csv`](editing_offtarget_and_structure.csv); JSON summary: [`editing_offtarget_summary.json`](editing_offtarget_summary.json).

- **Native SpCas9 scaffold retention (`≥80%` of 21 native base pairs intact):** **120 / 165** candidates retain an intact scaffold fold in the full pegRNA MFE; the remaining **45** candidates show disrupted scaffold folding (`<80%` retention) and should be deprioritized.
- **Inherent spacer–PBS circularization:** **165 / 165** canonical pegRNAs show full PBS-to-spacer pairing in the unbound MFE fold (partition-function mean PBS unpaired probability `<0.05`), reflecting the intrinsic reverse complementarity between the 3′ PBS and the spacer upstream of the nick. This supports host-lab evaluation of **epegRNA 3′ structural motifs** (`tevopreQ1`/`mpknot`) and empirical PBS-length titration (10 vs 12 vs 15 nt) rather than relying on unbound MFE alone.
- **Lead computational spacer for both directions:** `AGCCCGAGGAGGGACATCAG` with 10–15 nt PBS and 30–40 nt RTT combines zero NGG ≤2mm off-targets with **95.24%** native SpCas9 scaffold retention (e.g., `DEL_to_INS_reference` rank #1 PBS=12/RTT=30 MFE=−56.4 kcal/mol; `INS_reference_to_DEL` rank #11 PBS=12/RTT=40 MFE=−59.3 kcal/mol). **Caveat:** this is the lowest-off-target computational spacer, not a clean or safe pegRNA. It carries 1 seed-exact 3-mismatch NGG off-target (`chr13:59128596 (+, NGG, mm=3, seed_mm=0)` inside lncRNA `ENSG00000288015`), and its cited 10–15 nt PBS candidates have `triage_flag_count=3` (`offtarget_ngg_seed_exact;high_spacer_pbs_self_pairing;low_pbs_accessibility_pf`; the 12 candidates with 40–50 nt RTT have `triage_flag_count=4`, adding `disrupted_scaffold_fold`). No candidate among all 165 has zero triage flags (`candidates_with_zero_triage_flags: 0`). Cellular validation is required before any pegRNA on this spacer is described as clean or safe.
