# Second-tool pegRNA comparison and GRCh38 off-target screen of new ngRNA candidates

**Date:** 24 December 2026  
**Status:** computational pre-host cross-check only. **All scores, rankings and off-target lists here are in-silico predictions. They are not wet-lab editing efficiency, byproduct, or cellular off-target measurements, and they do not validate any pegRNA or ngRNA.**

This directory holds the two previously unrun computational checks named in [`../README.md`](../README.md) and `protocol/study.yml`:

1. [`report.md`](report.md) — independent comparison of the repository pegRNA inventory for `rs58255304` with **PrimeDesign** (`pinellolab/PrimeDesign`, commit `e4fdb31`) and **PRIDICT2.0** (`uzh-dqbm-cmi/PRIDICT2`, commit `c133c35`, full 5-fold ensemble, HEK293T and K562 models), in both editing directions.
2. [`offtarget_new_candidates/report.md`](offtarget_new_candidates/report.md) — GRCh38 off-target screen of the new PrimeDesign PE3/PE3b nicking sgRNAs and the four distant PrimeDesign spacers (27 sequences including controls), using the repository `blastn-short` parameters plus an exhaustive ungapped scan of all 195 GRCh38 no-alt sequences, and donor-variant overlap checks.

## Licenses

- **PrimeDesign:** dual license — AGPL-3.0 for academic/non-commercial research; commercial or for-profit use requires a license from MIT/MGH. No PrimeDesign source code is redistributed here; only its output tables.
- **PRIDICT2.0:** MIT License. No PRIDICT2.0 source code or model weights are redistributed here; only its output tables.

## Reproduction

- `run_independent_tools.py` reruns PrimeDesign and PRIDICT2.0 (external checkouts; override paths with `PRIMEDESIGN_SCRIPT`, `PRIDICT2_SCRIPT`, `PE2_PYTHON`). It writes plain CSVs to `raw_outputs/`.
- `analyze_comparison.py` rebuilds `spacer_level_comparison.csv`, `top_pegrna_consensus.csv`, `primedesign_lead_ngrnas.csv` and `comparison_summary.json` from the committed gzip-compressed raw outputs (needs pandas/numpy/scipy). Re-running it in this directory reproduced all four committed files byte-identically.
- `offtarget_new_candidates/summarize_offtarget_screen.py` rebuilds `candidate_offtarget_summary.csv` and `offtarget_hits_detailed.tsv` from the committed `raw/blastn_short_raw.tsv.gz` and `raw/exhaustive_hits.tsv` (needs the external GRCh38 no-alt FASTA, `GRCH38_FASTA`). Re-running it reproduced both committed files byte-identically. `metadata_screen.json` is the record of the original run.
- Scripts were made repository-relative when committed; the original run recorded absolute paths of the analysis workspace.

## Compressed raw files

Raw CSV/TSV outputs are committed gzip-compressed to keep files small. `environment_and_provenance.json` records SHA-256 values of the original uncompressed run outputs.

| File | Uncompressed bytes | Compressed bytes | SHA-256 uncompressed | SHA-256 compressed |
|---|---:|---:|---|---|
| `raw_outputs/pridict2/SRL_DEL_to_INS_reference_pegRNA_Pridict_full.csv.gz` | 2,646,174 | 129,850 | `f0590e8c25e48269a23a255ec10f855193c1dd7cd52ef5fddbc293c0512b6801` | `651a6f5e9f5b7f1eededd5dcfae0421f83e6ae5f1f0cf3e48b632a90c13ebbdf` |
| `raw_outputs/pridict2/SRL_INS_reference_to_DEL_left_aligned_pegRNA_Pridict_full.csv.gz` | 3,223,381 | 168,700 | `4d5f555519dc0cb1371fd0c3bdfd78d3f9d3cc00e599c406cd1f0798c82d489c` | `099bae4d8bd0d3280ea348eb6023cc198746a07202fdbc6da0d23a4b1fbf224f` |
| `raw_outputs/pridict2/SRL_INS_reference_to_DEL_pegRNA_Pridict_full.csv.gz` | 2,920,414 | 150,225 | `c4527722fbb8da2e084f717cd90dda230847b2e9025ebee8646093c350c9cea4` | `c4e522fa8b2dbce45c05d590e1f46c4f2672f524c4b275b36847787b22263f93` |
| `raw_outputs/primedesign/default_run/20261224_06.23.46_PrimeDesign.csv.gz` | 1,186,953 | 32,347 | `6b31afe49341a6c8a3894652dcb280120f8c26e4cd43c03c3d6b1e246b6e63d4` | `cbcc93d7efd54d6844d3bb46d7c6b1d6a6a8a34c41eb9f5883540419b6dffabc` |
| `raw_outputs/primedesign/matched_grid_run/20261224_06.23.46_PrimeDesign.csv.gz` | 472,393 | 14,046 | `72766db5e40af4a81be98d4cc6d4872d40edaf5f9b0ec8e27fad07d77262a66c` | `06a52437d14650666a503f41f382eaba222e5a97463f2b6069ac339a6eece991` |
| `raw_outputs/primedesign/srl_rs58255304_inputs.csv.gz` | 688 | 235 | `e432f316355cfc97cdc8be55f001a59fe63922ea85050ca316e78e431f8b95f8` | `e1d955b20cd1989845face3344140e6a346205defc41958390acb8a66a1b4a31` |
| `offtarget_new_candidates/raw/blastn_short_raw.tsv.gz` | 27,392,918 | 3,100,862 | `94bb8e3af01cd3fee1501e0422f4c71d6620ae303ec362379401f7a8e7f74348` | `a2e06af5b9cdd7243156ca675b99a0b99d5b02e22fe4e38980722f09acb52451` |

Not committed: the compiled exhaustive_grch38_scan binary (source offtarget_new_candidates/exhaustive_grch38_scan.c is committed) and scratch inspection scripts.

## Short-RTT (13–24 nt) inventory extension

- [`short_rtt_inventory.csv`](short_rtt_inventory.csv) (rebuilt by [`build_short_rtt_inventory.py`](build_short_rtt_inventory.py)) compiles **495** PRIDICT2.0-scored short-RTT (`13–24` nt; PBS `{10, 12, 13, 14, 15}` nt) pegRNA designs for the top 3 consensus spacers (`AGCCCGAGGAGGGACATCAG`, `GGAGCCCGAGGAGGGACATC`, `GAGCCCGAGGAGGGACATCA`) across both directions and homopolymer alignments, annotated with `rs76859811` overlap (`495/495`), GRCh38 off-target summaries, and recommended paired ngRNAs. Real donor hiPSC genotyping/phasing remains **unrun**.

## Caveats that remain open

- Donor hiPSC genotyping and phasing at `rs76859811` (and `rs58255304`) are mandatory before ordering RTTs: every top-ranked RTT spans `rs76859811`.
- No cellular off-target assay (GUIDE-seq, CIRCLE-seq, CHANGE-seq or targeted amplicon sequencing) has been run.
- PRIDICT2.0 models were trained on HEK293T and K562, not hiPSC or hiPSC-derived cardiomyocytes.
- The H2 protein-endpoint baseline is separately proposed in [`../../../protocol/h2_primary_estimand_addendum_v1_0.md`](../../../protocol/h2_primary_estimand_addendum_v1_0.md) and remains pending host-lab PI and Stage 0 sign-off.
