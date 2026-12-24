# Pre-host computational design package

**Status:** reference-based candidates, reference-wide sequence screens, synthetic pipeline/robustness tests and one executed R fixture. **No laboratory assay, editing, binding or biological result is reported.**

This package turns the pre-host plan into executable design inputs. It does not change H1–H4 and does not upgrade any prediction into validation.

## 1. RNA assay design — `rna/`

The locked ENST00000572111.1 cDNA yields:

- INS/reference: 5,587 nt;
- full-exon DEL IVT: 5,586 nt, translating to 932 aa;
- upstream-bypass IVT: 5,361 nt, translating to 857 aa.

The reference-minus-upstream difference is **226 nt**; the allele-matched full-DEL-minus-upstream difference is **225 nt**. The deleted one-base variant lies inside the 226-nt bypassed block.

Thirty dPCR and thirty targeted-RNA-seq common-primer rows passed exact occurrence checks in all three locked SRL templates. These rows are not independent architectures: dPCR collapses to 20 exact binding architectures and 12 amplicon-size signatures; targeted RNA-seq has 30 exact binding architectures and 28 size signatures. Selected common-primer products remain 176/401 bp for dPCR and 354/579 bp for targeted RNA-seq. Separate short probe-based alternatives produce **168-bp full-exon DEL** and **176-bp upstream-bypass** amplicons for comparison on the same full-length IVT mixtures. Route specificity of these alternatives is conferred by junction probes, not asserted for both primers.

The package is explicitly a **two-route long-transcript assay design** for the primary homozygous H1 pilot. INS/DEL allele-specific heterozygous ASE and a separate canonical 473 assay belong to an expanded panel and do not block that primary pilot.

### Reference-wide specificity — `rna/specificity/`

Forty-seven unique oligos and 62 primer-pair architectures were screened with NCBI BLAST 2.12.0 against **GENCODE v47 transcripts** (385,659 records) and the **Ensembl 113 GRCh38 primary assembly** (194 sequences). Alignments are full-length, ungapped and limited to two mismatches. Predicted amplicons additionally require exact primer 3′ five-base ends, correct pair orientation and a 50–2500-bp product. Compressed-source and plain-FASTA SHA-256 values and exact commands are in `specificity_summary.json`.

No predicted non-SRL amplicon was found under these rules. At probe level, the selected full-exon probe has only an ENST00000572111.1 hit; the novel upstream-bypass junction probe has no contiguous transcriptome/genome hit. Oligo hits occur in ENST00000399609.7, ENST00000537996.1 and ENST00000572111.1; per-oligo and per-amplicon tables prevent the alternative-transcript question from being hidden by a binary “specific” label. Exon–exon junction probes are not expected to have full-length contiguous genome hits. This remains a **sequence screen**, not thermodynamic, RT/recovery, probe cross-reactivity, donor-haplotype or laboratory specificity validation.

IVT FASTAs are payloads only; cap, poly(A), promoter, purification and quantification remain production decisions. Full-length allele-matched IVT calibration and the 0.90–1.10 recovery gate remain mandatory.

## 2. Proteomics RFQ — `proteomics/`

Contains eight exact construct specifications and construct FASTAs, a sequence-hash-locked mass manifest, 24 recombinant-mixture/interference rows, explicit controls, 621 theoretical transition candidates and empty result schemas. Untagged material is preferred; tagged alternatives are method-development materials, not silent surrogates for donor protein.

Average and monoisotopic neutral unmodified sequence masses are separate fields. Since 2026-12-24, `proteomics/theoretical_transition_candidates.csv` reports `precursor_mz_theoretical` and `fragment_mz_theoretical` assuming fixed Carbamidomethyl (C) alkylation (+57.021464 Da per Cys, IAA); the previous unmodified values are retained in `precursor_mz_unmodified` and `fragment_mz_unmodified`. This changes the Cys-containing SRL_486 peptide `AEEPEEGHQGEGESHHCCPGR` (2+) from 1137.948 to 1194.96946 and the SRL_473 peptide `ALVLLGCLLASLLFSGQAEETEDANEEAPLR` (2+) from 1636.83958 to 1665.35031, including their Cys-containing b/y fragments. The 932/857 average neutral gap is **8046.4245 Da**; the monoisotopic gap is **8041.6863 Da**. These intact-protein masses include no protons, adducts, glycans or PTMs. Facility-specific deconvolution and Da/ppm conventions must be locked before acquisition.

The mixture design crosses 1:1, 1:4 and 4:1 932:857 molar ratios with 0×, 0.2×, 1× and 5× 486/473 interference. Three independent preparations and two acquisitions per preparation are proposed technical-pilot minima, not power-justified. Expression host, absolute concentrations, signal-peptide/tag processing and glycosylation strategy require a facility proposal and prospective lock. See `grant/proteomics_pilot_RFQ_v1_0.md`.

## 3. Synthetic LC-MS — `lcms/`

The original 75-run matched-model benchmark remains an **inverse-crime-prone implementation check**: its generator and NNLS basis are identical. It does not establish resolution, sensitivity or matrix feasibility.

The separate 126-run robustness benchmark deliberately mismatches forward and fitting models: unequal response factors, C+N forward isotopes versus C-only fitting, charge-state distributions, glycoform/adduct/drift, carryover, suppression and coelution. It includes 857-absent, 486/473-only and blank mixtures. False identification requires both relative pair fraction and absolute pair signal thresholds; blank and 486/473-only controls are summarised separately. Unequal response and carryover produce substantial synthetic errors/false identifications. These are stress-test results, not measured instrument performance or a resolution recommendation.

## 4. Editing inventory — `editing/`

A verified 901-bp GRCh38 Ensembl window reproduces the locked `TC` anchor and `CCCCC` homopolymer. The oriented SpCas9 model yields 47 guide rows and **171** bidirectional algorithmic pegRNA extensions after correcting the minus-strand reverse-insertion boundary. The previous 180-row inventory is superseded; Git history preserves it.

Reconstruction no longer checks `rc(rc(x)) == x`. For each candidate, an independent module verifies PBS geometry, reverse-complements RTT, finds a unique longest exact terminal homology anchor, reconstructs the complete oriented target-prefix/RT-extension/target-suffix haplotype and compares it exactly with the independently constructed desired sequence. Synthetic insertion/deletion tests cover both orientations and wrong-RTT, wrong-PBS and truncated-RTT controls. **165 rows pass full-haplotype reconstruction; six lack a sufficient terminal anchor and are archive-only.**

Even passing rows are not validated pegRNAs. Ranking is sequence-geometric only. Computational first-pass screens have since been completed: a genome-wide GRCh38 BLAST spacer off-target screen with ViennaRNA scaffold/secondary-structure folding ([`editing/offtarget/editing_offtarget_report.md`](editing/offtarget/editing_offtarget_report.md)), and an Ensembl/1000 Genomes/gnomAD public-reference donor-haplotype and primer-overlap screen ([`../donor_haplotype_screening/donor_haplotype_report.md`](../donor_haplotype_screening/donor_haplotype_report.md)). These are computational screens only. An independent second-tool comparison and a follow-up off-target screen of new ngRNA candidates have since been completed in silico (see [Second-tool pegRNA comparison](#second-tool-pegrna-comparison-and-new-ngrna-off-target-screen) below). Still unrun: cellular/wet-lab off-target measurement, genotyping and phasing of the actual donor hiPSC lines, and editing efficiency/byproduct measurement.

## 5. Sequence-based binder triage — `binder/`

One hundred forty-four 857 junction-spanning windows are absent from the locked 42,560-record reviewed human proteome and from the other three products. The package includes sequence composition and a metapredict disorder profile.

Disorder is not structural accessibility, and exact peptide absence is not binder specificity. No affinity or native-protein recognition is predicted. No full-length structural model was run. This branch remains optional.

## 6. Executed R validation — `../statistical_validation/`

The committed 48-row fixture was fitted in R with lmerTest 3.1-3 and pbkrtest 0.5.2. Kenward–Roger returned denominator df = 8 and p = 0.1034687; Satterthwaite returned denominator df = 7.999921 and p = 0.1034690. The R F statistic agrees with the normal-reference squared t statistic within 0.002%.

This is a single-fixture implementation check. Additional fixtures, null/coverage calibration, boundary cases, blinded variances and final-layout power remain required before a confirmatory study.

## Reproduce

```bash
python3 -m pip install -r analysis/requirements.txt
python3 -m pip install -r analysis/prehost_design/requirements.txt
python3 analysis/download_reference_proteome.py --output .cache/uniprot_human_reviewed.fasta.gz
python3 -m analysis.prehost_design.run_all --proteome .cache/uniprot_human_reviewed.fasta.gz
```

`run_all.py` preserves committed reference-wide RNA BLAST results by default because their source FASTAs are large and intentionally external. To rebuild those results, install NCBI BLAST+, decompress the two checksum-locked FASTAs and run:

```bash
python3 -m analysis.prehost_design.build_rna_specificity \
  --transcriptome /path/gencode.v47.transcripts.fa \
  --genome /path/Homo_sapiens.GRCh38.dna.primary_assembly.fa \
  --work-dir /path/blast_work \
  --transcriptome-source-sha256 cffa0e4c05569bc7741f8c2f9cf3147ae4962151173ab5ee45abc07c52659060 \
  --genome-source-sha256 d8c3af0094a7bba6125763bad779ec18a81483c739c6ed122094bdf86c187b92
```

`run_all.py` reruns R when Rscript, lmerTest, pbkrtest and jsonlite are installed. `--skip-r` reuses the committed R output while rerunning independent consistency assertions. All generated hashes are recorded in `provenance.json` and checked by the repository consistency suite.

CI runs `python3 analysis/prehost_design/check_rebuild.py`, which verifies the committed copy of the checksum-locked reviewed proteome (`reference/snapshots/uniprot_human_reviewed.fasta.gz`, SHA-256 as in `reference/proteome_manifest.json`), rebuilds the package with `run_all --skip-r`, and fails if any regenerated code, source or output hash differs from the committed provenance. The only tolerated difference is the `environment.python` and `environment.platform` record in `provenance.json`; the committed provenance is restored after the check. CI does not rerun the reference-wide BLAST screen or the R fixture fit, so those committed outputs are hash-checked, not regenerated.

## What remains experimental

LoD, LoQ, RT/recovery, probe cross-reactivity, digestion yield, intact/middle-down performance, glycan occupancy, donor hiPSC genotyping and phasing, cellular/wet-lab editing off-target measurement, editing efficiency and byproducts, binder affinity and all causal endpoints remain open.

## Editing Genome-Wide Off-Target & Secondary-Structure Triage

- [`editing/offtarget/editing_offtarget_report.md`](editing/offtarget/editing_offtarget_report.md) — GRCh38 `blastn-short` spacer off-target screen (NCBI `GCA_000001405.15_GRCh38_no_alt_analysis_set`) and `ViennaRNA` secondary-structure folding across all 165 reconstructed pegRNA candidates. Not rerun in CI (multi-GB genome reference is external); committed outputs are hash-checked in `provenance.json` and `analysis/consistency_tests.py`.

## Second-tool pegRNA comparison and new ngRNA off-target screen

- [`second_tool_comparison/report.md`](second_tool_comparison/report.md) — comparison of the repository `rs58255304` pegRNA inventory with two independent tools, **PrimeDesign** (commit `e4fdb31`; AGPL-3.0 for academic/non-commercial research, commercial use requires an MIT/MGH license) and **PRIDICT2.0** (commit `c133c35`; MIT; full 5-fold ensemble, HEK293T and K562 models), in both editing directions. All three methods find the same core spacers (10/10 in `INS_reference_to_DEL`, 9/9 in `DEL_to_INS_reference`).
- [`second_tool_comparison/offtarget_new_candidates/report.md`](second_tool_comparison/offtarget_new_candidates/report.md) — GRCh38 `blastn-short` plus exhaustive ungapped off-target screen of the new PrimeDesign PE3/PE3b nicking sgRNAs and four distant PrimeDesign spacers, with donor-variant overlap checks. Directory notes, licenses, compressed raw outputs and SHA-256 values: [`second_tool_comparison/README.md`](second_tool_comparison/README.md).

Computational prioritisation for host-lab pilot synthesis (predictions only, not validated designs):

- **pegRNA mini-panel:** `AGCCCGAGGAGGGACATCAG` (current lead; PRIDICT2.0 K562 rank 1 in both directions; carries the seed-exact 3-mismatch NGG hit `chr13:59128596` in `ENSG00000288015`) plus `GGAGCCCGAGGAGGGACATC` (PRIDICT2.0 HEK293T rank 1 in both directions; 0 seed-exact NGG off-targets, two non-seed 2-mismatch NGG hits), optionally with `GAGCCCGAGGAGGGACATCA` (top 3 in K562 in both directions).
- **RTT length:** test shorter RTTs of 13–20 nt, which PRIDICT2.0 favours for the nearby minus-strand spacers, alongside the 30-nt RTT used in the repository inventory.
- **Short-RTT inventory & editing-core summary:** [`second_tool_comparison/short_rtt_inventory.csv`](second_tool_comparison/short_rtt_inventory.csv) (495 rows covering PBS `{10, 12, 13, 14, 15}` nt and RTT `13–24` nt for the top 3 consensus spacers) and [`second_tool_comparison/oligo_order_summary.md`](second_tool_comparison/oligo_order_summary.md) (one-page oligo-order decision sheet, donor phasing gate, and commercial-CRO licensing firewall).
- **Nicking sgRNAs:** PE3b `TCCCCCTGATGTCCCTCCTC` (+9 nt, `DEL_to_INS_reference` only); PE3 `ACTCTGTATTCAATTCCTCC` (+70 nt) or `CCCCTACACACAAGACTTCC` (about −92/−93 nt) for `INS_reference_to_DEL` or both directions. Avoid `GACTCTGTATTCAATTCCTC` (+69 nt; 2-mismatch seed-exact NGG hit `chr3:59383593`) and the other PE3b variants, which overlap `rs76859811` and carry additional off-targets.

Caveats: every top-ranked RTT spans `rs76859811` (max MAF 15.74%), so genotyping and phasing of the actual donor hiPSC lines remain mandatory before ordering. No cellular off-target assay has been run, and no candidate is described as safe or clean. PRIDICT2.0 scores come from HEK293T/K562 training data, not hiPSC-CMs. These results do not change H1–H4 or any endpoint; the H2 protein-endpoint baseline is proposed separately in [`../../protocol/h2_primary_estimand_addendum_v1_0.md`](../../protocol/h2_primary_estimand_addendum_v1_0.md) and remains pending PI and Stage 0 sign-off.
