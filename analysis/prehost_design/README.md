# Pre-host computational design package

**Status:** reference-based candidates, synthetic pipeline tests and one executed R fixture. **No laboratory assay, editing, binding or biological result is reported.**

This package turns the pre-host plan into executable design inputs. It does not change H1–H4 and does not upgrade any prediction into validation.

## 1. RNA assay design — `rna/`

The locked ENST00000572111.1 cDNA yields:

- INS/reference: 5,587 nt;
- full-exon DEL IVT: 5,586 nt, translating to 932 aa;
- upstream-bypass IVT: 5,361 nt, translating to 857 aa.

The reference-minus-upstream difference is **226 nt**; the allele-matched full-DEL-minus-upstream difference is **225 nt**. The deleted one-base variant lies inside the 226-nt bypassed block. Both comparisons are now explicit so the recovery gate does not use the wrong template lengths.

Thirty dPCR and thirty targeted-RNA-seq common primer pairs passed exact occurrence checks in all three locked SRL templates. Ten full-exon and ten upstream-bypass probe candidates passed the implemented Tm, GC, homopolymer, hairpin, homodimer and exact-route filters. The selected dPCR amplicons are 176 bp (upstream) and 401 bp (full DEL); the RNA-seq amplicons are 354/579 bp, with both probes inside the selected products. This is **not** transcriptome-wide specificity or dPCR validation. The IVT FASTAs are payloads only; cap, poly(A), promoter, purification and quantification remain production decisions.

## 2. Proteomics execution — `proteomics/`

Contains eight construct specifications (untagged preferred; tagged alternatives explicitly flagged), six recombinant-mixture rows, 621 theoretical transition candidates and empty result schemas. Tagged constructs are method-development materials, not silent surrogates for donor protein. No expression yield, digestion, ionisation, glycan occupancy or matrix performance is asserted.

## 3. Synthetic LC-MS benchmark — `lcms/`

Sequence-derived carbon-13-only approximate envelopes, Gaussian peaks, fixed charge states and additive noise generate 75 synthetic runs across three mixtures and five nominal resolutions. The area-normalized NNLS fitting code recovers the known synthetic fractions under its own assumptions.

This tests the fitting implementation. It does **not** establish real instrument resolution, sensitivity or matrix feasibility. Chromatography, adducts, ion suppression, actual glycoforms and transmission are not modelled.

## 4. Editing inventory — `editing/`

A verified 901-bp GRCh38 Ensembl window reproduces the locked `TC` anchor and `CCCCC` homopolymer. The oriented SpCas9 model yields 47 guide rows and 180 bidirectional algorithmic pegRNA extension candidates. Every extension passes the implemented sequence reconstruction assertion.

These are not validated pegRNAs. Genome-wide off-target search, donor haplotype checks, scaffold/secondary-structure review, nickase-pair optimization and editing efficiency remain unrun.

## 5. Sequence-based binder triage — `binder/`

One hundred forty-four 857 junction-spanning windows are absent from the locked 42,560-record reviewed human proteome and from the other three products. The package includes sequence composition and a metapredict disorder profile.

Disorder is not structural accessibility, and exact peptide absence is not binder specificity. No affinity or native-protein recognition is predicted. No full-length structural model was run.

## 6. Executed R validation — `../statistical_validation/`

The committed 48-row fixture was fitted in R with lmerTest 3.1-3 and pbkrtest 0.5.2. Kenward–Roger returned denominator df = 8 and p = 0.1034687; Satterthwaite returned denominator df = 7.999921 and p = 0.1034690. The R F statistic agrees with the normal-reference squared t statistic within 0.002%.

This is a single-fixture implementation check. Additional fixtures, boundary cases, blinded variances and final-layout calibration remain required.

## Reproduce

```bash
python3 -m pip install -r analysis/requirements.txt
python3 -m pip install -r analysis/prehost_design/requirements.txt
python3 analysis/download_reference_proteome.py --output .cache/uniprot_human_reviewed.fasta.gz
python3 -m analysis.prehost_design.run_all --proteome .cache/uniprot_human_reviewed.fasta.gz
```

`run_all.py` reruns R when `Rscript`, lmerTest, pbkrtest and jsonlite are installed. `--skip-r` reuses the committed R output while rerunning its independent consistency assertions. All generated hashes are recorded in `provenance.json` and checked by the repository consistency suite.

## What remains experimental

LoD, LoQ, RT/recovery, probe cross-reactivity, digestion yield, intact/middle-down performance, glycan occupancy, donor haplotypes, off-targets, editing byproducts, binder affinity and all causal endpoints remain open.
