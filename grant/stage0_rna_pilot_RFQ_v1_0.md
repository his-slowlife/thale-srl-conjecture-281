# Stage 0 RNA Pilot RFQ v1.0 — Allele-Matched IVT Standards & Two-Route Junction Qualification (G1–G5)

**Status:** technical-review and quotation request; **no laboratory results and no fixed SOP.** The facility or vendor must return the missing synthesis, RT, and acquisition parameters in writing. They are locked prospectively before acquisition. This pilot qualifies RNA measurements (Stage 0 gates G1–G5); it does not test H1 and does not establish a geroprotector.

**Companion protocol and design inputs:** [`protocol/stage0_assay_plan_v1_0.md`](../protocol/stage0_assay_plan_v1_0.md) and [`analysis/prehost_design/rna/`](../analysis/prehost_design/rna/).

## 1. Scope and required work

The primary scope is a **homozygous two-route long-transcript H1 pilot** measuring the competing donor-choice ratio across the shared acceptor at `chr16:4,204,634` (GRCh38, minus strand):

```
bypass fraction = bypass / (full long exon + bypass)
```

INS/DEL allele-specific heterozygous ASE and a separate canonical 473-aa transcript assay belong to an expanded RNA panel and do **not** block this primary pilot.

Required work packages (quotable together or separately):

1. **R0 — Full-length allele-matched IVT reference standards.** Synthesize, purify, and molar-quantify three full-length in vitro transcribed (IVT) RNA standards derived from locked `ENST00000572111.1` cDNA payloads in [`analysis/prehost_design/rna/allele_matched_ivt_templates.fasta`](../analysis/prehost_design/rna/allele_matched_ivt_templates.fasta):
   - `INS_reference`: **5,587 nt**;
   - `full_exon_DEL`: **5,586 nt** (translates to 932 aa);
   - `upstream_bypass`: **5,361 nt** (translates to 857 aa).
   Short synthetic templates are **not** substitutes for accuracy/recovery testing because they remove the **226 nt** (reference minus upstream) / **225 nt** (allele-matched full-exon DEL minus upstream) length difference that creates reverse-transcription and PCR length bias. Short templates may be used only for probe cross-reactivity, NTC, and RT-minus controls.
2. **R1 — Candidate Assay A: Junction-specific duplex dPCR.** Qualify duplex hydrolysis-probe dPCR (FAM for full long exon, HEX for upstream bypass, same partitions) using gene-specific reverse transcription downstream of the shared acceptor (not random priming). Compare the selected common-primer pair (`dpcr_rank_17`, **176 bp** upstream / **401 bp** full DEL) against the short probe-based alternatives (**168 bp** full-exon DEL and **176 bp** upstream bypass) on the **same full-length IVT mixtures** under gate G3.
3. **R2 — Candidate Assay B: Targeted UMI amplicon RNA-seq.** Qualify single-primer-pair targeted amplicon RNA-seq across the shared acceptor with UMIs applied prior to PCR (`targeted_rnaseq_rank_1`, **354 bp** upstream / **579 bp** full DEL; depth counted strictly in UMI families, never raw reads).
4. **R3 — Unedited parental hiPSC-CM qualification (if core offers cellular RNA processing alongside host lab).** Run G1, G2, and G5 on RNA from three independent differentiations of an unedited parental hiPSC-CM line provided by the host lab (no edited clones required for G1–G5).

## 2. Locked sequence inputs and reference-wide sequence specificity

All reference payloads, primer/probe candidates, and sequence-specificity tables are committed in [`analysis/prehost_design/rna/`](../analysis/prehost_design/rna/):

- **Candidate primer architectures:** 30 dPCR rows collapsing to **20 unique exact binding architectures** (12 amplicon-size signatures) and 30 targeted-RNA-seq rows (**30 unique exact binding architectures**, 28 size signatures), plus 2 short probe-based alternatives (`short_route_amplicon_alternatives.csv`).
- **Selected junction probes:**
  - Full-exon probe: `CATTGTTGCCCAGGAAGAGACGGAG`
  - Upstream-bypass probe: `AGCCCCAGGAAGAAGAGACGGAG`
  - Route specificity of the short alternatives (168 bp / 176 bp) is conferred by these junction probes, not asserted for both primers.
- **Reference-wide sequence screen (not lab validation):** All 47 unique oligos and 62 primer-pair architectures were screened with NCBI BLAST 2.12.0+ (full-length, ungapped, ≤2 mismatches; exact 3′ 5-base primer match, 50–2500 bp amplicon) against **GENCODE v47 transcripts** (385,659 records) and **Ensembl 113 GRCh38 primary assembly** (194 sequences). Selected assays yielded **0 predicted non-SRL amplicons**. Per-oligo hits across annotated SRL transcripts (`ENST00000399609.7`, `ENST00000537996.1`, `ENST00000572111.1`) are documented in `analysis/prehost_design/rna/specificity/`. This is a sequence screen only; laboratory specificity, thermodynamic exclusivity, and donor-haplotype compatibility remain unvalidated.

## 3. Production and assay parameters the vendor/facility must propose

The IVT FASTAs are reference payloads only. The vendor or facility must propose in writing (for prospective lock before execution):

- **IVT synthesis (R0):** promoter, cap/poly(A) strategy (or uncapped/unpolyadenylated rationale), DNase treatment, purification method, full-length integrity QC (e.g., Bioanalyzer/TapeStation/capillary electrophoresis), and absolute molar quantification method (with copy-number conversion uncertainty);
- **Reverse transcription:** enzyme, gene-specific RT primer concentration/temperature, input RNA range, and RT-minus control design;
- **dPCR (R1):** instrument platform, partition volume/count, master mix, fluorophore/quencher chemistry (FAM/HEX), thermal cycling and annealing gradient plan, and thresholding rule (pre-specified, not tuned post hoc);
- **Targeted UMI RNA-seq (R2):** UMI attachment chemistry, library kit, sequencing platform and read length (sufficient to span the 579 bp full-DEL amplicon or paired-end overlap across both junctions), UMI collapsing pipeline, and target UMI-family depth per sample;
- **Controls:** no-template controls (NTC), RT-minus controls, single-route IVT cross-reactivity controls (full-exon-only and bypass-only at high copy number to measure probe/bleed-through cross-reactivity), and amplicon Sanger/long-read identity verification.

No synthesis yield, RT efficiency, dPCR partition performance, or sequencing recovery is asserted in advance.

## 4. Analytical validation matrix (G1–G5)

All numerical criteria below match [`protocol/stage0_assay_plan_v1_0.md`](../protocol/stage0_assay_plan_v1_0.md) and are run on full-length allele-matched IVT mixtures and unedited parental RNA before any clone editing:

1. **LoD:** 8-point dilution series per IVT standard, **6 replicates per point**; probit-fitted lowest nominal concentration with ≥95% positive replicates, reported in copies/reaction with 95% CI by junction and by assay.
2. **LoQ:** lowest concentration with CV ≤25% across 6 replicates. Bypass fraction is reported only when **both** junctions are ≥LoQ in the same sample (never imputed zeros).
3. **Accuracy / length-bias recovery (Gate G3):** full-length allele-matched IVT mixtures at **1:1, 1:4, and 4:1** (bypass : full-exon DEL). Recovery = measured bypass fraction / nominal bypass fraction. **Pass criterion:** recovery within **0.90–1.10** at all three mixtures.
4. **Cross-reactivity and negative controls:** single-route IVT controls (100% full-exon DEL and 100% upstream-bypass), NTC, and RT-minus controls; report false-positive copy/UMI rate and probe cross-reactivity explicitly.
5. **Precision:** within-run CV (6 technical replicates of one RNA), between-run CV (same RNA across 3 days, 2 operators), and between-differentiation CV on 3 independent differentiations of the unedited parental line (**Gate G2:** between-differentiation CV ≤20% on bypass fraction).
6. **Expression & Orthogonality:** **Gate G1** (both junctions ≥LoQ in 3 of 3 independent parental differentiations), **Gate G4** (lowest between-differentiation CV wins primary; ties go to dPCR on cost), **Gate G5** (Bland–Altman limits of agreement between dPCR and targeted UMI RNA-seq within **±0.10** on bypass fraction).

## 5. Required quotation and data return

Itemize quotations separately for: (a) R0 full-length IVT synthesis & QC (all 3 templates), (b) R1 dPCR assay optimization & G3/LoD/LoQ validation, (c) R2 targeted UMI amplicon RNA-seq validation, and (d) per-sample cost for Stage 1 (minimum 24 differentiation batches × 2 technical measurements = 48 assays, plus controls). State estimated turnaround time in weeks and minimum sample/RNA input requirements.

**Mandatory raw-data return:** IVT integrity traces and molar QC certificates; raw dPCR partition/amplitude export files and thresholding settings; raw FASTQ files, UMI-collapsing scripts/parameters, and junction count tables; and all negative-control, cross-reactivity, and failed-run records. Failures are reported with the same prominence as passes.

**Decision rule:** An assay failing G3 (recovery outside 0.90–1.10) does not become primary regardless of precision. If no assay passes G3, or if G5 shows Bland–Altman disagreement beyond ±0.10, Stage 1 does not start until resolved.
