# Stage 0 assay plan v1.0

**Status:** active module of the modular `2.0-pre-host` plan, drafted 2026-12-19 and
updated 2026-12-20. The archived v1.2 baseline remains unchanged. This module
specifies how the Stage 0 expression gate is measured and which assay becomes
primary for Stage 1; final activation requires host-specific approval and an
external timestamp before Stage 1 and confirmatory unblinding.
**Prerequisite reading:** [`analysis/stage0_feasibility/stage0_feasibility.md`](../analysis/stage0_feasibility/stage0_feasibility.md).

## Why this document exists

The public-data analysis establishes that the long exon is expressed in
hiPSC-cardiomyocytes and that junction depth there is low. It does **not**
establish the bypass fraction in any line this study will use, and it does not
establish that hiPSC-CMs route the donor as tissue does: the per-sample
difference carries a 95% interval of [−0.030, +0.054] on the long-exon share,
and the sign of the bypass difference flips under a stricter sample labelling.

Stage 0 therefore **measures** the quantity, it does not confirm it. Every
number below is an acceptance criterion for an assay, not a prediction about
biology.

## The measurand

One ratio, defined on molecules that share the acceptor at chr16:4,204,634:

```
bypass fraction = bypass / (full long exon + bypass)
```

Both routes are read through the same shared acceptor, so the ratio is
internally controlled against input amount and library size, and that is why
the endpoint is a ratio rather than either junction's absolute abundance.

It is **not** independent of reverse transcription. A gene-specific primer
downstream of the shared acceptor gives both routes the same priming site, so
first-strand synthesis starts identically, but the reference full-exon template
is 226 nt longer than the bypass template; the allele-matched full-exon DEL
template is 225 nt longer because the deleted base lies inside the bypassed
block. Readthrough across the longer template is not guaranteed to be as
efficient. Differential RT is therefore a candidate bias, not an excluded
one, and the recovery gate below is what measures it. An earlier version of
this plan asserted independence from RT efficiency; that assertion is
withdrawn.

## Three candidate assays

| | A. Junction-specific duplex dPCR | B. Targeted amplicon RNA-seq | C. Minigene |
| --- | --- | --- | --- |
| Measures | native locus | native locus | heterologous context |
| Role | candidate primary | candidate orthogonal | mechanism control |
| Readout | copies per junction, one well | UMI families per junction | same dPCR duplex |
| Chief risk | probe cross-reactivity | length-biased amplification | does not reflect native chromatin |

### A. Junction-specific duplex dPCR

Two hydrolysis probes, each spanning one donor–acceptor boundary, in one
duplex well (FAM for the full long exon, HEX for the bypass), so both routes
are counted in the same partitions and the ratio is free of between-well
variation. Reverse transcription is primed with a gene-specific primer
downstream of the shared acceptor; random priming is not used, because it
makes the two products' capture efficiencies independent.

### B. Targeted amplicon RNA-seq

A single primer pair from a common downstream exon across the shared acceptor,
so both routes are amplified by the same primers from the same molecules, with
UMIs applied before amplification. Depth is read in UMI families, never in
reads. This is deliberately targeted: the public data show three quarters of
hiPSC-CM samples at four or fewer SRL junction reads, so untargeted sequencing
spends most of its budget on the rest of the transcriptome.

The reference full-exon product is 226 nt longer than the bypass product; the
allele-matched full-exon DEL product is 225 nt longer. Differential
amplification of the longer product is the dominant systematic error and is
measured, not assumed away, in the accuracy gate below. Exact allele-matched
IVT sequences and candidate assays are in
[`analysis/prehost_design/rna/`](../analysis/prehost_design/rna/).

### C. Minigene

A splicing reporter carrying the variant and its flanking introns, read out
with the same duplex dPCR. It tests whether the variant alone shifts donor
choice. It is a **parallel line of evidence, not a fallback**: a minigene
result cannot substitute for the native measurement, because it removes native
chromatin, native intron length, and the endogenous regulatory context.

## Analytical validation, run before any edited clone

### Reference materials

**Full-length, allele-matched in-vitro transcripts** of the two routes,
quantified independently (dPCR against a single-copy reference, not
absorbance). Three mixtures: 1:1, 1:4, 4:1.

Short synthetic templates are not sufficient here and must not be used for the
recovery gate. A gBlock spanning only the junction removes the 226-nt length
difference that is the whole source of the suspected bias, so it would return
a clean recovery while leaving the real bias unmeasured. Short templates
remain useful for probe specificity and for the no-template and RT-minus
controls, where length is irrelevant.

### Candidate architectures and reference-wide sequence specificity

The primary candidate set remains a two-route long-transcript panel, not a
complete four-isoform or allele-specific assay. The common-primer dPCR
architecture yields 176-bp upstream-bypass and 401-bp full-DEL products; the
targeted-RNA-seq architecture yields 354/579 bp. Separate short probe-based
alternatives now yield 168-bp full-exon-DEL and 176-bp upstream-bypass
products. The common and short architectures are compared on the **same
full-length IVT mixtures** under G3; in-silico rankings do not select the
winner. Route specificity of the short alternatives is conferred by their
junction probes, not asserted for both primers.

All 47 unique candidate oligos and 62 primer-pair architectures were screened
with full-length ungapped BLAST alignments (at most two mismatches) against
GENCODE v47 transcripts and the Ensembl 113 GRCh38 primary assembly. Predicted
amplicons additionally require exact primer 3′ five-base ends, correct pair
orientation and a 50–2500-bp product. The selected architectures produced no
predicted non-SRL amplicons under these rules; hits across annotated
ENST00000399609.7, ENST00000537996.1 and ENST00000572111.1 are reported per
oligo in `analysis/prehost_design/rna/specificity/`. This is a sequence screen,
not proof of thermodynamic exclusivity, RT/recovery equivalence or laboratory
specificity. Donor haplotypes still require separate checks.

An INS/DEL allele-specific heterozygous ASE assay and a separate canonical
473 assay belong to the expanded RNA panel. They are useful but do not block
the primary homozygous two-route H1 pilot.

### Limit of detection

Eight-point dilution series of each synthetic template, six replicates per
point. **LoD** is the lowest nominal concentration at which at least 95% of
replicates are positive, fitted by probit. Reported in copies per reaction, by
junction and by assay.

### Limit of quantification

**LoQ** is the lowest concentration at which the coefficient of variation of
the measured concentration is at or below 25% across six replicates. The
bypass fraction is reported only when **both** junctions are at or above their
LoQ in that sample; otherwise the sample is recorded as below quantification,
never as a ratio with an imputed zero.

### Accuracy, which is the gate the length bias fails

Measure the 1:1, 1:4 and 4:1 synthetic mixtures. **Recovery** is the measured
bypass fraction divided by the nominal one. An assay with recovery outside
0.90–1.10 at any of the three mixtures does not become primary, whatever its
precision, because a proportional bias of that size is comparable to the
effects Stage 1 must resolve.

### Precision

- **Within-run CV:** six technical replicates of one RNA, one plate or one
  library prep.
- **Between-run CV:** the same RNA on three separate days by two operators.
- **Between-differentiation CV:** three independent differentiations of the
  unedited parental line. This is the one that matters, because it is the
  variance Stage 1 must see past, and it is the only one that includes
  biological preparation noise.

All CVs are computed on the bypass fraction, not on either junction's counts.

## Go / no-go gates

Prespecified here, before any Stage 0 data exist. Each gate names what happens
on failure; none is a gate that can only pass.

| Gate | Criterion | On failure |
| --- | --- | --- |
| **G1 Expression** | Both junctions at or above LoQ in 3 of 3 independent differentiations of the unedited parental line | The native endpoint is not measurable in this line. Try a second line, then a maturation protocol. If both fail, the native H1 endpoint is amended before Stage 1 and the minigene becomes the primary mechanism evidence, with H1 restated accordingly. |
| **G2 Precision** | Between-differentiation CV of the bypass fraction ≤ 20% | Recompute Stage 1 sample size from the observed CV before any clone is edited. A CV above 20% does not stop the study; it changes n, and the power section is republished. |
| **G3 Accuracy** | Recovery within 0.90–1.10 at all three synthetic mixtures | That assay does not become primary. If no assay passes, Stage 1 does not start until one does. |
| **G4 Primary assay** | Among assays passing G1–G3, the primary is the one with the lowest between-differentiation CV; ties go to dPCR on cost | Decided by this rule, recorded before Stage 1, not chosen after seeing clone data. |
| **G5 Orthogonality** | Bland–Altman limits of agreement between A and B on the same RNA within ±0.10 on the bypass fraction | Stop and resolve. Disagreement beyond this means at least one assay is wrong, and neither is used until the cause is found. |
| **G6 Editing** | Prime-edited clones recovered at the locus with the intended edit and no detected off-target at the prespecified sites | Stage 1 is delayed, not reinterpreted. |

G1 through G5 are assay qualification and involve no edited material. They can
run while the editing route in G6 is being established, which is why Stage 0
is drawn as two parallel tracks rather than one.

## What Stage 0 deliberately does not do

- It does not test H1. The unedited parental line gives one bypass fraction;
  the hypothesis concerns the difference between genotypes.
- It does not establish an expected bypass fraction from public data. The
  public estimate is too uncertain and its sign too labelling-dependent to
  serve as a prior; Stage 0 replaces it with a measured one.
- It does not address protein. The limit of quantification, recovery and
  effect size for direct detection of the 857-aa proteoform are unmeasured,
  and the RNA ratio does not imply them. H2's analytical feasibility is an
  open question that a separate proteomics pilot must answer.

## Reporting

Every LoD, LoQ, recovery and CV in this document is reported with its
confidence interval and its replicate count, whether or not it passes.
Failures are published with the same prominence as passes. The CV estimated
from three differentiations is itself imprecise, so G2 is a screening gate:
the Stage 1 analysis re-estimates variance from the full clone panel and the
final power statement comes from that, not from this one.
