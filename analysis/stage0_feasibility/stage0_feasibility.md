# Stage 0 feasibility: SRL donor competition in public RNA-seq

**Status:** exploratory analysis of third-party public data. Does not modify
PREREG v1.2, H1–H4, endpoints, or decision rules.
**Source:** Snaptron `srav3h` (public SRA junction index), queried 2026-12-19.
**Region:** chr16:4,204,000–4,209,000 (GRCh38, minus strand), junctions seen in
at least 20 samples.

## Correction notice

An earlier version of this report stated that hiPSC-CMs and adult myocardium
use the competing donors in "the same proportions", citing pooled long-exon
shares of 18.79% and 18.78% and a non-significant Mann–Whitney test. That
conclusion is withdrawn. It did not survive three checks that should have been
run before it was written:

1. **Pooling weights by depth.** The two-decimal agreement was a property of
   read-pooled ratios, in which a few deep samples dominate. Computed per
   sample, the long-exon share difference is +0.008 with a 95% bootstrap
   interval of [−0.030, +0.054].
2. **A non-significant rank test is not equivalence.** No equivalence margin
   was prespecified, so none can be claimed. Worse, the choice of test drove
   the conclusion: the per-sample *mean* bypass fraction differs by −0.117
   with an interval that excludes zero, while the medians coincide at 0.250
   and Mann–Whitney returns p = 0.154.
3. **Samples are not independent units.** The 57 hiPSC-CM samples that pass
   the depth filter come from 8 studies, 18 of them from one. The effective
   unit count is the study count.

A fourth problem is the group labelling itself; see "Classification
sensitivity" below.

## What the three junctions look like

All three share the acceptor at chr16:4,204,634 and all three are annotated.
Snaptron reports the first intronic base, so its 4,204,635 is the boundary
written 4,204,634 elsewhere in this repository.

| Junction | Snaptron coordinates | Product | Samples | Reads |
| --- | --- | --- | ---: | ---: |
| Full long exon | chr16:4204635-4206726 | 932 aa (DEL) / 486 aa (INS) | 5,544 | 74,582 |
| Upstream bypass | chr16:4204635-4206952 | 857 aa | 3,853 | 28,256 |
| Long exon skipped | chr16:4204635-4242006 | short isoform | 11,370 | 491,779 |

## What holds

**All three competing junctions are annotated and detected in public hiPSC-CM
data.** 53.8% of the 707 hiPSC-CM samples carry at least one long-exon read.
The splice choice the project cares about is present in the model system.

**Junction depth in hiPSC-CM is far below adult myocardium.** Median SRL
junction depth is 2 in hiPSC-CM against 82.5 in adult heart, and 8.1% against
89.1% of samples reach depth ≥ 20.

| Group | n | Studies | % with long-exon read | Median depth | % depth ≥ 20 |
| --- | ---: | ---: | ---: | ---: | ---: |
| iPSC/ESC-derived CM | 707 | 37 | 53.8 | 2 | 8.1 |
| Adult heart / myocardium | 1,546 | 59 | 93.5 | 82.5 | 89.1 |
| Fetal heart | 86 | 16 | 84.9 | 44 | 67.4 |
| Skeletal muscle | 1,997 | 75 | 80.8 | 47 | 72.7 |

Fetal heart sits with the tissues, not with the hiPSC-CMs, so the shortfall
tracks the preparation rather than developmental stage.

## What does not hold

Restricted to samples at depth ≥ 20, per sample:

| Metric | hiPSC-CM | Adult heart | Difference of means | 95% CI |
| --- | ---: | ---: | ---: | --- |
| Long-exon share | 0.1985 (n=57) | 0.1905 (n=1,377) | +0.0080 | [−0.0300, +0.0538] |
| Bypass fraction | 0.3103 (n=54) | 0.4273 (n=1,330) | −0.1170 | [−0.1903, −0.0345] |

The long-exon interval spans roughly four percentage points either way, which
excludes nothing of interest. The bypass interval excludes zero. Neither
result supports a claim that the two systems route the donor alike; the first
is uninformative and the second points the other way.

### The one interval that excluded zero is not robust across endpoint definitions

The bypass fraction above is a fraction of long-exon reads only, since those
are the two routes competing for the same donor. Taken instead as a fraction
of **all** SRL junction reads, which folds in exon skipping, the comparison
gives **+0.0066** with a 95% interval of **[−0.0100, +0.0253]**: the sign
flips and the interval covers zero.

| Denominator | hiPSC-CM | Adult heart | Difference | 95% CI |
| --- | ---: | ---: | ---: | --- |
| Long-exon reads only (n = 54 / 1,330) | 0.3103 | 0.4273 | −0.1170 | [−0.1903, −0.0345] |
| All SRL junction reads (n = 57 / 1,377) | 0.0596 | 0.0530 | +0.0066 | [−0.0100, +0.0253] |

The first row **is** the primary result above, reused rather than
re-estimated. Only the second is an independent estimate. The two rows also
differ in n, because a sample with no long-exon read at all has no bypass
fraction under the first denominator but does have one under the second.

**These are two estimands, not one estimand measured two ways.** The long-exon
denominator asks which of the two routes competing for the same donor is
taken, which is the mechanistic question, and it remains the natural primary
ratio. The all-junction denominator additionally folds in exon skipping, a
different splice decision, across a different set of samples. The second
therefore does not refute the first.

What the disagreement does establish is weaker and still worth stating: **the
apparent difference is not robust across endpoint definitions and sample
inclusion rules, and neither analysis supports a population-level
donor-routing claim.** Combined with the sign flip under sample-level
labelling and the eight-study effective sample size, nothing here establishes
a difference in how the two systems route the donor, and nothing establishes
their equivalence either.

Collapsing to one value per study, the bypass difference is −0.1404 with a 95%
interval of [−0.2957, +0.0196] across 8 hiPSC-CM studies and 41 heart studies.

### Classification sensitivity

Group labels come from keyword matching over free-text SRA metadata. Taking
labels from sample-level fields only, and dropping the study title, reassigns
**106 of 707** hiPSC-CM samples, **53** of them to adult heart. That is the
contamination route a shared study title opens: a study containing both
hiPSC-CMs and tissue can pull a tissue sample into the hiPSC-CM group. Under
that stricter labelling only 20 hiPSC-CM samples pass the depth filter and the
bypass difference **flips sign** to +0.0157, 95% CI [−0.1475, +0.1796].

Both labellings are reported in `junction_feasibility.json`; neither is
privileged. The sign of the effect is not determined by these data.

## What this means for assay choice

Depth, not biology, is the binding constraint for a public-data reading of
this locus, and it is a real constraint: three quarters of public hiPSC-CM
samples sit at 1–4 SRL junction reads.

It does **not** follow that RNA-seq cannot support the Stage 0 endpoint at any
sequencing budget. The data refute that: 57 hiPSC-CM samples reach depth ≥ 20,
15 reach ≥ 50, 10 reach ≥ 100, and the deepest reaches 253. What these numbers
justify is a **more sensitive primary assay** — junction-specific dPCR, with
targeted RNA-seq as the orthogonal confirmation — not a claim of impossibility.
Choosing dPCR is an efficiency argument, and should be written as one.

How that assay is qualified, and the go/no-go gates it has to clear before
Stage 1, are specified in
[`protocol/stage0_assay_plan_v1_0.md`](../../protocol/stage0_assay_plan_v1_0.md).

The best available public reference remains "A Comparative Assessment of iPSC
Derived Cardiomyocytes with Heart Tissues in Humans" (18 samples past the
depth filter), which measures both cell types under one protocol.

## Limits

- Snaptron counts are not normalized to library size. Absolute depth
  comparisons across groups are confounded by sequencing depth; shares
  computed within SRL are not.
- A sample enters a junction record only with at least one read, inflating the
  apparent long-exon share in the lowest depth bins through selection.
- The depth filter selects a subset, not a representative sample of
  preparations: 57 of 707 hiPSC-CM and 1,377 of 1,546 adult heart samples.
- Samples within a study share donors, protocol and library preparation.
- Group labels are approximate; see "Classification sensitivity".
- Studies are grouped by `study_key` throughout, including the study-level
  comparison and the group summary. On this snapshot the study-level
  comparison is unchanged from grouping by title; title normalisation reduces
  the `other` group from 1,209 to 1,207 study keys.
- `study_key` is a hash of the study title, not an
  accession. Snaptron's `study` and `external_id` fields are empty throughout
  this snapshot and only 47 of 13,393 samples carry an SRP-style accession
  anywhere in their metadata, so no real accession is available. Two studies
  sharing a title would collapse into one key.
- These are third-party lines and protocols, not this study's donor
  backgrounds. Nothing here measures a line the project will use.
- Snaptron is dynamic. A later re-run may index more samples; treat a changed
  result as a new dated analysis, not a silent replacement.

## Reproducing

```
python3 analysis/stage0_feasibility/srl_junction_feasibility.py
```

Cached Snaptron responses live in `.cache/` and are not committed. Outputs and
the code hash are recorded in `provenance.json`; `analysis/consistency_tests.py`
checks that this dated snapshot reproduces, and deliberately does not assert
any scientific conclusion.
