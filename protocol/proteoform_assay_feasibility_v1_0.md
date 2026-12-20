# SRL proteoform assay feasibility (H2) v1.0

**Status:** new protocol document, drafted 2026-12-20. It does not modify
PREREG v1.2, H1–H4, endpoints, or decision rules. It settles which measurement
modality H2 can be built on, and it changes the recommended one.
**Computed by:** [`analysis/proteoform_assay/srl_proteoform_assay.py`](../analysis/proteoform_assay/srl_proteoform_assay.py)
against the checksum-locked UniProt reviewed human proteome.

## Why this was the binding risk

H1 asks whether the variant changes RNA splicing. H2 asks whether it changes
which protein is made. Only H2 answers the conjecture's actual claim, and
nothing in the package so far established that the two proteoforms can be told
apart in real material. A study could therefore succeed completely at H1 and
still not answer the question it exists to ask.

The repository previously carried five hand-picked diagnostic peptides. Hand
picking cannot show that a usable peptide exists, only that someone found one
they liked. This analysis enumerates the space instead: eight proteases, up to
two missed cleavages, every peptide of 6 to 40 residues in all four
reconstructed products, scored for uniqueness among the products, uniqueness
in the reviewed human proteome, and the physicochemical properties that decide
whether a peptide can be seen at all. 108 candidates survived product-level
uniqueness and were scored.

## The geometry, which makes the two directions completely different

857 is 932 with a single block removed. The two share a **404-residue prefix**
and a **453-residue suffix**; the block is **75 residues at positions 405–479**.

```
932   [------- 404 shared -------][-- 75 unique --][------- 453 shared -------]
857   [------- 404 shared -------][------- 453 shared -------]
                                  ^ junction
```

This asymmetry is the whole problem:

- **932** can be identified by any peptide lying inside the 75-residue block.
  There are many, and the protease can be chosen to suit.
- **857** can be identified by exactly **one peptide per protease**: the one
  spanning the junction. Every other sequence in 857 also exists in 932. If
  that one peptide is unobservable, 857 cannot be measured directly at all.

## Result 1: 932 is directly measurable bottom-up

Nine peptides from specific proteases lie inside the block and are unique in
the reviewed human proteome. Three are tryptic:

| Missed cleavages | Peptide | Length |
| ---: | --- | ---: |
| 0 | `AEEPEEGHQGR` | 11 |
| 1 | `GAQPGPEELNTESMGSETLDMKAEEPEEGHQGR` | 33 |
| 2 | `DRGAQPGPEELNTESMGSETLDMKAEEPEEGHQGR` | 35 |

The fully cleaved `AEEPEEGHQGR` is the practical target, and it is the same
peptide the repository had already chosen by hand, which is a useful
independent check on that earlier choice.

All of these score **marginal** rather than viable, on hydrophilicity and
acidity. That is a property of sarcalumenin, not of the peptide selection:
it is a glutamate-rich calcium-binding protein, and the block itself carries
19 acidic residues against 8 basic ones. The answer is a retentive gradient or
mixed-mode chromatography, not a different peptide, because there is no
less acidic peptide to move to.

## Result 2: 857 is **not** measurable bottom-up

Fifteen junction candidates were found across the eight proteases. **None is
viable.** The failure is structural, not a matter of trying harder:

| Protease | Junction peptide | Length | Verdict |
| --- | --- | ---: | --- |
| Trypsin | `EPQEGGDLQEAEESQEGGDPQEAEEPQEGGAPQEGGEPQEEETEDANEEAPLR` | **53** | outside routine bottom-up range entirely |
| AspN | `DPQEAEEPQEGGAPQEGGEPQEEETEDANEEAPLR` | 35 | too long, 40% acidic, GRAVY −2.01 |
| GluC | `GGEPQEE` | 7 | **no basic residue at all**: will not ionise or fragment usefully |
| Elastase-like | `EPQEEETEDANEEAPLRDRSHI` | 22 | the only physicochemically plausible one, but elastase is non-specific and cannot give a reproducible peptide inventory for quantitation |

The cause is visible in the sequence: the stretch upstream of the junction,
`...QEAEEPQEGGAPQEGGEPQE`, contains **no lysine and no arginine**, so trypsin
has nowhere to cut and produces a 53-residue peptide. GluC cuts too often in
the same glutamate-rich stretch and produces a 7-residue peptide with no
charge carrier. There is no protease that cuts at the right distance on both
sides.

**This is the finding that matters.** A conventional targeted-proteomics plan
for H2 would have failed in the laboratory, after the money was committed.

## Result 3: the intact-mass route does work

| | Average mass |
| --- | ---: |
| 932 proteoform | 100,831.4 Da |
| 857 proteoform | 92,784.9 Da |
| **Difference** | **8,046.5 Da, 7.98% of the intact mass** |

An 8 kDa gap at 100 kDa is separated comfortably by any high-resolution
intact measurement, and it does not depend on a peptide ionising well.

The usual objection to intact measurement of a glycoprotein is that glycan
heterogeneity smears the peaks and that differential glycosylation biases the
comparison. Neither applies in a way that confounds the ratio here: both
proteoforms carry the **same four N-X-S/T sequons**, and **none of them lies
inside the deleted block**. Deglycosylation therefore acts identically on the
two forms and cannot tilt the measurement toward either.

## Recommended assay architecture

This inverts the previous plan, in which bottom-up targeted proteomics was
primary.

1. **Primary: intact or middle-down LC-MS after deglycosylation.** Enrich
   sarcalumenin, remove N-glycans with PNGase F (plus sialidase if required),
   and measure the two intact masses. The endpoint is the 857/(932+857) ratio
   from deconvoluted intact spectra. This is the only modality that observes
   857 directly.
2. **Orthogonal: PRM on `AEEPEEGHQGR` with a heavy isotope-labelled
   standard.** This quantifies 932 specifically and precisely, and anchors the
   intact measurement's 932 arm.
3. **Total-protein anchor:** a peptide from the shared 404-residue prefix or
   453-residue suffix, also by PRM with a heavy standard, giving total
   sarcalumenin. 857 can then be cross-checked as total minus 932.
4. **Explicitly not used:** the junction peptide by bottom-up MS, in any of
   its forms, as a quantitative endpoint.

Note what (3) means: if the intact route fails in the host's hands, 857 is
only available **by difference**, which is inference, not observation, and
carries the combined error of two assays. The protocol must say so rather than
present a difference estimate as a measurement.

## Validation targets, before any edited clone

Measured on the unedited parental line and on recombinant or synthetic
standards, with the same discipline as the
[Stage 0 assay plan](stage0_assay_plan_v1_0.md):

- **Linearity and recovery** of the intact ratio across 1:1, 1:4 and 4:1
  mixtures of recombinant 932 and 857, recovery within 0.90–1.10.
- **Limit of quantification** for each form, defined at 25% CV, reported in
  fmol on column and in copies per cardiomyocyte equivalent.
- **Deglycosylation completeness** verified on both forms separately, since
  incomplete removal shifts mass and would be read as the wrong proteoform.
- **Enrichment recovery** measured, not assumed, because an enrichment step
  that favours one form biases the ratio directly.
- **Between-differentiation CV** of the ratio across three independent
  differentiations.

## Go / no-go gates

| Gate | Criterion | On failure |
| --- | --- | --- |
| **P1** | Both intact masses resolved and assigned in the parental line | 857 is not directly observable in this material. H2 is restated as a difference measurement, explicitly labelled as inference, or deferred. |
| **P2** | Recovery within 0.90–1.10 on all three recombinant mixtures | The intact route is not quantitative. Do not proceed to clones on it. |
| **P3** | LoQ reached at the native abundance of the parental line, not only in standards | Enrichment or input must increase before Stage 1; sample numbers are recalculated. |
| **P4** | PRM on `AEEPEEGHQGR` agrees with the intact 932 arm within ±15% | One of the two is wrong; resolve before use. |
| **P5** | Between-differentiation CV of the ratio ≤ 25% | Recompute H2 sample size from the observed CV before editing clones. |

P1 is the gate that this document exists to put in front of the money. It is
answerable on the parental line alone, with no editing, and it should be
answered **before** a full application is submitted, not after.

## What this changes in the application

The claim that H2 is "not power-limited" remains true and remains beside the
point. H2's constraint was never power; it was whether the measurement exists.
This analysis shows that it does, but not by the route previously assumed, and
only through a modality with its own recovery and enrichment risks that are
still unmeasured.

Until P1 and P2 are answered, H2's analytical feasibility should be described
as **demonstrated in principle and unvalidated in practice**, and no protein
effect size should be inferred from the RNA ratio.

## Limits

- Observability is predicted from sequence, not measured. A peptide passing
  this screen can fail in the matrix, and a marginal one can occasionally work.
- Uniqueness is tested against reviewed human entries and isoforms only.
  Unreviewed entries, contaminants and variant peptides are not covered.
- Intact masses are unmodified averages. Real material carries glycans,
  disulfides and other modifications, so the observed masses will differ. What
  the calculation supports is the **separation** between the forms, not either
  absolute value.
- Protease specificity is treated as perfect, which it is not. Semi-specific
  and non-specific peptides are not enumerated.
- No top-down fragmentation efficiency is modelled. A 100 kDa glycoprotein is
  not a routine top-down target, and the host's instrument decides whether
  middle-down is needed instead.

## Reproducing

```
python3 analysis/download_reference_proteome.py --output <path>/uniprot_human.fasta
python3 analysis/proteoform_assay/srl_proteoform_assay.py --proteome <path>/uniprot_human.fasta
```

The proteome is checksum-locked and not committed. Outputs and the code hash
are recorded in `analysis/proteoform_assay/provenance.json` and enforced by
`analysis/consistency_tests.py`.
