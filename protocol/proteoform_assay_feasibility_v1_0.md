# SRL proteoform assay feasibility (H2) v1.0

**Status:** active module of the modular `2.0-pre-host` plan, drafted 2026-12-20.
The archived v1.2 baseline remains unchanged. This module identifies H2's binding
analytical risk, removes one measurement strategy from the primary position,
and places the proposed replacement behind an early experimental gate. Final
activation requires host-specific approval and an external timestamp before
Stage 1 and confirmatory unblinding.
**Computed by:** [`analysis/proteoform_assay/srl_proteoform_assay.py`](../analysis/proteoform_assay/srl_proteoform_assay.py)
against the checksum-locked UniProt reviewed human proteome.

**What this document does and does not claim.** It does not claim H2's
analytical risk is closed. It claims the risk is now identified, that the
previously assumed method is not supported as a primary readout, that an
alternative is justified in silico, and that the alternative is gated on an
experiment cheap enough to run before a full application is submitted.

## Why this was the binding risk

H1 asks whether the variant changes RNA splicing. H2 asks whether it changes
which protein is made, and only H2 answers the conjecture's actual claim. A
study could succeed completely at H1 and still not answer the question it
exists to ask.

The repository previously carried five hand-picked diagnostic peptides. Hand
picking cannot show that a usable peptide exists, only that someone found one
they liked. This analysis screens the space instead: eight protease rules, up
to two missed cleavages, every peptide of 6 to 40 residues in all four
reconstructed products, scored for uniqueness among the products, uniqueness
in the reviewed human proteome, and observability under **positive-mode
reversed-phase LC-MS**. 108 candidates survived product-level uniqueness.

The screen is prespecified and partial. Negative-mode ESI, other proteases,
semi-specific peptides, middle-down fragments and non-reversed-phase
chromatography lie outside it. Failing it means failing it, not impossibility.

## The geometry

857 is 932 with a single block removed. They share a **404-residue prefix**
and a **453-residue suffix**; the block is **75 residues at positions
405–479**.

```
932   [------- 404 shared -------][-- 75 unique --][------- 453 shared -------]
857   [------- 404 shared -------][------- 453 shared -------]
                                  ^ junction
```

932 can be identified by any peptide lying inside the block. For 857, **only
junction-spanning peptides can be specific**, since every other sequence in
857 also exists in 932. Missed cleavages mean several such peptides exist per
protease, not one.

## Result 1: both sides are marginal, and they differ in burden

No candidate on either side passed the strict viable screen, 932 included. The
two sides therefore cannot be separated by the bucket name, only by how far
each misses:

| | Usable candidates from specific proteases | 1 flag | 3 flags | 4 flags |
| --- | ---: | ---: | ---: | ---: |
| 932 block | 9 | **7** (plus 2 with two flags) | 0 | 0 |
| 857 junction | 9 | **2** | 6 | 1 |

For **932**, the practical target is the tryptic `AEEPEEGHQGR`, flagged only
for hydrophilicity. That is a property of sarcalumenin, a glutamate-rich
calcium-binding protein, not of the selection: the block carries 19 acidic
residues against 8 basic. The answer is a retentive gradient, not a different
peptide. This peptide is the same one the repository had already chosen by
hand, which is a useful independent check on that earlier choice.

## Result 2: positive-mode bottom-up is not supported for 857

The junction candidates fail mostly on charge. Of the nine usable ones, eight
lack any internal basic residue.

| Protease | Junction peptide | Length | Flags |
| --- | --- | ---: | --- |
| GluC | `GGAPQEGGEPQEE` | 13 | **1**: no internal basic residue |
| AspN | `DPQEAEEPQEGGAPQEGGEPQEEETEDANEEAPLR` | 35 | 3: over length, strongly acidic, very hydrophilic |
| GluC | `GGEPQEE` | 7 | 3: no basic residue, strongly acidic, very hydrophilic |
| Trypsin | `EPQEGG…EETEDANEEAPLR` | **53** | outside the screened length range entirely |

The cause is visible in the sequence: the stretch upstream of the junction,
`...QEAEEPQEGGAPQEGGEPQE`, contains **no lysine and no arginine**, so trypsin
has nowhere to cut and produces a 53-residue peptide. GluC cuts often in the
same glutamate-rich stretch and produces short peptides with no charge
carrier.

**Conclusion, stated at the strength the data support:** no viable
junction-specific peptide was identified within the prespecified protease and
observability screen, so conventional targeted bottom-up MS in positive mode
is **not currently supported as a reliable primary readout for SRL-857**.

**But one specific experiment is worth running before concluding more.**
`GGAPQEGGEPQEE` misses on charge alone. Strongly acidic peptides are sometimes
analysed in **negative-mode ESI** on purpose, and the N-terminal amine still
carries a charge in positive mode.

That experiment has to be two experiments, because they answer different
questions. A synthetic standard shows whether the peptide can be *seen*. It
says nothing about whether GluC actually *produces* it from sarcalumenin at a
usable and reproducible yield, and a peptide that cannot be liberated is no
more usable than one that cannot be detected. Gates **P0a** and **P0b** below
separate them, and both must pass before bottom-up returns as a candidate.

## Result 3: the subtraction route is broken, and not by peptide choice

The obvious workaround is to measure total sarcalumenin with a shared-region
peptide and obtain 857 as total minus 932. **This does not work**, and the
reason is structural rather than a matter of finding a better peptide:

- 932 and 486 share a **470-residue prefix**, which contains the entire
  932/857 shared prefix of 404.
- 857 and 473 share the **full 453-residue suffix**.
- 404 + 453 = 857, the whole of the shorter proteoform.

A scan for any stretch of seven residues or more present in both 932 and 857
while absent from both 486 and 473 returns **zero regions**. No shared-region
peptide measures `932 + 857`; every one measures total SRL across all four
products. Therefore:

```
total SRL − 932  =  857 + 486 + 473        not        857
```

Obtaining 857 by subtraction requires independently quantifying 486 and 473 as
well, propagating four assays' error into one endpoint. Product-specific
peptides do exist for 486 and 473, so this is possible, but it is **inference,
not observation**, and the protocol must label it that way rather than present
a difference estimate as a measurement.

## Result 4: intact separation is supported by calculation, not by experiment

| Product | Average mass |
| --- | ---: |
| 932 | 100,830.3 Da |
| 857 | 92,783.9 Da |
| 473 | 54,430.1 Da |
| 486 | 49,136.4 Da |

These are unmodified sequence-only average neutral masses calculated with Pyteomics 5.0.2. The separate monoisotopic values and acquisition-convention requirements are locked in the pre-host mass manifest.

The 932/857 gap is **8,046.4 Da, 7.98% of the intact mass**, and all four
products are separated from each other by mass. That is the real advantage
over the peptide routes: an intact or middle-down measurement is **not subject
to the shared-peptide problem that defeats subtraction**, because it does not
rely on a region being unique to a pair.

The 932/857 pair is the comfortable case. **486 and 473 are separated by only
5,293.7 Da**, about a tenth of either mass, which is a far harder assignment
at 50 kDa with glycan heterogeneity present. Note also that the 473-residue
product is the heavier of the two, so residue count is not a safe proxy for
mass order anywhere in this system.

A further caution for any recombinant standard: the sequon at residue 294 is
present in the GRCh38-derived sequence, which reads `N-Q-S` at 294 to 296, and
absent from reviewed UniProt `Q86TD4-1`, which carries S294 and A296. A
construct ordered against the UniProt entry therefore carries **three
potential N-glycosylation sequons instead of four**, and the two substitutions
change the unmodified sequence mass as well. Actual site occupancy, glycan
composition and intact mass must be measured rather than inferred from the
sequon count. The divergence at these positions is already recorded in the
sequence audit, so it is known rather than new, but it reaches the intact
measurement directly and decides whether a standard and the donor protein are
interchangeable. That does not affect the primary
endpoint, but it matters in two places: if the four-assay fallback of Result 3
is ever used, and if the intact method is also relied on to control the other
two products. The laboratory should therefore demonstrate resolution of **all
four** forms, not only the pair, before either of those is planned on.

Both proteoforms carry the **same four N-X-S/T sequons**, and none lies inside
the deleted block, so no glycosylation site is lost with the block. That is a
reason to expect deglycosylation to behave comparably on the two forms. It is
**not** a demonstration that it does: a sequon marks a potential site, not its
occupancy, glycan composition, or accessibility to PNGase F. Occupancy,
deglycosylation completeness and recovery must be measured **on each form
separately**, and gates P2 and P3 require exactly that.

Everything in this section is a calculation on unmodified sequences. It says
nothing about whether a particular laboratory can enrich sarcalumenin from a
cardiomyocyte lysate, solubilise it, deglycosylate it to completion, acquire
spectra of sufficient quality at native abundance, and deconvolute them
quantitatively. **Feasibility here is demonstrated in principle and
unvalidated in practice.**

## Recommended assay architecture

This moves bottom-up targeted proteomics out of the primary position.

1. **Primary candidate: intact or middle-down LC-MS after deglycosylation.**
   The endpoint is 857/(932+857) from deconvoluted intact spectra. It is the
   only modality in which 857 is observed rather than inferred, and the only
   one immune to the shared-peptide problem.
2. **Orthogonal: PRM on `AEEPEEGHQGR` with a heavy isotope-labelled
   standard**, quantifying 932 specifically and anchoring the intact
   measurement's 932 arm.
3. **If the intact route fails:** 857 is available only as
   `total − 932 − 486 − 473`, requiring product-specific PRM assays for 486
   and 473 as well. Four assays, four error terms, and an inferred endpoint
   that must be reported as inference.
4. **Not recommended as a primary readout:** the junction peptide in positive
   mode, and any `total − 932` subtraction, which measures the wrong quantity.

## Go / no-go gates

| Gate | Criterion | On failure |
| --- | --- | --- |
| **P0a** | Synthetic `GGAPQEGGEPQEE`: response, retention and fragmentation in positive **and** negative mode, a concentration series in a matrix-matched sample, repeatability and a preliminary LoQ, preferably against a heavy-labelled standard | The peptide cannot be detected. Bottom-up is closed for 857 regardless of digestion, and P0b need not be run. |
| **P0b** | **Digestion yield**: the same peptide liberated by GluC from recombinant SRL or an equivalent substrate, with yield and between-digest reproducibility quantified | The peptide can be seen but not reliably produced, so bottom-up is still not a usable readout. A positive P0a alone does not give a working assay. |
| **P1** | Both intact masses resolved and assigned on a **recombinant 932/857 mixture**, and the intact workflow applied to **both parental backgrounds**, with 486 and 473 included as interference and specificity controls so neither is mis-assigned as 932 or 857 | The intact workflow does not resolve the forms. Revisit modality before any editing. |
| **P2** | Deglycosylation completeness verified **separately for each form**, and enrichment recovery measured rather than assumed | The ratio is biased by an unmeasured step. Not quantitative until fixed. |
| **P3** | Recovery within 0.90–1.10 across 1:1, 1:4 and 4:1 recombinant mixtures; LoQ at 25% CV reached at native abundance, not only in standards | Enrichment or input must increase before Stage 1; sample numbers recalculated. |
| **P4** | PRM on `AEEPEEGHQGR` agrees with the intact 932 arm within ±15% | One of the two is wrong; resolve before use. |
| **P5** | Between-differentiation CV of the ratio ≤ 25% across three independent differentiations | Recompute H2 sample size from the observed CV before editing clones. |

**P1 deliberately does not require both forms in one parental line.** Native
INS/INS and DEL/DEL backgrounds can carry genuinely different baseline levels
of 932 and 857, and 486 arises only from the INS allele, so the absence of one
form in one line is a fact about that line, not a failure of the assay.
Resolution is therefore demonstrated on a recombinant mixture, where both
forms are known to be present, and the workflow is then applied to both
backgrounds.

P0a, P0b and P1 are answerable **on synthetic standards, recombinant protein
and the unedited parental lines, with no editing**, and should be answered
before a full application is submitted.

## What this changes in the application

H2 was never power-limited in the way H3 is. Its constraint is analytical, and
until the protein effect size and the between-batch assay variance are
measured, **H2's final power is undetermined** rather than adequate. The
correct wording is that H2 carries an additional analytical-feasibility
constraint whose resolution is pending, not that H2 is well powered.

No protein effect size is inferred from the RNA ratio.

## Status of H2

| | |
| --- | --- |
| Computational sequence screen | done |
| Candidate measurement modality selected | done, in silico |
| P0a, negative-mode check on the best junction peptide | not done |
| P0b, GluC digestion yield for that peptide | not done |
| Resolution on recombinant mixture and parental lines | not done |
| Recovery, LoQ and reproducibility validated | not done |
| 932/857 measured in experimental cells | no data |

## Limits

- Observability is predicted from sequence, not measured. A flagged peptide
  can work in practice and an unflagged one can fail in the matrix.
- The screen is prespecified and partial; failing it is not proof of
  impossibility.
- Uniqueness is tested against reviewed human entries and isoforms only.
- No post-translational modification is modelled beyond flagging liabilities.
  Sarcalumenin is glycosylated, and glycosylation can mask a peptide entirely.
- Protease specificity is treated as perfect, which it is not.
- Intact masses are unmodified averages. What the calculation supports is the
  **separation** between products, not any absolute mass.
- No top-down fragmentation efficiency is modelled. A 100 kDa glycoprotein is
  not a routine top-down target, and the host's instrument decides whether
  middle-down is needed instead.

## Reproducing

```
python3 analysis/download_reference_proteome.py --output <path>/uniprot_human.fasta
python3 analysis/proteoform_assay/srl_proteoform_assay.py --proteome <path>/uniprot_human.fasta
```

The proteome is checksum-locked and committed as `reference/snapshots/uniprot_human_reviewed.fasta.gz`. All written numbers are
rounded half-up on their decimal representation with sums via `math.fsum`, so
outputs do not depend on summation order or on the platform's
round-half-to-even behaviour. Outputs, the code hash and the interpreter
version are recorded in `analysis/proteoform_assay/provenance.json` and
enforced by `analysis/consistency_tests.py`.
