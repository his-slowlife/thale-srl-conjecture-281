# SRL proteoform assay: technical brief for a proteomics facility

**What is being asked:** two short, independent feasibility experiments on
synthetic and recombinant material. No cells, no editing, no commitment to the
larger study. Either can be run alone, and they are more useful run in
parallel than in sequence.

**Why it is being asked now:** the study they belong to has a protein endpoint
that has never been shown to be measurable. We would rather find that out on a
synthetic peptide than after a year of cell work. The full reasoning is in
[`protocol/proteoform_assay_feasibility_v1_0.md`](../protocol/proteoform_assay_feasibility_v1_0.md);
the in-silico screen behind it is in
[`analysis/proteoform_assay/`](../analysis/proteoform_assay/).

---

## Background in one paragraph

Human sarcalumenin (SRL, UniProt Q86TD4) is produced as four reconstructed
products in this system. The two that matter are **932 aa** and **857 aa**.
They are identical except for a single internal **75-residue block at
positions 405 to 479**: 857 is 932 with that block removed. A common germline
variant is hypothesised to shift which of the two is made. Measuring that
shift is the endpoint.

An exhaustive in-silico screen (eight protease rules, up to two missed
cleavages, every 6 to 40 residue peptide, uniqueness checked against the
reviewed human proteome) found **no peptide that is both specific to 857 and
comfortable under positive-mode reversed-phase LC-MS**. The obstacle is
compositional: the region upstream of the junction contains no lysine and no
arginine, so the fully tryptic junction peptide is 53 residues, and the
shorter alternatives from other proteases are almost entirely acidic.

Subtraction does not rescue it. The other two products share the relevant
regions, so `total SRL − 932` equals `857 + 486 + 473`, not 857.

That leaves two candidate routes, and the two tasks below test one each.

---

## Task A: can the junction peptide be seen and produced?

**Target peptide:** `GGAPQEGGEPQEE`, released by **Glu-C in ammonium
bicarbonate** (cleavage after E only), 13 residues, **monoisotopic
1283.5266 Da**. It is unique to 857 among the four products and unique in the
reviewed human proteome. Its single liability is charge: **four glutamates, no
basic residue at all**, so the only proton it can reliably hold in positive
mode is on the N-terminal amine.

This splits into two questions that are easy to conflate.

**A1, detection.** Synthetic standard, analysed in **positive and negative
mode**. We would like retention behaviour, fragmentation quality, a
concentration series in a matrix-matched background, repeatability, and a
preliminary LoQ. A heavy-labelled version would make the series far more
informative if budget allows.

**A2, production.** The same peptide liberated by **GluC digestion of
recombinant SRL** or an equivalent substrate, with **yield and
between-digest reproducibility** quantified.

A1 alone does not give a working assay. A peptide that ionises beautifully but
is released at 5% yield with 40% variability is not a readout. If A1 fails,
A2 is unnecessary.

---

## Task B: can the two proteoforms be separated intact?

| Product | Average mass |
| --- | ---: |
| 932 | 100,830.3 Da |
| 857 | 92,783.9 Da |
| 473 | 54,430.1 Da |
| 486 | 49,136.4 Da |

These are unmodified sequence-only **average neutral masses** calculated with Pyteomics 5.0.2. Monoisotopic masses and acquisition-specific conventions are separated in the [Proteomics Pilot RFQ v1.0](proteomics_pilot_RFQ_v1_0.md) and its mass manifest.

The 932/857 gap is **8,046.4 Da**, about 8% of the intact mass. Intact or
middle-down LC-MS is not subject to the shared-region problem above, because
it does not depend on any region being unique to a pair. That is the argument
for it, and it is an argument from arithmetic, not from data.

**What we would like demonstrated:** both masses resolved and correctly
assigned on **recombinant 932 and 857**, alone and in mixtures at 1:1, 1:4
and 4:1, with **486 and 473 included as interference controls** so that
neither can be mis-assigned as one of the pair.

Note that the other two products are separated by only **5,293.7 Da**, about
a tenth of either mass, and that the 473-residue product is the heavier of
them. The primary pair is the easy case; if the method is ever to control all
four, that narrower gap is where it will be tested.

Both proteoforms carry four predicted N-glycosylation sequons, none of which
falls inside the 75-residue block. Equal sequon count is **not** equal
glycosylation, so if deglycosylation is used, completeness should be
established for each form separately rather than assumed common.

**One of those four sequons is sequence-dependent, which matters for whatever
construct is expressed.** The GRCh38-derived sequence reads `N-Q-S` at
residues 294 to 296 and is a sequon. Reviewed UniProt `Q86TD4-1` carries
S294 and A296 at those positions and is **not**. Expressing the UniProt
sequence therefore gives a protein with **three potential N-glycosylation
sequons instead of four**, and the two amino-acid substitutions also change
the unmodified sequence mass.

What that does to the measurement is **not** predictable from the sequon count:
actual site occupancy, glycan composition and intact mass have to be measured,
not inferred. The point is only that the standard and the donor protein may
not be interchangeable, and that this should be established rather than
assumed. We can supply either sequence; the choice should be deliberate rather
than inherited from whichever database the construct was ordered against, and
donor material should be haplotype-sequenced at this position.

---

## What the outcome decides

| Result | Consequence |
| --- | ---: |
| A passes | Bottom-up returns as a candidate for direct 857 measurement |
| A fails, B passes | Intact or middle-down becomes the primary readout |
| Both fail | The protein endpoint is deferred rather than quietly weakened |

The third outcome is a real one and the reason for running this before rather
than after. A study should not be proposed as though its protein endpoint were
secured when no one has yet shown it can be measured.

---

## What we provide and what we are asking for

**Provided:** the full in-silico screen with its provenance and checksums, all
peptide candidates with their scores, predicted masses and sequon positions,
protein sequences, and the reasoning for every exclusion. The executable
[proteomics execution pack](../analysis/prehost_design/proteomics/) adds
construct specifications, recombinant-mixture layouts, theoretical transition
candidates and empty result schemas. Everything is versioned and reproducible
from a fixed snapshot.

**Asked for:** instrument time and expertise for the two tasks above, and a
frank assessment. A negative result is a useful result here and will be
published as one.

**Not asked for:** cell culture, genome editing, or any commitment beyond the
feasibility work. Those decisions follow the answer rather than precede it.

Reagents to be arranged with the facility:

- a synthetic `GGAPQEGGEPQEE` standard, heavy-labelled if budget allows, for A1
- recombinant SRL or an equivalent GluC substrate for A2
- recombinant 932 and 857 protein for B
- **standards for the 486 and 473 products, or an agreed equivalent
  interference-control plan**, since task B asks for them as specificity
  controls and they are otherwise missing from this list

Contact: Sergei Goriachev, independent researcher, hello@sergeigoriachev.com
