# Objections and answers — for a reviewing PI

**Version 1.0, 24 December 2026.** Companion to the [host review packet](host_review_packet.md).

This document collects the objections a sceptical cardiac, stem-cell or proteomics PI
is most likely to raise, and answers each one. Where the honest answer is "you are
right and we cannot fix that before your lab runs the experiment", it says so. An
objection that only has a reassuring answer is not worth printing.

Every number below is traceable to a file in this repository. Where a claim rests on
the original conjecture rather than on something recomputed here, it is marked
**not independently reproduced**.

---

## A. The hypothesis

### A1. "The variant is homozygous in a quarter to a third of people. If it mattered, we would already know."

Partly right, and it constrains the claim rather than killing it.

The recomputed genotype counts are **17,298/75,984 = 22.7653%** INS/INS in gnomAD v4.1.1
genomes and **46,065/152,292 = 30.2478%** in exomes
([evidence audit](../analysis/evidence_audit/conjecture_281_evidence_audit.md)). At that
frequency a large effect on resting cardiac function is excluded by observation alone.

The claim is correspondingly modest. The largest verified human association is
**+0.0267 SD and +0.2097 ms of QRS duration** for DEL in Young et al.'s multi-ancestry
variant-specific analysis (**N = 142,414**, p = **2.487×10⁻¹²**). A fifth of a millisecond
is not a disease. It is, however, a reproducible directional signal at a locus whose
protein product sits on the SERCA2a regulatory axis, and it is exactly the size of
effect one expects if the consequence is a change in calcium-handling *reserve* rather
than in baseline function.

That is why H3 is tested under **chronic tachycardic pacing** and not at rest, and why
the geroscience framing in the README is labelled an interpretation rather than a
finding. If the reviewer's position is "a common variant with a sub-millisecond ECG
effect cannot be worth nine months", that is a judgement about priority, not about
validity, and it should be said plainly at the first call.

### A2. "The whole thing rests on an allele-specific ratio of 0.39 that you did not reproduce."

Correct, and it is the single largest hole in the preliminary evidence.

The 0.39 long-exon allelic ratio, the underlying splice-read counts, and the long-read
classifications are listed in the claim matrix as **not independently recomputed**,
pending exact sample manifests and read-level code. The outstanding inputs are itemised
in the [data request](../analysis/evidence_audit/data_request_conjecture_281.md), which
has not been sent.

What follows from that is a design decision, not an excuse. **Stage 0 does not inherit
the 0.39 figure.** Gate G1 measures both competing junctions directly in the host's own
unedited parental line, and Stage 1 measures the bypass fraction in reciprocally edited
isogenic clones. If the published ratio is wrong, the experiment says so. The 0.39 value
is used in exactly one place downstream: as the argument that 20% is a conservative
*detection floor* rather than the expected effect, since 0.39 implies roughly a 61%
reduction.

### A3. "Your own splice predictions move the donor from 0.44 to 0.30. That is noise."

The magnitudes are small and uncalibrated for single-base deletions; the direction is
consistent.

At the alternative exon start `chr16:4206953`, SpliceAI donor probability goes from
**0.443341 REF to 0.301954 DEL**, and Pangolin heart P(splice) from **0.160918 to
0.120462**, negative in all four Pangolin tissue outputs. Both models also predict
*strengthening* of the full-exon donor at `chr16:4206727`. MMSplice gives a near-zero
exon-inclusion delta, which is not a test of the upstream junction at all.

The [triangulation report](../analysis/model_predictions/splice_triangulation/splice_triangulation.md)
states that indel padding artifacts and the cross-tissue nature of the standard Pangolin
CLI are unresolved, and that matched one-base-deletion controls are still required. These
outputs are listed as supplementary and cannot alter H1–H4 or any decision rule. They
motivate a junction assay; they are not evidence for one outcome.

### A4. "Sarcalumenin knockout mice are close to normal. This mechanism is compensated."

Whole-gene knockout and a shift in the ratio of long-form proteoforms are different
perturbations, and the project does not treat the mouse literature as support.

The evidence audit keeps the distinction explicit and adds Jiao et al. 2012 as the
directly relevant aging-related SRL/SERCA2a work. The human hypothesis is that the
reference `INS` allele, relative to `DEL`, reduces intact 932-aa product and increases
a predicted 857-aa product with an altered acidic Ca²⁺-buffering region — a change in
the composition of the long form, with the 473-aa short form unaffected. A knockout
removes all of it. Compensation to loss does not predict the consequence of
substitution.

This remains an argument for why the mouse data do not refute the hypothesis. It is not
positive evidence, and nothing in this repository shows that the 857-aa product exists
in a cell.

---

## B. Feasibility — the part that decides whether to take this on

### B1. "Median two junction reads per sample. You cannot measure this."

In bulk RNA-seq, agreed. That is why bulk RNA-seq is not the primary assay.

The [Stage 0 feasibility analysis](../analysis/stage0_feasibility/stage0_feasibility.md)
found the long exon expressed in hiPSC-CM — **53.8% of 707 samples carry at least one
long-exon read** — at a **median depth of 2 junction reads per sample**. The binding
constraint is sequencing depth, not absence. The conclusion drawn is that **junction
duplex dPCR, not bulk RNA-seq, is the primary Stage 0 assay**, with targeted amplicon
RNA-seq as the orthogonal method and a minigene running in parallel.

The earlier claim of equivalence with adult myocardium was **withdrawn**: the one interval
excluding zero was not robust across endpoint definitions and sample-inclusion rules.
Reviewers who recall that claim from an earlier version of the overview should note that
it is gone.

Gate **G1** requires both junctions at or above a validated LoQ in three of three
independent differentiations of the unedited parental line. If that fails in two lines
and across a maturation series, the native H1 endpoint is amended before Stage 1 and the
minigene becomes the primary mechanism evidence. The stop rule is written down in advance
precisely so that this conversation happens at month 2 rather than month 7.

### B2. "hiPSC-CMs are immature, and SRL is maturation-dependent. Your model may not express the biology."

Accepted as a live risk, with no claim that it is solved.

It appears in the risk register as its own row, with "low SR-marker context or unreliable
pacing response" as the early indicator. The mitigations are a prospectively locked
culture age, maturation protocol and cardiac-purity criterion; characterisation of the
SERCA2a/RYR2/CASQ2/NCX context in the actual line used; a Stage 0 maturation series; and
an explicit prohibition on generalising to adult myocardium.

If the host's view is that no current hiPSC-CM protocol matures SR calcium handling
enough to support H3, that is a substantive scientific objection to Stage 2 and should
shape the first call. H1 and H2 are molecular and do not depend on it; H3 is already
conditional on H1/H2 and on pacing calibration.

### B3. "Prime editing a G/C homopolymer will not work cleanly."

The in-silico work is done, the wet validation is not, and the route is the host's call.

All **165 reconstructed rs58255304 pegRNAs** were screened genome-wide against GRCh38 with
`blastn-short` and triaged for secondary structure with ViennaRNA
([off-target report](../analysis/prehost_design/editing/offtarget/editing_offtarget_report.md)),
and a [second-tool comparison](../analysis/prehost_design/second_tool_comparison/report.md)
cross-checks the design against PrimeDesign and PRIDICT2.0. Nicking guides were screened
separately. None of this measures editing efficiency, byproduct spectrum or second-allele
behaviour in a homopolymer, and the repository says so.

One finding from that work is a hard practical constraint rather than a design preference.
**495 of 495 short-RTT candidates span `rs76859811`** (`chr16:4206753`, C/A, maximum MAF
**15.74%**, one base from the `TCCCCC` tract). A common variant sitting inside every
candidate repair template means that **phasing the host's own donor lines across
`chr16:4,204,450–4,207,350` by Sanger or long-read amplicon is mandatory before any RTT
oligo is synthesised**, or the template will mismatch the donor haplotype. This is in the
[oligo order summary](../analysis/prehost_design/second_tool_comparison/oligo_order_summary.md)
and belongs on the host's critical path from day one.

The homopolymer context is named in the risk register with "mixed indels, second-allele
changes, rearrangements" as indicators, mitigated by deep on-target and structural QC,
independent clones, and treating heterozygous ASE as supportive evidence only — never as
a substitute for the reciprocal homozygous comparison. Gate **G6** requires edited clones
with the intended edit and no detected off-target at prespecified sites; failing it
delays Stage 1 rather than reinterpreting it. The application states that prime editing is
*preferred subject to host validation*. A host that prefers HDR with a selection cassette,
or base editing where applicable, is choosing within the design rather than against it.

### B4. "You concede there is no bottom-up peptide for the 857 product. H2 is the real problem."

Yes. This is the most honest and most uncomfortable part of the package, and it is
documented rather than buried.

The [H2 feasibility analysis](../protocol/proteoform_assay_feasibility_v1_0.md) reports
that a prespecified, proteome-backed peptide screen **does not support positive-mode
bottom-up MS** as a primary readout for the 857-aa product. The obvious workaround is
also closed: subtraction measures the wrong quantity, because

```
total − 932  =  857 + 486 + 473
```

so a "total minus long form" number is not the 857 product. All four products do separate
by **intact mass**, so intact or middle-down MS is the justified route — demonstrated by
calculation and **unvalidated in matrix**.

The consequence is written into the design: **if intact-protein validation fails, the
protein endpoint is declared non-evaluable, and RNA is not silently substituted for it.**
Gates P0a/P0b close the bottom-up route formally; P1 requires both intact masses resolved
on a recombinant 932/857 mixture with 486 and 473 present as interference controls, in
both parental backgrounds, before any editing. A PI who concludes that P1 is unlikely to
pass in their core facility is making the correct kind of judgement, and it is better made
in December than in July.

### B5. "Your own LC-MS simulation reported a false-identification rate of 1.0."

It did, and the number is in the README rather than in a footnote.

The [synthetic robustness benchmark](../analysis/prehost_design/lcms/lcms_robustness_summary.json)
gave a false-identification rate of **1.0 in 486/473-only and blank mixtures** under the
carryover, suppression, coelution and combined-mismatch scenarios, and unequal response
factors shifted fitted fractions by up to about **0.11**. This is a synthetic adversarial
test of the analysis pipeline, not a measurement on real spectra, and it was built to find
out how the pipeline fails rather than to show that it works.

What it establishes is a concrete pre-pilot requirement: carryover, blank and
negative-control behaviour and response-factor calibration must be resolved with the
proteomics core **before** the pilot, and the
[Proteomics Pilot RFQ](proteomics_pilot_RFQ_v1_0.md) asks for exactly those checks. A
reviewer should read the 1.0 as "the sponsor stress-tested their own readout and published
the failure mode", and then judge whether their core can meet P0a–P5.

### B6. "The AlphaFold work does not show the complexes binding."

It does not, and the report states that in those words — and then gives a stronger reason
than the confidence scores.

All four SRL + SERCA2a complexes scored **ipTM 0.15 to 0.18**, below the 0.6 that the
service itself calls probably unsuccessful, while the SERCA2a chain folded confidently
throughout (chain mean pLDDT **82.55 to 83.74**). Minimum inter-chain PAE was **19.34 to
29.39 Å**.

More decisively, the models are **topologically impossible**. Mature sarcalumenin sits
inside the SR lumen; SERCA2a spans the membrane with large cytosolic domains and short
luminal loops. AlphaFold Server does not model the membrane plane, and across all four
rank-0 complexes there are **0 luminal contacts** — no SRL residue within 4.5 Å, or even
8.0 Å, of any luminal loop atom, with the closest SRL heavy atom at **13.42 Å** (SRL-932),
**17.50 Å** (SRL-857), **32.30 Å** (SRL-486) and **22.59 Å** (SRL-473). In every model SRL
docks against the cytosolic A/N/P domains or TM3 edges, which cannot happen *in vivo*.

The [run report](../analysis/proteoform_biophysics/alphafold_server_run/README.md)
therefore states that the complexes **support no conclusion about binding or non-binding**,
and that differences in ipTM between proteoforms must not be read as differences in
affinity. A reviewer should treat the complex models as a worked negative control on the
method rather than as weak evidence in either direction.

Note for the contracts office: AlphaFold Server outputs in this repository carry the
**non-commercial AlphaFold Server Output Terms of Use** and are not covered by the
repository's MIT or CC BY 4.0 licences. See §6 of the
[terms sheet](collaboration_terms_sheet.md) and item 2.17 of the
[regulatory checklist](regulatory_checklist.md).

What the run does provide is a control that worked — the SRL-473 monomer reproduces
AlphaFold DB to within one pLDDT unit — and a first 3D model of SRL-857, whose acidic
region is predicted largely disordered. No experimental Kd, stoichiometry, abundance or
stability is claimed anywhere.

---

## C. Statistics

### C1. "Simulated 80% power means nothing without real variance estimates."

Agreed, which is why the headline number was retired rather than defended.

[Calibration v2](../analysis/power_calibration_v2/power_calibration_v2.md) ran 5,000 actual
REML fits per primary scenario and found the normal mixed-model inference
**anti-conservative: 8.00% null rejection and 92.00% coverage** at three clones. Balanced
clone-level t(8) inference gave **5.10% null rejection, 94.90% coverage and 77.84% power**
for a homogeneous 20% reduction. The original 500-simulation 85% figure is retained only
as a labelled historical scenario.

[Power sensitivity v3](../analysis/power_sensitivity_v3/power_sensitivity_v3.md) then
published the collapse: for a 20% effect, three-clone power falls from **76.86% at clone
and batch SD 0.10 to 28.27% at SD 0.20** (four clones: **90.73%** and **38.52%**). Each
simulated cell is printed next to its analytic noncentral-t reference, so the 76.86% and
the 77.84% can be seen to be two Monte Carlo estimates of the same scenario whose exact
value is **77.27%**.

The design response is a **blinded variance review** before unblinding, with a prospective
rule for retaining three clones or expanding to four, and a final-layout calibration that
is explicitly host-dependent and not yet done.

### C2. "Three clones per cell is the floor, and you are proposing the floor."

Three independently edited clones per background-genotype cell, two differentiations per
clone, two technical measurements per batch: **6 batches per cell, 12 per genotype across
backgrounds, 24 across all four cells**.

Expansion to four clones is not left to post-hoc judgement. It is governed by a
prespecified blinded 80%-power rule in the
[statistical addendum](../protocol/statistical_analysis_addendum_v1_0.md), which is
**proposed, not active**, and requires PI and biostatistician approval plus an external
timestamp before confirmatory unblinding. If the host's blinded variances come in high,
the rule — not the sponsor — decides to expand.

### C3. "H3 is underpowered and you know it."

Yes. At response SD 0.10, a 20% interaction has **48.74%** power with three clones and
**63.70%** with four.

H3 is therefore **conditional** on H1/H2, uses a paired 1-Hz/3-Hz split within
differentiation batches to remove clone and batch intercepts, requires its own
interaction-power recalibration on blinded response variances, and is not the primary
claim of the study. A null H3 will be reported as underpowered rather than as evidence of
no effect.

### C4. "What is the actual primary endpoint? 'Total SRL' can mean three different things."

A fair objection, and as of 24 December 2026 there is a proposed answer that is explicitly
not yet binding.

The problem is real: absolute 932-aa normalisation, the within-long-form ratio
932/(932+857), and 473-containing ratios are distinct readouts that can disagree, and
`study.yml` inherited the phrase "normalized to total SRL", which has no approved
operational definition. On the RNA level the short-isoform transcript dominates — GTEx v10
left ventricle **116.17 versus 3.39 TPM** — so a protein "total" would be poorly
interpretable.

The [H2 primary-estimand addendum](../protocol/h2_primary_estimand_addendum_v1_0.md) now
proposes a **single primary readout**: `fmol SRL-932 / µg total protein` in the assayed
SR-enriched fraction. The reasoning is that the absolute intact 932 readout is
operationally defined today and does not depend on quantifying 857 — the least validated
measurement — so an unvalidated 857 assay cannot by itself render the primary endpoint
non-evaluable. SRL-857 remains required for the full mechanistic conclusion: a reduction in
932 without direct 857 evidence is reported as *reduced full-length 932-aa protein without
demonstrated rerouting*, not as H2 support.

Its status is `proposed_owner_selected_pending_pi_and_stage0` — **proposed, not active**. It
was selected by the project owner, and activation requires written approval from the host
PI, the proteomics facility and an independent biostatistician, plus Stage 0 proteomics
validation including 932 LoQ and SR-enrichment recovery, and an immutable public timestamp
before unblinding. `study.yml` is deliberately left unchanged until then. The new readout
also makes SR enrichment part of the endpoint definition, which is why a
[draft SR-enrichment SOP](../protocol/sr_enrichment_sop_DRAFT_v0_1.md) exists and why
enrichment recovery is a Stage 0 gate item rather than an assumption.

So the honest status at the time of reading: **the denominator is chosen but not locked,
and locking it is one of the first things the PI is being asked to do.**

---

## D. The collaboration itself

### D1. "Who are you, and why is there no institution on this?"

Sergei Goriachev, independent researcher, no wet laboratory, no institutional
affiliation. That is stated in the collaboration brief and is not softened anywhere.

Anthropic's Grants FAQ requires an academic or nonprofit Lead PI and an institutional
signatory who is neither the applicant nor the PI; for-profit companies are not eligible.
The host PI is therefore the scientific lead and the eligibility route, not a
subcontractor. What is offered is the opposite of a vague idea: a sequence-locked,
statistically calibrated, adversarially stress-tested design package with its own failure
modes published, plus the application route and the computational work.

### D2. "$120,000 will not cover this."

It is a planning envelope, not a quotation, and the application says submission requires
real host quotations and a critical-path review.

The allocation is $25,000 editing and clone QC, $20,000 differentiation and batches,
$20,000 proteomics, $12,000 long-read RNA/junction assays/dPCR, $13,000 pacing and calcium
imaging, $10,000 Stage 0 minigene and consumables — a **$100,000 direct-cost subtotal**
plus **up to $20,000** indirect, including roughly **0.4–0.5 FTE** of postdoctoral, RA or
technical effort with fringe and core charges. H4 is excluded from the base scope. If the
indirect requirement is below the ceiling, the balance can be repurposed to direct cost.

The application already states the consequence if the money does not stretch: *if
orthogonal protein identity or the registered replication cannot be funded, the limitation
will be explicit and the endpoint will not be silently weakened.* A host whose costing
shows the envelope is short by a factor should say so; descoping to H1 plus a qualified
H2 assay is a legitimate outcome of the first call.

### D3. "Nine months is optimistic for editing, maturation, proteomics and pacing."

Which is why the month-6 public deliverable deliberately does **not** promise completed
H2 proteomics.

Months 0–2 are Stage 0 feasibility and gates; 2–6 are Stage 1A baseline replication in
unedited lines, then Stage 1B reciprocal editing, clone QC and initial H1 RNA/ASE; the month-6 package is Stage 0 results, validated assays, verified isogenic
clones and initial RNA/ASE data; 6–9 completes orthogonal H2 and the conditional paired
H3. H4 sits outside the base award entirely.

### D4. "If Stage 0 fails I have spent two months of my lab's time for nothing."

Stage 0 is roughly two months and produces transferable output either way: a qualified
junction dPCR assay with LoD, LoQ and recovery characterised, a maturation and purity
characterisation of the host's own line, a minigene construct, and a documented editing
feasibility assessment at a homopolymer locus. A negative Stage 0 is publishable as an
assay and feasibility report, and the open-science policy commits to releasing null and
non-evaluable outcomes with dated deviations.

The honest version: this is a real cost, the gates exist to cap it at Stage 0 rather than
at month 9, and a PI who cannot absorb a two-month exploratory commitment should decline
now.

### D5. "This hypothesis came out of a language model."

It did, and the repository is built around keeping that fact from contaminating the
evidence.

Model outputs — AlphaGenome 2, SpliceAI, Pangolin, MMSplice, AlphaFold — are confined to
sections labelled supplementary, with raw files, exact versions, coordinate locks and
limitations, and an explicit rule that no model output can alter H1–H4 or any decision
rule. Analyses reusing the datasets underlying the original conjecture are labelled
**computational reproducibility**, not independent replication. A secondary value of the
project, stated in the application, is a reusable benchmark for how an AI-generated
biological hypothesis should be tested — including by failing.

### D6. "Applications are public and Anthropic may run this themselves."

Both true, per the Grants FAQ: applications are not confidential, Anthropic states its own
work may overlap, and a conjecture closes once a group is selected or Anthropic begins
testing it. Nothing in the project depends on confidentiality — every artifact is already
public. The practical consequence is schedule risk, not IP risk: conjecture 281 was
published **17 December 2026** and was open when last checked on **19 December 2026**, and
open status must be re-confirmed immediately before submission.

### D7. "What has not been done that I would need before saying yes?"

The short list, in the order a PI usually wants it:

1. **No wet-lab validation of anything.** Nothing in this repository measures anything in
   a cell.
2. **H2 intact workflow unvalidated in matrix** (P0a–P5 all pending).
3. **Stage 0 assay plan written and unexecuted** (G1–G6 all pending).
4. **Editing efficiency and byproduct spectrum at the homopolymer unmeasured.**
5. **Final-layout Kenward–Roger calibration and blinded variances pending** — they depend
   on the host's actual batch layout.
6. **Statistical addendum proposed, not active**; primary H2 denominator not yet locked.
7. **The 0.39 allelic ratio and the conjecture's read-level counts not independently
   reproduced**; the data request is unsent.
8. **No donor lines genotyped**; the haplotype screen is public-data only.
9. **No vendor quotations obtained**; both RFQs are unsent.
10. **No external timestamp**; it is deliberately deferred to the PI-co-signed revision
    before Stage 1 rather than applied to a pre-host draft.

Items 1–4 are what the collaboration is for. Items 5–6 need the host's layout and a
biostatistician. Items 7–10 are the sponsor's to move, and are not blocked by the lab.

---

## How to respond

Specific disagreement is more useful than general enthusiasm. If an answer above is wrong,
or an objection is missing, the [host capability questionnaire](host_capability_questionnaire.md)
has space for it, and a correction that kills a gate early is a contribution to the
project rather than a rejection of it.

**Sergei Goriachev**, independent researcher — [hello@sergeigoriachev.com](mailto:hello@sergeigoriachev.com)
