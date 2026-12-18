# Anthropic Exploration Grant — scientific narrative, protocol v1.1

**Conjecture:** [Genome Gazing 281](https://conjectures.claude.com/genome-gazing/281)  
**Project:** Preregistered causal test of a common human SRL frameshift affecting sarcalumenin isoforms and cardiac calcium handling  
**Protocol:** Version 1.1, 18 December 2026

> **Readiness statement:** This is a scientific draft, not a submission-ready application. Submission remains blocked until the technical and institutional items at the end are resolved. No host-laboratory capability or track record is asserted.

## What we will test

We will test whether the common SRL reference allele at rs58255304 causally reduces intact 932-aa long-form sarcalumenin and increases production of the predicted 857-aa shortened proteoform in human cardiomyocytes. We will also search explicitly for the 486-aa frameshift-specific product and distinguish these proteins from the 473-aa short isoform.

We will then test whether molecular changes alter SERCA2a abundance or stability and SERCA-dependent calcium reuptake under **chronic tachycardic stress**, and whether donor-matched full-length and shortened proteoforms differ in rescue after localization, SR targeting, and stability are verified. The central distinction is between an allele-associated RNA pattern and a causal, protein-mediated physiological mechanism.

## Sequence and assay feasibility completed to date

A reproducible in-silico audit has locked the one-base DEL as `NC_000016.10:g.4206759del` and `ENST00000572111.1:c.1411del`. It reconstructed the 932-, 857-, 486-, and 473-aa products and verified the 857-aa sequence exactly against RefSeq `NM_001435440.1`.

Two tryptic candidates, `AEEPEEGHQGR` and `ESPIIVAQEETEDANEEAPLR`, are diagnostic for the 932-aa product among the four reconstructed products. `AEEPEEGHQGEGESHHCCPGR` is a candidate for the 486-aa product. The audit also identified a genuine technical blocker: no suitable unique tryptic 857-aa junction peptide was found under the initial 7–35-aa window. AspN candidate `DPQEAEEPQEGGAPQEGGEPQEEETE` is available but requires empirical validation because it is long and acidic.

The application therefore does not promise that a single PRM peptide proves an intact proteoform. Confirmatory protein measurement requires concordant diagnostic peptides, heavy-standard validation, and orthogonal intact-protein evidence.

## How we will test it

The experiment uses reciprocal precision editing in two donor hiPSC backgrounds. Prime editing is preferred for the one-base homopolymer edit, subject to host-laboratory validation. On-target QC will detect unintended indels, large deletions, allele loss, and structural rearrangements rather than relying on short-range Sanger sequencing alone.

The minimum design uses three independently edited clones per genotype and background and two independent differentiations per clone. Clones provide genetic replication; batches provide experimental replication within clones. Background is modeled as a fixed factor with a genotype-by-background interaction. Power is based on hierarchical simulations and blinded variance estimates, with a registered expansion path to four clones where required.

Sequence-locked junction assays and long-read sequencing resolve RNA products. Heavy-standard targeted mass spectrometry and intact-protein evidence measure proteoforms. SERCA2a abundance and half-life are separate outcomes. Calcium imaging includes SR content and pharmacological dissection of SERCA-dependent reuptake.

The chronic-pacing model is calibrated before genotype unblinding using pulse parameters, capture efficiency, viability, apoptosis, and nonspecific cellular-stress criteria. The 3 Hz condition is not presented as an exercise model.

## Rigor and feasibility

The protocol begins with the direct molecular claim rather than an unrestricted phenotypic screen. It includes sequence and analytical gates before biological interpretation, reciprocal backgrounds, multiple independent clones, blinded acquisition, prospective exclusions, and explicit support/refutation/inconclusive categories.

A conservative planning simulation shows why the original two-clone design was insufficient: under a 20% ratio-scale effect and clone/batch SDs of 0.10, two clones provide approximately 50% power, while three clones with two batches provide approximately 80%. These are planning scenarios, not empirical power claims. Blinded technical-pilot estimates will determine the final design.

The full critical path is revised to nine months. If funded, a public technical or preliminary-progress package is targeted by month six. The initial cash budget remains capped at $120,000, but submission requires host-laboratory quotations showing that diagnostic proteomics, intact-protein analysis, editing, and replication are feasible within that envelope.

## Expected contribution

The project will deliver:

- a direct human causal test of Conjecture 281;
- sequence-locked SRL transcript and proteoform references;
- validated RNA, diagnostic-peptide, and intact-protein assays;
- evidence on SERCA2a and calcium handling under chronic tachycardic demand;
- a reusable example of converting an AI-generated conjecture into prospective falsifiable research.

Positive results would connect a common human variant to cardiac calcium regulation under demand. Negative or inconclusive results will be released with equal prominence. The work will not claim a validated geroprotector or clinical benefit.

## Timeline

| Period | Work | Deliverable |
|---|---|---|
| Months 0–2 | Sequence lock, editing design, assay development, power pilots | Frozen technical protocol and analytical-feasibility report |
| Months 2–5 | Reciprocal editing, structural QC, analytical validation | Validated isogenic panel and assays |
| Months 4–7 | Molecular, chronic-demand, and rescue experiments | Locked blinded dataset |
| By month 6 | Public technical or preliminary progress if funded | Open progress package |
| Months 7–9 | Unblinded analysis, robustness checks, manuscript | Complete final report |

## Initial budget envelope

| Category | USD |
|---|---:|
| Research personnel | 42,000 |
| Cell editing and structural validation | 20,000 |
| Diagnostic and intact-protein proteomics plus molecular assays | 16,000 |
| Calcium, pacing, and stability assays | 10,000 |
| Data and reproducibility | 2,000 |
| Open dissemination | 4,000 |
| Contingency consumables | 6,000 |
| Indirect costs | 20,000 |
| **Total** | **120,000** |

These are planning allocations, not commercial quotations. Actual rates and reallocations follow host-institution rules while preserving the registered endpoints. If the required intact-protein method or additional clones cannot be funded, the application must state the resulting limitation rather than silently substituting a weaker assay.

## Safety and governance

The work uses established human hiPSC lines, precision genome editing, standard cardiomyocyte culture, targeted proteomics, and conventional calcium imaging. Any viral rescue vectors will be handled under approved biosafety procedures. The project does not involve human intervention, identifiable participant recruitment, pathogen enhancement, or engineering of infectious agents. Institutional scientific, biosafety, and data-governance approvals are required before work begins.

## Eligibility

According to the [official Grants FAQ](https://conjectures.claude.com/grants-faq), researchers at academic and nonprofit institutions may apply, while for-profit companies are not eligible. An eligible Claude Team or Enterprise account and institutional approval are required. Applications are reviewed on a rolling basis beginning in January 2027.

## Submission blockers

1. Confirmed academic or nonprofit PI, host laboratory, and authorized institutional signatory.
2. Donor-line identifiers, local SRL haplotypes, and host-specific prime-editing or equivalent strategy.
3. Empirical validation of diagnostic peptides, intact-protein integrity, and the 857-aa junction assay.
4. Blinded clone/batch variance estimates and final simulation-based power report.
5. Calibrated pacing parameters, capture efficiency, viability, apoptosis, and nonspecific-injury thresholds.
6. Laboratory quotations and a feasible nine-month critical path.
7. Final novelty review and confirmation that the conjecture remains open for applications.

Only after these items are resolved should the narrative be converted into the official application.
