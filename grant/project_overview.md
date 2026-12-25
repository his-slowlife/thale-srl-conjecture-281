# Project Thale

## A pre-host experimental test of whether a common human frameshift reduces and shortens long-form sarcalumenin

*Overview of completed work and remaining path · Snapshot `v2.2.0-pre-host` · 24 December 2026*
*Object under test: [Conjecture 281, Genome Gazing](https://conjectures.claude.com/genome-gazing/281), published by Anthropic, 17 December 2026*

---

## Significance if the test succeeds

Muscle makes a short and a long form of sarcalumenin, a calcium-binding protein of the sarcoplasmic reticulum. The human reference genome carries a common allele that frameshifts the long form, and splicing can bypass that frameshift at the cost of shortening the protein. More than a fifth of the world's genomes carry two copies.

Conjecture 281 proposes that these people make less long-form sarcalumenin, and that most of what they do make is missing an internal segment. The proposal is unusually tractable: it names a specific base, a specific splice site, and a specific protein length. It is also unresolved in the way that matters, because thirteen to twenty linked variants travel with the one in question, and association data cannot separate them.

Only one class of experiment can. Change that single base, change nothing else, and measure what the cell does. Project Thale is the pre-host protocol for that experiment, developed and audited before any biological outcome data exist.

---

## Summary

Thale tests whether the insertion allele of **rs58255304**, relative to the one-base deletion, reduces full-length 932-residue sarcalumenin and reroutes production toward an 857-residue product in human cardiomyocytes. The design is reciprocal precision editing in two donor hiPSC backgrounds, with sequence-specific RNA and protein assays and clone-level inference. A conditional second stage asks whether that molecular change alters SERCA2a abundance and calcium reuptake under chronic tachycardic stress.

The active plan is a modular pre-host protocol. The earlier v1.2 narrative is preserved byte-for-byte in `paper/archive/` as a historical baseline; the final host-specific protocol will be approved with the Lead PI and externally timestamped before Stage 1 and confirmatory unblinding.

The computational groundwork is complete and, more unusually, it has been audited against its own source. Thirty-five claims from the conjecture were traced to primary data and re-derived where possible. Seven were recomputed from public data, twelve were verified in primary publications or supplements, and **eight could not be independently reproduced** because the read-level inputs are not public. One claim, the causal interpretation of the colocalization signal, is **not supported** by its own cited evidence: the lead variant carries a posterior inclusion probability of 0.2401, so the locus colocalizes while the variant does not.

That audit is adversarial toward the project's own premise, and it is the reason the experiment is worth funding rather than assuming.

What remains is not computational. Thale has no principal investigator, no host institution, and no wet-lab data. The binding constraint is a laboratory partner.

---

## Figure 1 — design specification

**Panel a. The molecular question.** The SRL long exon on chromosome 16, minus strand. Mark the G-homopolymer and the single base whose presence or absence sets the reading frame. Show three competing 5′ splice donors converging on one shared acceptor, each labelled with its protein outcome: full exon to **932** residues (deletion allele) or **486** (insertion allele, frameshifted); upstream bypass to **857**; exon skipped to the short isoform. Dashes mark proposed outcomes; protein lengths are predicted from sequence, not measured.

**Panel b. What public data already show.** Three bars, one per donor, from 13,393 public RNA-seq samples. Full exon 74,582 reads across 5,544 samples; upstream bypass 28,256 across 3,853; exon skipped 491,779 across 11,370. All three junctions are annotated. The competition the conjecture describes is directly observable.

**Panel c. The model risk, one part settled and one part open.** Left, expression: 53.8% of 707 public hiPSC-CM samples carry at least one long-exon read, so the exon is present in the model. Centre, routing: per-sample long-exon share **0.1985** against **0.1905**, drawn with its 95% interval **[−0.030, +0.054]** spanning the axis, so the comparison is shown as uninformative rather than as agreement. Right, the depth distribution: median SRL junction depth **2** in hiPSC-CM against **82.5** in adult heart. Caption: the mechanism is present in the model, how it is routed there is not yet established, and depth is why.

**Panel d. Where the project stands.** A stage bar with Stage 0 to Stage 2 and the stretch aim. Shade the computational segment as complete, the wet-lab segments as pending a host laboratory.

---

## What has been established

### 1. The four protein products are derived from sequence, offline and reproducibly.

A dependency-free script reconstructs all four products from locked reference sequence and asserts their relationships: 932 and 857 residues share a 404-residue prefix and a 453-residue suffix, and 932 minus 857 is exactly the 75 codons plus one base that the upstream donor removes, which is why the bypass cancels the frameshift rather than propagating it. The 857-residue reconstruction matches NP_001422369.1 exactly. Marker peptides are unique among all four products.

*Limitation: this is sequence arithmetic. It establishes what the alleles can encode, not what a cell does encode.*

### 2. The population genetics were recomputed, and one of the conjecture's claims is too strong.

Genotype counts were re-derived from gnomAD v4.1.1: 22.765% of genomes carry two insertion alleles, and homozygote frequency ranges from 6.19% in African ancestry to 52.27% in East Asian. Independent Hardy-Weinberg recomputation gives p = 4.628 × 10⁻¹¹⁴ overall. The conjecture states that genotypes matched Hardy-Weinberg expectation in each group; in South Asian ancestry the recomputed p is **0.0446**, which does not support a claim of per-group equilibrium.

*Limitation: a deviation at this magnitude is consistent with ordinary population structure or genotyping behaviour in a homopolymer, and is not evidence against the conjecture's mechanism.*

### 3. The association statistics were re-queried live and reproduce exactly.

Open Targets Platform 26.09 was re-queried on 19 December 2026. The colocalization values reproduce to the last significant digit: H4 = 0.9963335329, CLPP = 0.2037822322, lead-variant PIP = 0.2400639, β = 0.0267, two colocalizing variants, method COLOC_PIP_ECAVIAR. The QRS and plasma-peptide associations were verified in the GWAS Catalog and in the primary supplements of Young et al. 2022 and Suhre et al. 2025.

*Limitation: the numbers are genuine and the interpretation is not. A PIP of 0.24 means the lead variant is one candidate among several at a colocalizing locus. This is precisely why an editing experiment is required.*

### 4. Four predictors agree on direction, and the one checkable prediction has held.

All four ran on the same REF-verified locked variant, with raw outputs, versions and reproduction code preserved. For the bypass donor, SpliceAI, Pangolin and AlphaGenome all predict that the deletion allele lowers its use, which is the direction the mechanism requires. SpliceAI and Pangolin additionally predict that the competing full-exon donor strengthens, by +0.0378 and +0.1770 respectively.

| Predictor | Readout | Reference → deletion |
|---|---|---:|
| SpliceAI 1.3.1 | bypass donor at 4,206,953 | 0.443 → 0.302 (Δ −0.141) |
| Pangolin 1.0.2, heart | same donor | 0.161 → 0.120 (Δ −0.040) |
| AlphaGenome 2, left ventricle | upstream junction count | 0.207 → 0.164 (log ratio −0.234) |
| MMSplice 2.3.0 | long-exon inclusion | +0.027 logit, near zero |

One of these outputs was a warning rather than a prediction, and it has since been checked against data. AlphaGenome put the target junction at roughly **0.0019** predicted counts in a cardiac-myocyte context against **0.2068** in left-ventricle myocardium, a hundredfold gap, and that is what first put the expression gate at the top of the risk register. The public-data measurement in item 6 found median *SRL* junction depth of 2 in hiPSC-CM against 82.5 in adult heart, a fortyfold gap. Same direction, same order of magnitude. The model was right to be pessimistic about the model system.

*Limitation: exploratory triangulation, not independent biological confirmation. These predictors share training data and assumptions, so their agreement is weaker evidence than four genuinely independent measurements, and their scores are not isoform proportions. Length-matched one-base-deletion controls remain necessary. Stage 1 junction dPCR is what turns these into a test that can fail.*

### 5. The statistical plan is calibrated, not asserted.

Power was estimated three independent ways that agree: hierarchical Monte Carlo simulation (77.84%), a 64-scenario sensitivity sweep (76.86%), and an exact analytic noncentral-t calculation (**77.27%**) for a 20% effect at clone SD 0.10 with three clones per genotype. An early null-calibration defect was found and fixed: normal-reference inference rejected at 7.2% rather than 5%, and the plan now uses clone-level Student t.

Twenty percent is a **detection floor**, not the predicted effect. The conjecture implies roughly 61%. At a 50% reduction, three-clone power is 98.88% at clone SD 0.20.

**H3 is the power-limited hypothesis; H2 is limited by something else.** Under the paired response model a 20% interaction reaches only 48.74% power with three clones at response SD 0.10, because pairing removes intercept variation but not stress-response heterogeneity. H3 is therefore conditional and explicitly gated. H1 is well powered for the effects the conjecture implies. H2 is not power-limited in the same sense; its constraint was never power but whether the measurement exists. A prespecified peptide screen has since shown where the risk sits. Only junction-spanning peptides can be unique to 857, and none of them passes the screen: eight of the nine usable candidates carry no internal basic residue, and the fully tryptic one runs to 53 residues because the sequence upstream of the junction has no lysine or arginine. Positive-mode targeted bottom-up MS is therefore not supported as a reliable primary readout for 857. The obvious workaround is worse: the 932/857 shared prefix lies inside the 486-aa product and the shared suffix inside the 473-aa product, so no peptide measures the pair, and **total minus 932 equals 857 plus 486 plus 473**. All four products do separate by intact mass, the 932/857 gap being 8,046 Da, which makes intact or middle-down LC-MS the justified next strategy. That is demonstrated in principle and unvalidated in practice, and the [proteoform assay feasibility plan](../protocol/proteoform_assay_feasibility_v1_0.md) puts it behind gates answerable on recombinant standards and unedited parental lines. H2's final power is undetermined until the protein effect size and between-batch assay variance are measured. No protein effect size is inferred from an RNA ratio.

The inference rule has since been checked in R rather than only in Python. Across eight boundary fixtures and ten Monte Carlo scenarios at 400 restricted-maximum-likelihood fits each, Kenward–Roger degrees of freedom behave as the plan assumes, and one fixture shows why the choice matters: when clone variance collapses to zero, Satterthwaite inflates the denominator degrees of freedom from 8 to **20** while Kenward–Roger holds at **8**. In the three-clone layout, normal-reference inference rejects a true null at **10.75%** against **6.75%** for Kenward–Roger.

*Limitation: every variance assumption is a prior. Final-layout recalibration against blinded host variances is required before confirmatory unblinding.*

### 6. The long exon is expressed in the hiPSC-cardiomyocyte model; how it is routed there is unresolved.

The first entry in the risk register was that the long exon might not be expressed in the fetal-like hiPSC-CM model at all. It is. All three competing junctions are annotated, and **53.8%** of 707 public hiPSC-CM samples carry at least one long-exon read. That part of the risk is closed.

Whether the two systems divide traffic among the donors in the same way is open. Conditioned on at least 20 SRL junction reads so that library size cancels within the gene, the per-sample long-exon share is **0.1985** in hiPSC-CM against **0.1905** in adult myocardium: a difference of **+0.008** with a 95% bootstrap interval of **[−0.030, +0.054]**, wide enough to admit any difference that would matter. The per-sample mean bypass fraction differs by **−0.117** with an interval excluding zero, even though the medians coincide at 0.250 and the rank test does not reject. The sign is not robust either: labelling samples without the study title reassigns 106 of 707, and flips it. The 57 samples passing the depth filter come from 8 studies, 18 from one. No equivalence margin was prespecified and no equivalence is claimed.

The constraint is depth. Median SRL junction depth is **2** reads in hiPSC-CM against **82.5** in adult heart, and only 8.1% of hiPSC-CM samples reach a depth at which proportions are estimable, against 89.1% of heart samples. Fetal heart sits near adult tissue at a median of 44, so the shortfall is a property of the hiPSC-CM preparation rather than of developmental stage alone.

Two consequences follow. Junction-specific digital PCR is the right primary assay on sensitivity grounds: three quarters of public hiPSC-CM samples sit at four SRL reads or fewer, so sequencing would spend most of its budget reaching a floor dPCR starts above. That is an efficiency argument, not an impossibility one. Fifteen public hiPSC-CM samples do reach depth 50 and ten reach 100, so targeted RNA-seq stays viable as the orthogonal confirmation. And low transcript abundance propagates to protein, so the Stage 0 minigene is better treated as a parallel line of evidence than as a fallback. The limits of detection and quantification, the recovery and precision criteria, and the go/no-go gates that decide which assay becomes primary are prespecified in the [Stage 0 assay plan](../protocol/stage0_assay_plan_v1_0.md).

*Limitation: public third-party lines and protocols, not the donor backgrounds this study will use. Keyword classification of sample metadata is approximate.*

### 7. The ancestral state is the intact reading frame, and what is conserved is charge rather than sequence.

In the Ensembl EPO primate alignment, all nine non-human primates and all nine reconstructed ancestral nodes carry the four-base run that leaves the long reading frame intact. Three archaic genomes called directly from primary MPI-EVA VCFs agree: the Altai Neanderthal, Vindija 33.19 and Denisova 3 are each homozygous for it, and the roughly 45,000-year-old Ust'-Ishim modern human is homozygous at the linked proxy. The frameshifting allele carried by the GRCh38 reference is therefore the **derived** human state, and its frequency rises along the out-of-Africa axis, from **24.7%** in African ancestry to **72.3%** in East Asian.

Across nine mammalian orthologs and a chicken outgroup, the segment the upstream bypass removes is the least conserved part of the protein: **52.45% ± 33.44%** identity across mammals and **30.67% ± 8.68%** excluding primates, against **97.70% ± 1.65%** for the C-terminal structured domain and **100%** for the G1–G5 nucleotide-binding motifs. What holds steady instead is bulk charge. Acidic residue content in the disordered region stays at **27.19% ± 1.19%** and net charge density at **−22.89 ± 1.58 per 100 residues**, while the region's length varies from 331 to 501 residues across those species. The deleted block carries 19 acidic residues and about **11.8%** of the mature protein's net negative charge.

*Limitation: an out-of-Africa frequency gradient is consistent with drift and serial founder effects and is not evidence of selection. Conserved charge is an observation about sequence, not a measured calcium affinity; no Kd, stoichiometry or stability is claimed anywhere in this package.*

### 8. The editing route has been screened across the whole genome before a single clone exists.

The 165 reconstructed pegRNA candidates reduce to 10 unique 20-nucleotide spacers, and every one was aligned against the GRCh38 no-alt analysis set. **None has a perfect-match NGG off-target anywhere in the genome.** One spacer, `AGCCCGAGGAGGGACATCAG`, has no NGG off-target at two mismatches or fewer, serves both editing directions, retains **95.24%** of the native SpCas9 scaffold fold, and was already the algorithm's first choice on independent grounds.

That does not make it clean, and the report says so. Its single three-mismatch NGG hit is seed-exact, inside a lncRNA on chromosome 13, so every candidate built on that spacer carries the flag. **Of all 165 candidates, none has zero triage flags.** All 165 also show the primer binding site pairing back to the spacer in the unbound fold, which argues for epegRNA 3′ motifs and empirical PBS-length titration rather than for trusting a minimum-free-energy structure.

An independent two-tool cross-check (**PRIDICT2.0** 5-fold ensemble, MIT; **PrimeDesign**, AGPL-3.0 academic / MIT-MGH commercial) reproduced 100% of spacer discovery, surfaced a strong second minus-strand spacer (`GGAGCCCGAGGAGGGACATC`, HEK293T #1 with 0 seed-exact NGG off-targets), and showed efficiency peaking at **short RTTs of 13–24 nt** (`short_rtt_inventory.csv`, 495 rows; 495/495 span `rs76859811`, making donor phasing mandatory). Exhaustive GRCh38 off-target screening of all newly proposed spacers and PE3/PE3b ngRNAs prioritized `TCCCCCTGATGTCCCTCCTC` (PE3b, DEL→INS), `ACTCTGTATTCAATTCCTCC` (+70), and `CCCCTACACACAAGACTTCC` (−92/−93), while catching an exhaustive-only 2-mm NGG hit (`chr9:114030585`, `ZNF618`) on `CCCTACACACAAGACTTCCA`. A one-page `oligo_order_summary.md` summarizes the panel and commercial-CRO licensing firewall (MIT PRIDICT2.0 is commercial-CRO-safe; AGPL-3.0 PrimeDesign outputs are not).

*Limitation: computational triage, not cellular off-target measurement. Gapped bulge off-targets are not scored and nothing here predicts editing efficiency. GUIDE-seq or an equivalent assay remains the host's work.*

### 9. What a host must check in its own donor lines is itemised, and no public line qualifies yet.

Ensembl lists **1,742** variants across the screened window. **168** overlap either the 140-base editing window or the mapped primer binding sites, and **12** reach 1% minor allele frequency somewhere. One of those, `rs76859811` at **15.74%**, sits a single base from the target anchor; several others fall inside selected digital-PCR primers.

The same screen quantifies why the experiment is needed at all. `rs9924822`, the tag variant behind the published plasma-peptide association, is in near-perfect linkage with the target: **r² between 0.9881 and 1.0000** across all five superpopulations. Association cannot separate the two. Reciprocal editing can.

Of the public reference lines a host would reach for first, KOLF2.1J, WTC-11, PGP1, H1, H9 and the HipSci panel, **none has a verified genotype at this position** in this screen, and none is inferred. Sanger or long-read amplicon phasing across `chr16:4,204,450–4,207,350` is a precondition for choosing donors, and the checklist for it is committed.

*Limitation: a public-reference screen, queried live and therefore dated rather than frozen. No donor line has been genotyped here.*

### 10. One of the four products is already visible in public proteomics. The one the experiment turns on is not.

PeptideAtlas and ProteomicsDB, queried through the EBI Proteins API, map **96 peptides** to the 932-residue product, including **5 unique peptides** across the deleted 405–479 block and the anchor peptide this protocol had already locked, `AEEPEEGHQGR` at residues 461–471. Sarcalumenin itself is detected robustly: heart ranks **first** among the eleven tissues ProteomicsDB quantifies.

Across both atlases, **no peptide spans the 857 deletion junction**, and none spans the 486 frameshift tail: all nineteen peptides mapped to the 486-residue product stop at or before residue 460. The gap this project's own eight-protease screen predicted is the gap the accumulated public record actually has. That is independent corroboration of moving the protein endpoint to intact or middle-down mass spectrometry, reached from a different direction.

*Limitation: these atlases aggregate experiments that were not designed to find this junction, so absence in them is weak evidence of absence in a cell. It is strong evidence that nobody has found it by accident.*

### 11. Both pilots are specified to the point where a facility can price them.

The proteomics request names the three gates, P0a detection, P0b digestion and P1 intact separation; supplies the exact recombinant construct sequences, tagged and untagged, with their checksums; states all four unmodified neutral masses to four decimals and the **8,046.4245 Da** average gap between 932 and 857; and requires the facility to declare whether a reported mass is average or monoisotopic rather than letting the conventions mix. It also carries a correction this work turned up: under standard reduction and alkylation the diagnostic 486 precursor gains **57.0215 Da per cysteine**, moving the doubly charged precursor from 1137.9480 to **1194.9695**.

The RNA request specifies full-length allele-matched in-vitro transcripts built from the locked transcript payloads, the first of them **5,587 nucleotides**, and qualifies the two-route junction measurement against the five Stage 0 gates. A vendor comparison template accompanies both.

The proteomics RFQ covers Stage 0 recombinant standards (`P0a/P0b/P1`) only; downstream endogenous SR-enriched lysate quantification for the proposed H2 primary estimand (`fmol SRL-932 / µg total protein` in `protocol/h2_primary_estimand_addendum_v1_0.md`, pending PI and Stage 0 sign-off) is accompanied by a draft SR-enrichment SOP (`protocol/sr_enrichment_sop_DRAFT_v0_1.md`). Neither RFQ has been sent. Quotations supporting the nine-month plan are still a submission blocker, but they are now a form to fill rather than a thing to design.

*Limitation: these are requests for quotation, not quotations, and not laboratory results. Every acquisition parameter they ask for is missing precisely because it has to come from the facility.*

### 12. In-silico AlphaFold 3 structural context is documented with explicit topological and licensing limits.

An 8-job AlphaFold Server (AlphaFold 3) run on 24 December 2026 modeled all four mature SRL proteoforms as monomers and paired with `SERCA2a` (`P16615-2`, 997 aa; single `seed = 1`). The `SRL-473` control reproduces AlphaFold DB v6 (mean pLDDT **86.97** vs 86.12; G-core RMSD **0.71 Å**). `SRL-857` receives its first 3D model: the acidic tail remains disordered (mean pLDDT **23.59**), while the C-terminal domain stays tightly folded (**86.76**; Dynamin-type G-core Cα RMSD **0.22 Å** to `SRL-932`). `SRL-486` monomer predicts two confident N-terminal helices (mature residues 11–22 and 28–38; max pLDDT 91.63), which collapse below 50 in the `SERCA2a` complex.

All four `SRL + SERCA2a` complexes fail confidence thresholds (**ipTM 0.15–0.18**, minimum inter-chain PAE **19–29 Å**, inter-chain overlaps <2.0 Å despite `has_clash = 0.0`) and make **0 luminal contacts** (13.4–32.3 Å from luminal loops; contacting only cytosolic/TM surfaces — topologically impossible *in vivo*). These complexes support no conclusion about binding or non-binding.

*Limitation: in-silico predictions only, not experimental stability, Ca²⁺ affinity, or interaction data. AlphaFold Server outputs are governed by non-commercial Output Terms (Abramson et al., Nature 2024; not covered by MIT / CC BY 4.0 and must not be forwarded to commercial CROs).*

### 13. The computational package is self-verifying.

Continuous integration runs cross-artifact consistency tests on every change. They assert the archived baseline's immutable hash, every recorded checksum across figures, evidence files, and derived outputs, and that the dated Stage 0 snapshot reproduces. They deliberately assert no scientific conclusion: an earlier version of this gate required the Stage 0 rank test not to reject, which would have failed the build precisely when new data overturned a favourable reading. A figure regenerated without its manifest, or an audit document edited without resyncing its digest, fails the build rather than drifting silently. Both defect classes were found and closed during audit.

---

## What remains

### The binding constraint is a host laboratory

Thale is computational preparation for an experiment it cannot yet run. It requires an eligible principal investigator, an institution, and a Claude organization. Three readiness items are sequencing constraints rather than tasks:

- **An institutional signatory who is neither the applicant nor the principal investigator.** Review does not begin until the program terms are signed, so this signature sits on the critical path and is the item most likely to be underestimated.
- **Donor identifiers, local haplotypes, an editing and QC plan, and demonstrated maturation capability**, none of which can be specified without the host.
- **Re-confirmation that Conjecture 281 is still open.** It was open as of 19 December 2026. It closes once a group is selected or Anthropic begins testing it internally.

### Outreach is built but unsent

Thirty-five principal investigators are mapped across four competencies: isogenic hiPSC-CM editing, splicing and proteoform mass spectrometry, sarcoplasmic reticulum calcium and pacing physiology, and non-profit institutes including East Asia, where the homozygote frequency of 52.27% is itself an argument. Tier 1 contacts are warm, citing work the protocol already references. Not one message has been sent.

### Data that only Anthropic can release

A formal request has been drafted for the 140-sample manifest, donor-level counts, and read-level code behind the eight claims that could not be independently reproduced. Granting it would convert those eight from asserted to verified and would let the protocol's denominator conventions be matched to the original analysis rather than inferred.

### The experiment itself

The proposed 3-layer confirmatory architecture (`protocol/confirmatory_validation_of_conjecture_281.md`) separates Anthropic's original Conjecture 281 replication from causal editing and Thale's exploratory functional discovery under one unified **Stage 0 / 1A / 1B / 2** sequence:

| Stage (Layer) | Months | Question | Gate |
|---|---|---|---|
| **0** *(Assay gate)* | 0–2 | Is the long exon measurable in the host's own lines, and are RNA/SR-proteomics & editing routes feasible? | Detectable above validated LoQ, ≥85% cTnT purity, workable pegRNA route |
| **1A** *(Layer 1)* | 2–4 | Does unedited `INS` vs `DEL` reproduce Conjecture 281 RNA junctions and baseline `SRL-932`/`857`? | Observational replication before committing full editing resources |
| **1B** *(Layer 2)* | RNA by 6, protein by 7–9 | Does reciprocal editing of `rs58255304` causally reduce `SRL-932` and shift to `SRL-857`? | Clone-level inference across two donor backgrounds (separating `rs58255304` from linked LD variants) |
| **2** *(Layer 3)* | 6–9 | Does the 75-aa acidic segment alter SERCA2a stability and Ca²⁺ handling under chronic pacing? | Conditional on Stage 1B H1 support; exploratory, power-limited, and explicitly gated |
| **Stretch** | separately funded | Proteoform-matched rescue | Only on a confirmed, reproducible H3 defect |

A no-go at Stage 0 is a publishable result, not a failure: the minigene answers the mechanism even when the native model cannot.

---

## Budget

The award is **$120,000** cash, of which up to $20,000 is indirect, leaving a **$100,000** direct-cost envelope that assumes roughly 0.4 to 0.5 FTE of postdoctoral and technical effort. Indirect cost is a ceiling rather than a fixed charge, so an institution requiring less releases the balance to research. A separate **$100,000** in Claude credits supports the computational work.

| Package | Direct cost |
|---|---:|
| Reciprocal editing, clones, haplotypes, structural QC | $25,000 |
| Differentiation, maturation, purity, independent batches | $20,000 |
| Targeted proteomics, heavy standards, size-resolved analysis | $20,000 |
| Long-read RNA-seq, junction assays, digital PCR | $12,000 |
| Paired chronic pacing and calcium imaging | $13,000 |
| Stage 0 minigene, controls, consumables | $10,000 |

The stretch aim is excluded from this envelope rather than promised inside it.

---

## What this project will not claim

A proteoform shift in a human cell is not a whole-gene knockout, not an aging model, not a clinical benefit, and not geroprotection. The mouse knockout literature is context, not evidence for this variant. A null result at Stage 1 is a real answer to a real question and will be reported as such.

---

## Data and provenance

The core evidence audit uses gnomAD v4.1.1, Open Targets Platform 26.09, the GWAS Catalog, the primary supplements of Young et al. 2022 and Suhre et al. 2025, SRA RunInfo, and the Snaptron `srav3h` junction index over public SRA. The pre-host design package separately locks Ensembl/NCBI sequence records, a reviewed UniProt proteome, GENCODE v47 transcripts and the Ensembl 113 GRCh38 primary assembly for design and specificity screens. Derived outputs carry SHA-256 digests and dynamic sources are dated; a changed value becomes a new dated analysis rather than a silent replacement.

The repository is public: [`his-slowlife/thale-srl-conjecture-281`](https://github.com/his-slowlife/thale-srl-conjecture-281).

---

*Prepared for laboratory partners evaluating a joint application to the Anthropic Exploration Grant. Contact: Sergei Goriachev, independent researcher, hello@sergeigoriachev.com.*
