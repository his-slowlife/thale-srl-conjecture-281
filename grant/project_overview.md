# Project Thale

## A preregistered experimental test of whether a common human frameshift reduces and shortens long-form sarcalumenin

*Overview of completed work and remaining path · 19 December 2026*
*Object under test: [Conjecture 281, Genome Gazing](https://conjectures.claude.com/genome-gazing/281), published by Anthropic, 17 December 2026*

---

## Significance if the test succeeds

Muscle makes a short and a long form of sarcalumenin, a calcium-binding protein of the sarcoplasmic reticulum. The human reference genome carries a common allele that frameshifts the long form, and splicing can bypass that frameshift at the cost of shortening the protein. More than a fifth of the world's genomes carry two copies.

Conjecture 281 proposes that these people make less long-form sarcalumenin, and that most of what they do make is missing an internal segment. The proposal is unusually tractable: it names a specific base, a specific splice site, and a specific protein length. It is also unresolved in the way that matters, because thirteen to twenty linked variants travel with the one in question, and association data cannot separate them.

Only one class of experiment can. Change that single base, change nothing else, and measure what the cell does. Project Thale is the protocol for that experiment, written in full before any data exist.

---

## Summary

Thale tests whether the insertion allele of **rs58255304**, relative to the one-base deletion, reduces full-length 932-residue sarcalumenin and reroutes production toward an 857-residue product in human cardiomyocytes. The design is reciprocal precision editing in two donor hiPSC backgrounds, with sequence-specific RNA and protein assays and clone-level inference. A conditional second stage asks whether that molecular change alters SERCA2a abundance and calcium reuptake under chronic tachycardic stress.

The protocol was written before any result could shape it, and version 1.2 is recorded at git blob `c7109b9`, so every later change appears as a dated diff rather than a silent revision. It is a working draft and not a sealed one. A freeze protects a design from the data that come after it, and no data exist yet: the version that goes to an external registry is the one the host PI co-signs, carrying their cell lines, assays and batch layout, before Stage 1 begins.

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

*Limitation: every variance assumption is a prior. Final-layout recalibration against blinded host variances is required before confirmatory unblinding.*

### 6. The long exon is expressed in the hiPSC-cardiomyocyte model; how it is routed there is unresolved.

The first entry in the risk register was that the long exon might not be expressed in the fetal-like hiPSC-CM model at all. It is. All three competing junctions are annotated, and **53.8%** of 707 public hiPSC-CM samples carry at least one long-exon read. That part of the risk is closed.

Whether the two systems divide traffic among the donors in the same way is open. Conditioned on at least 20 SRL junction reads so that library size cancels within the gene, the per-sample long-exon share is **0.1985** in hiPSC-CM against **0.1905** in adult myocardium: a difference of **+0.008** with a 95% bootstrap interval of **[−0.030, +0.054]**, wide enough to admit any difference that would matter. The per-sample mean bypass fraction differs by **−0.117** with an interval excluding zero, even though the medians coincide at 0.250 and the rank test does not reject. The sign is not robust either: labelling samples without the study title reassigns 106 of 707, and flips it. The 57 samples passing the depth filter come from 8 studies, 18 from one. No equivalence margin was prespecified and no equivalence is claimed.

The constraint is depth. Median SRL junction depth is **2** reads in hiPSC-CM against **82.5** in adult heart, and only 8.1% of hiPSC-CM samples reach a depth at which proportions are estimable, against 89.1% of heart samples. Fetal heart sits near adult tissue at a median of 44, so the shortfall is a property of the hiPSC-CM preparation rather than of developmental stage alone.

Two consequences follow. Junction-specific digital PCR is the right primary assay on sensitivity grounds: three quarters of public hiPSC-CM samples sit at four SRL reads or fewer, so sequencing would spend most of its budget reaching a floor dPCR starts above. That is an efficiency argument, not an impossibility one. Fifteen public hiPSC-CM samples do reach depth 50 and ten reach 100, so targeted RNA-seq stays viable as the orthogonal confirmation. And low transcript abundance propagates to protein, so the Stage 0 minigene is better treated as a parallel line of evidence than as a fallback. The limits of detection and quantification, the recovery and precision criteria, and the go/no-go gates that decide which assay becomes primary are prespecified in the [Stage 0 assay plan](../protocol/stage0_assay_plan_v1_0.md).

*Limitation: public third-party lines and protocols, not the donor backgrounds this study will use. Keyword classification of sample metadata is approximate.*

### 7. The computational package is self-verifying.

Continuous integration runs cross-artifact consistency tests on every change. They assert the protocol's recorded hash, every recorded checksum across figures, evidence files, and derived outputs, and that the dated Stage 0 snapshot reproduces. They deliberately assert no scientific conclusion: an earlier version of this gate required the Stage 0 rank test not to reject, which would have failed the build precisely when new data overturned a favourable reading. A figure regenerated without its manifest, or an audit document edited without resyncing its digest, fails the build rather than drifting silently. Both defect classes were found and closed during audit.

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

| Stage | Months | Question | Gate |
|---|---|---|---|
| **0** | 0–2 | Is the long exon measurable in the host's own lines, and is the editing route feasible? | Detectable above validated LoQ, ≥85% cTnT purity, workable pegRNA route |
| **1** | RNA by 6, protein by 7–9 | Does the insertion allele reduce 932 and reroute to 857? | Clone-level inference across two donor backgrounds |
| **2** | 5–9 | Does that change SERCA2a and calcium reuptake under chronic pacing? | Conditional on Stage 1; power-limited and explicitly gated |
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

Six public sources underpin the computational package: gnomAD v4.1.1, Open Targets Platform 26.09, the GWAS Catalog, the primary supplements of Young et al. 2022 and Suhre et al. 2025, SRA RunInfo, and the Snaptron `srav3h` junction index over public SRA. Every derived output carries a SHA-256 digest; every digest is enforced in continuous integration. Dynamic sources are dated, and a changed value becomes a new dated analysis rather than a silent replacement.

The repository is public: [`his-slowlife/thale-srl-conjecture-281`](https://github.com/his-slowlife/thale-srl-conjecture-281).

---

*Prepared for laboratory partners evaluating a joint application to the Anthropic Exploration Grant. Contact: Sergei Goriachev, independent researcher, hello@sergeigoriachev.com.*
