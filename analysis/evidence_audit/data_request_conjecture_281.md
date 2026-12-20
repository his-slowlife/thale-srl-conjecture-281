# Data and code request — Claude Conjecture Genome Gazing 281

**Prepared:** 19 December 2026
**From:** Thale / SRL Conjecture 281 preregistration team
**To:** claude-conjectures@anthropic.com, per the [Grants FAQ](https://conjectures.claude.com/grants-faq); the Send feedback control on the conjecture page is the alternative route the FAQ names for groups proposing to work together
**Subject:** [Genome Gazing 281](https://conjectures.claude.com/genome-gazing/281) — sample manifest, read-level analysis code, and derived count tables
**Object under test:** "A common human frameshift may reduce and shorten the long form of the muscle protein sarcalumenin," Claude, *Claude Conjectures*, Anthropic, published 17 December 2026. Catalog display ordinal Conjecture XVIII; the persistent identifier used throughout is Genome Gazing 281.
**Status:** living document, revised as items are resolved; deliberately not entered into `checksums.sha256`

## Purpose

We are preparing a pre-host causal test of Conjecture 281 by reciprocal isogenic editing of rs58255304 in human iPSC-cardiomyocytes. The conjecture is the scientific object under test, and we are asking for the inputs needed to reproduce its own new analyses before we commit a nine-month experimental critical path to them.

This is a request for reproducibility artifacts, not a challenge to the conclusions. Where we were able to check the conjecture against primary sources, it held up well, including to the last significant figure.

## What we were able to verify independently

A [systematic 35-claim audit](conjecture_281_evidence_audit.md) separates source verification from causal inference. The following reproduced exactly:

| Claim | Source | Outcome |
|---|---|---|
| Genotype counts, 17,298/75,984 = 22.8% INS/INS genomes; 30.2% exomes | gnomAD v4.1.1 public VCFs | Recomputed; matches before rounding |
| Ancestry-group homozygote percentages, 6.2/26.5/39.4/52.3% | gnomAD v4.1.1 | Recomputed |
| `rs201805957` homozygotes, 63 | gnomAD v4.1.1 | Recomputed, 7 genomes + 56 exomes |
| Plasma peptide association, −0.47 SD, P ≈ 2 × 10⁻³² , n = 1,187 | Suhre et al. 2025 Supplementary | Verified at −0.465252, P = 1.894787 × 10⁻³² |
| QRS effect, −0.21 ms per reference allele, P = 2.5 × 10⁻¹², N = 142,414 | Young et al. 2022 Supplementary Data 8 | Verified, +0.0267 SD and +0.2097 ms for DEL |
| QRS / left-ventricle exon colocalization H4 = 0.996 | Open Targets | Verified at 0.9963335329220955, re-queried live on 19 December 2026 |
| Four reference-relative proteoforms, 932 / 857 / 486 / 473 aa | Ensembl, RefSeq, UniProt snapshots | Reconstructed offline; 857 aa matches `NP_001422369.1` exactly |

One wording issue surfaced rather than a numerical error: the page states that reference-homozygote proportions matched Hardy–Weinberg expectation in each ancestry group. Recomputing from the gnomAD counts gives a nominal p = 0.0446 in the South Asian genome group. After four groups this is unremarkable, but the blanket phrasing is stronger than the test supports, and the pooled multi-ancestry set is strongly non-HWE as expected under population structure.

## What we could not reproduce, and why it matters

Every quantitative result that is **original to the conjecture** rather than drawn from a third-party publication is currently unreproducible from public materials, because the page gives summary values without the sample manifest, allele-assignment code, or per-donor counts behind them.

These are also the results that carry the conjecture's novelty, and they directly determine our experimental design.

| ID | Claim as stated | Missing input |
|---|---|---|
| C10 | Reference allele gives **0.39×** as many long-exon reads as the deletion allele, 95% interval 0.35–0.44, across **58** heterozygotes | The 140-sample manifest, the 58-donor subset, per-donor read counts |
| C11 | Control exons shared with the short form give allelic ratios **1.04–1.08** | Control-variant list and per-exon counts |
| C12 | Full-exon reads: **45** reference versus **3,649** deletion | Per-run counts and allele-assignment code |
| C13 | Upstream-site reads: **665** reference versus **143** deletion, with **31%** versus **79%** assignability | Assignability reported per junction; donor-level rather than pooled-read analysis |
| C14 | In-frame long-form share: **6% vs 16%** in skeletal muscle, **13% vs 32%** in ventricle | Homozygote sample counts and uncertainty intervals |
| C05 | **695 of 759** adult reference-assigned long reads encode a shortened product | Long-read run manifest and read-level classification code |
| C04 | Deletion-allele base spacing in **125 of 126** nonhuman primate species | Accession-level species list, alignment, ancestral-state rule |
| C21 | Tissue peptide data from **44** muscle samples / 12 donors, **12** ventricles, **75** atria support long-form differences | Source accessions and peptide-level tables |
| C20 | Larger affinity studies show an opposite direction for partly linked alleles | Exact variants, assays, reagents, and phase, for Fenland (10,708) and deCODE (35,559) |

Three consequences for our protocol:

1. **Effect size drives the power analysis.** The 0.39 ratio implies roughly a 61% reduction. Our committed grid shows that at a 50% reduction three clones per cell give 98.88% power at clone/batch SD 0.20, whereas at a 20% reduction the same design gives 28.27%. Whether the registered minimum detectable effect is a comfortable floor or a binding constraint depends on an estimate we cannot currently check.
2. **C14 sets a feasibility gate.** If in-frame long-form RNA is 13% of SRL message in adult ventricle, the expected level in fetal-like iPSC-cardiomyocytes is a live risk to the native-locus endpoint. AlphaGenome 2 predicts roughly 0.0019 counts for the target junction in a cardiac-myocyte context versus 0.2068 in left-ventricle myocardium. The donor-level distribution behind the 13%/32% figures would materially improve our Stage 0 gate design.
3. **C13's assignability asymmetry is the main alternative explanation.** With 31% of upstream-route reads allele-assignable against 79% of full-exon reads, differential assignability, mapping bias, and NMD are not yet separable from a genuine splice-route shift using the published summaries alone.

## Requested artifacts

Ordered by value to us. Items 1–3 would be sufficient on their own.

**1. Frozen sample manifest.** A table resolving `run_id → BioSample → donor → tissue → sex → genotype → inclusion/exclusion`, covering the 140 muscle and left-ventricle RNA-seq samples and the long-read set. The four inventoried short-read projects (`SRP602591`, `SRP526608`, `SRP439857`, `SRP614107`) currently hold 190 runs across 184 unique BioSamples, so the selection cannot be inferred from the accessions alone. Donor deduplication rules matter, since several projects may share donors.

**2. Allele-assignment and junction-counting code.** The scripts producing the full-exon and upstream-route counts, including read filters, the allele-assignment rule, any mapping-bias correction such as WASP, and the heterozygote-calling cutoff. The page notes the primary 10% cutoff was exploratory and that a 4–5% cutoff yields 61 rather than 58 heterozygotes; both results would be useful.

**3. Derived per-donor count tables.** Per-donor, per-junction counts with assignability reported separately for the upstream and full-exon routes. These are summary statistics rather than individual-level sequence, so they should be shareable even where raw data is not.

**4. Long-read classification.** Read-level isoform assignments behind 695/759, plus the incomplete-read sensitivity analysis implied by the embryonic nanopore caveat, where 36% of reference-allele long-form mRNAs appeared shortened against an expectation of at least 60%.

**5. Primate alignment inputs.** The 126 accessions, alignment, and the rule used to call the deletion allele ancestral.

**6. Proteomics pointers.** Accessions for the muscle, ventricle, and atrial peptide datasets, and the variant-level harmonization behind the statement that larger affinity studies run in the opposite direction. A clean resolution of that discrepancy, by variant, assay, reagent, and phase, would affect how much weight the plasma evidence can carry.

## Controlled-access boundary

We are not asking for anything restricted. GTEx individual-level data is controlled under dbGaP `phs000424`, and we hold no expectation of redistribution. The manifest, inclusion rules, analysis code, and derived count tables are all separable from protected genotype and sequence data, and are what we actually need. Where a derived table could be identifying, an aggregated form with group sizes would still be useful.

For the four public SRA projects, run-level manifests carry no access restriction.

## What we commit to in return

- Any reanalysis will be labeled **computational reproducibility**, never independent biological replication, consistent with the policy already in this repository.
- Reproduction code, frozen manifests, and results will be released publicly, including results that fail to reproduce.
- Discrepancies will be reported to you before publication, with the underlying tables.
- The active working hypotheses H1–H4, endpoints, and decision rules are recorded in `protocol/study.yml`; the earlier v1.2 narrative is archived unchanged at Git blob SHA-1 `c7109b913c9294ac8b27ae7d123817f64ae1dd32`. Nothing received here can retroactively alter a dated analysis. Any protocol amendment will be prospective and the final host-specific plan will be externally frozen before Stage 1 and confirmatory unblinding.

## Minimum viable subset

If a full release is not practical, the single most valuable item is **the frozen sample manifest with per-donor junction counts and assignability (items 1 and 3)**. That alone would let us recompute the 0.39 ratio under a donor-level model, test it against mapping-bias controls, and either confirm or bound the effect size our power analysis rests on.

## One suggestion for the series

The conjecture page carries a citation block and a grant application route but no data-availability statement, so there is no documented way to reach the inputs behind its own analyses. Since these pages are explicitly intended to be taken up and tested by outside groups, and since a grant application is expected to state how the conjecture will be tested, a standing manifest-and-code release per conjecture would remove duplicated effort for every group that attempts one. We would also welcome knowing whether such a section is planned for Genome Gazing.

---

### Cover note

> We are preparing a pre-host causal test of Genome Gazing 281, reciprocal isogenic editing of rs58255304 in iPSC-cardiomyocytes, and have completed a 35-claim audit of the conjecture against primary sources. The third-party evidence reproduced exactly, including the gnomAD genotype counts, the Suhre plasma peptide association, the Young QRS effect and denominators, and the Open Targets colocalization, which we re-queried live.
>
> The results original to the conjecture are the ones we cannot check, because the page reports summary values without the sample manifest or allele-assignment code behind them. That includes the 0.39 long-exon allelic ratio, the 45/3,649 and 665/143 splice-read counts, the 6%/16% and 13%/32% in-frame percentages, and the 695/759 long-read classification.
>
> These specific numbers set our effect-size assumption and one of our feasibility gates, so we would like to reproduce them before committing an experimental critical path. The attached request lists what would help, in priority order. The frozen sample manifest and per-donor junction counts with assignability would be sufficient on their own. We are not requesting controlled-access data.
>
> Anything we reproduce will be released publicly and labeled computational reproducibility rather than independent replication, and discrepancies will come to you first.
