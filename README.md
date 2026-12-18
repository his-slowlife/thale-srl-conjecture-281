# Thale × Claude Conjecture 281

**Preregistered experimental protocol for a causal test of a common human SRL frameshift affecting sarcalumenin isoforms and cardiac calcium handling.**

## Status

**Protocol version 1.1.** This repository contains the study rationale, sequence-level audit, registered outcomes, computational reproducibility plan, experimental design, power-planning code, and scientific narrative for an Anthropic Exploration Grant. **No new experimental results are reported or implied.**

This is a **preregistered experimental protocol / Stage 1 Registered Report proposal**, not a formally accepted Registered Report. Formal Stage 1 status requires review by a journal offering that format before confirmatory results are known.

## Scientific question

Does the common human SRL variant **rs58255304** causally reduce full-length long-form sarcalumenin, increase the predicted shortened proteoform, and alter **SERCA2a-dependent calcium handling under chronic tachycardic stress**?

The project tests [Claude Conjecture Genome Gazing 281](https://conjectures.claude.com/genome-gazing/281). It separates three levels of claim:

1. **Molecular:** allele-specific SRL RNA processing and production of distinct sarcalumenin proteoforms.
2. **Functional:** SERCA2a stability and calcium reuptake under basal and chronic-pacing conditions.
3. **Geroscience interpretation:** possible relevance to cardiac resilience and age-related loss of reserve. This is a future research implication, not an experimental demonstration of a geroprotector.

## What changed in version 1.1

- Added a reproducible sequence audit locking HGVS notation and four protein products: 932, 857, 486, and 473 aa.
- Replaced single-peptide protein logic with diagnostic peptides plus mandatory intact-protein or equivalent integrity evidence.
- Identified the lack of a suitable unique tryptic peptide for the 857-aa junction; added AspN-PRM as a candidate requiring empirical validation.
- Increased the minimum design from two to three edited clones per genotype and background.
- Made donor background a fixed factor with a genotype-by-background interaction.
- Added clone-level simulation-based power planning and blinded variance adaptation.
- Reframed 3 Hz exposure as chronic tachycardic stress, with capture, viability, apoptosis, and nonspecific-injury controls.
- Added orthogonal NMD perturbation, rescue localization/stability controls, and explicit submission blockers.
- Extended the critical path to nine months while retaining a public preliminary-progress target by month six if funded.

## Design at a glance

- Reciprocal precision editing in two donor hiPSC backgrounds; prime editing is preferred, subject to host-laboratory validation.
- At least three independently edited clones per genotype and background, with two independent differentiations per clone.
- Independent clones provide genetic replication; differentiation batches provide experimental replication within clones.
- Sequence-locked junction-specific RNA assays and long-read transcript sequencing.
- Two diagnostic 932-aa peptides plus mandatory intact-protein evidence.
- Direct junction-aware detection of the 857-aa product and explicit search for the 486-aa frameshift product.
- SERCA2a abundance and half-life, caffeine-releasable SR calcium, and SERCA-dependent transient decay.
- Matched-expression rescue only after localization, SR targeting, and stability are verified.

The primary endpoint is **orthogonally confirmed full-length long SRL abundance normalized to total SRL** in INS/INS versus DEL/DEL hiPSC-CMs under basal conditions. If intact-protein validation fails, the endpoint is not evaluable; RNA cannot be silently substituted.

## Repository map

- [`paper/preregistered_protocol.md`](paper/preregistered_protocol.md) — revised scientific manuscript, protocol version 1.1.
- [`analysis/sequence_audit.md`](analysis/sequence_audit.md) — sequence-level annotation and proteoform audit.
- [`analysis/derive_srl_products.py`](analysis/derive_srl_products.py) — reproducible reference-sequence derivation.
- [`analysis/diagnostic_peptides.tsv`](analysis/diagnostic_peptides.tsv) — candidate diagnostic peptides and validation status.
- [`analysis/power_planning.py`](analysis/power_planning.py) — conservative clone-level power scenarios.
- [`grant/anthropic_application.md`](grant/anthropic_application.md) — scientific grant narrative and submission blockers.
- [`protocol/study.yml`](protocol/study.yml) — machine-readable confirmatory protocol.
- [`analysis/README.md`](analysis/README.md) — computational reproducibility and inference rules.
- [`data/datasets.yml`](data/datasets.yml) — public and controlled-access resources identified for reproduction.

## Reproduce the sequence audit

```bash
python3 analysis/derive_srl_products.py --cache .cache/srl --output derived
```

The script verifies product lengths, junctions, and the exact match between the reconstructed 857-aa product and RefSeq. It performs reference-sequence transformations only; it does not generate biological evidence.

## Power planning

```bash
python3 -m pip install -r analysis/requirements.txt
python3 analysis/power_planning.py --clone-sd 0.10 --batch-sd 0.10
```

Under the planning scenario of a 20% ratio-scale effect and clone/batch SDs of 0.10 on the log scale, three clones and two batches per clone provide approximately 80% power in the conservative clone-level model. This is not an empirical power guarantee. Blinded assay and differentiation variance estimates are required before submission.

## Open-science policy

Public-data analyses that reuse datasets underlying the original conjecture are labeled **computational reproducibility**, not independent biological replication. Independent causal evidence must come from new experiments or genuinely unused datasets.

All confirmatory outcomes are to be released, including negative and inconclusive results. Any protocol amendment must be dated and disclosed. Exploratory analyses cannot replace the registered primary endpoint.

## Funding pathway

Anthropic describes an initial award of **$120,000 in cash and $100,000 in Claude credits per conjecture**, subject to eligibility and review. Applicants must be researchers at academic or nonprofit institutions; for-profit companies are not eligible. See the [official Grants FAQ](https://conjectures.claude.com/grants-faq) before submission. Funding is competitive and is not implied by this repository.

## Submission blockers

The protocol is not submission-ready until it has a confirmed host PI and laboratory, empirical proteoform-assay validation, blinded variance estimates and final power analysis, a calibrated pacing model, a host-specific editing and structural-QC plan, and laboratory quotations supporting the budget and timeline.

## Citation

Cite the original conjecture when referring to its evidence and cite this repository only for the prospective protocol and released analyses. Current protocol version: **1.1, 18 December 2026**. Version 1.0 remains available in Git history.
