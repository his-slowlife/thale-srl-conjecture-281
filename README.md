# Thale × Claude Conjecture 281

**A preregistered causal test of a common human SRL frameshift affecting sarcalumenin isoforms and cardiac calcium handling.**

## Status

Stage 1 research protocol. This repository currently contains the study rationale, registered outcomes, computational reproducibility plan, experimental design, and scientific narrative for an Anthropic Exploration Grant. **No new experimental results are reported or implied.**

## Scientific question

Does the common human SRL variant **rs58255304** causally reduce full-length long-form sarcalumenin, increase the predicted shortened proteoform, and alter **SERCA2a-dependent calcium handling under sustained cardiac demand**?

The project tests [Claude Conjecture Genome Gazing 281](https://conjectures.claude.com/genome-gazing/281). It separates three claims that should not be conflated:

1. **RNA processing:** allele-specific splicing and abundance of long-form SRL transcripts.
2. **Proteoforms:** direct measurement of full-length and shortened long-form sarcalumenin.
3. **Physiology:** SERCA2a stability and calcium reuptake under basal and sustained-demand conditions.

## Design at a glance

- Reciprocal precision editing in two donor hiPSC backgrounds.
- Two independently edited clones per genotype and background.
- Independent cardiomyocyte differentiation batches as the experimental unit.
- Junction-specific RNA assays and long-read transcript sequencing.
- Heavy-standard targeted proteomics for isoform-resolved protein measurement.
- SERCA2a stability, caffeine-releasable SR calcium, and SERCA-dependent calcium-transient decay.
- Matched-expression rescue with full-length and shortened long-form constructs.
- Blinded assays, prospective exclusion rules, and explicit support/refutation/inconclusive criteria.

The primary endpoint is the abundance of full-exon-encoded long sarcalumenin normalized to total sarcalumenin in INS/INS versus DEL/DEL hiPSC-CMs under basal conditions.

## Repository map

- [`paper/registered_report.md`](paper/registered_report.md) — scientific manuscript in Stage 1 Registered Report form.
- [`grant/anthropic_application.md`](grant/anthropic_application.md) — scientific grant narrative; institutional claims are deliberately not fabricated.
- [`protocol/study.yml`](protocol/study.yml) — machine-readable confirmatory protocol.
- [`analysis/README.md`](analysis/README.md) — computational reproducibility and inference rules.
- [`data/datasets.yml`](data/datasets.yml) — public and controlled-access resources identified for reproduction.

## Open-science policy

Public-data analyses that reuse datasets underlying the original conjecture are labeled **computational reproducibility**, not independent biological replication. Independent causal evidence must come from new experiments or genuinely unused datasets.

All confirmatory outcomes are to be released, including negative and inconclusive results. Any protocol amendment must be dated and disclosed. Exploratory analyses cannot replace the registered primary endpoint.

## Funding pathway

Anthropic describes an initial award of **$120,000 in cash and $100,000 in Claude credits per conjecture**, subject to eligibility and review. Applicants must be researchers at academic or nonprofit institutions; for-profit companies are not eligible. See the [official Grants FAQ](https://conjectures.claude.com/grants-faq) before submission. Funding is competitive and is not implied by this repository.

## Current limitations

The protocol requires an actual host laboratory with hiPSC-CM, precision-editing, targeted-proteomics, and calcium-imaging capabilities. No institutional affiliation, laboratory track record, or experimental capability is asserted until confirmed by the participating investigators.

## Citation

Cite the original conjecture when referring to its evidence and cite this repository only for the prospective protocol and any subsequently released analysis. The protocol version is **1.0, 18 December 2026**.
