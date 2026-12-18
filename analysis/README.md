# Computational reproducibility plan

## Purpose

The computational component reproduces the evidence structure behind Claude Conjecture 281 and tests the robustness of its definitions. It does not replace the prospective laboratory experiment.

## Evidence labels

Every analysis output must carry one of these labels:

- **computational_reproducibility:** reuses public data or summaries that informed the original conjecture;
- **external_molecular_replication:** uses samples and measurements that did not inform the conjecture, with outcomes fixed before inspecting associations;
- **exploratory:** any analysis outside the registered hypotheses.

Reusing GTEx, gnomAD, or public RNA-seq samples analyzed by Anthropic is not independent biological replication.

## Analysis modules

### 1. Reference and variant annotation

- Freeze reference build, transcript accessions, exon boundaries, and variant representation.
- Record GRCh38 and transcript-strand transformations explicitly.
- Validate the rs58255304 representation against an independent reference source.
- Report all annotation-sensitive differences rather than selecting a favorable transcript model.

### 2. RNA-junction reproduction

- Reimplement full-exon and upstream-splice junction definitions.
- Quantify long-form and shared SRL reads using versioned references.
- Test exact-match and splice-aware mapping sensitivity.
- Report ambiguous and multi-mapping reads.
- Preserve sample inclusion and exclusion manifests.

### 3. Allele-specific and linked-variant analysis

- Separate allele-specific expression from total transcript abundance.
- Evaluate the linked marker rs9924822 without assuming it is mechanistically interchangeable with rs58255304.
- Treat association and colocalization as motivation, not causal identification.
- Do not infer individual-level causality from public summary statistics.

### 4. External replication assessment

A dataset qualifies as external molecular replication only if all conditions hold:

1. Its samples and measurements did not contribute to the conjecture.
2. Inclusion criteria and outcome definitions are fixed before genotype-outcome inspection.
3. Genotype and isoform measurements meet prespecified quality requirements.
4. The analysis is reported regardless of direction.

If no dataset meets these conditions, the final paper must state that independent evidence comes from the new laboratory experiment alone.

## Reproducibility requirements

- Pin software and reference versions.
- Store accession-level manifests and checksums where available.
- Generate raw-to-summary outputs through scripts without manual table editing.
- Use immutable analysis releases for the final manuscript.
- Publish the deviations log alongside results.
- Never redistribute controlled-access human data.

## Statistical scope

No genome-wide candidate search may be folded into the confirmatory analysis. New candidates discovered during reproduction belong in a separate exploratory report and cannot change the SRL primary endpoint.

## Planned outputs

- Reference and annotation manifest.
- Accession-level sample manifest.
- Junction-count and allele-specific summary tables.
- Robustness report for mapping and annotation choices.
- Reproducibility figures with batch/sample counts and uncertainty.
- A clear statement of which evidence is independent and which is not.
