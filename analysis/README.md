# Computational reproducibility plan — protocol v1.1

## Purpose

The computational component reproduces the evidence structure behind Claude Conjecture 281, locks sequence-level definitions, and tests robustness. It does not replace the prospective laboratory experiment.

## Sequence-level reproduction

Run:

```bash
python3 analysis/derive_srl_products.py --cache .cache/srl --output derived
```

The script downloads public Ensembl and RefSeq records, reconstructs the 932-, 857-, 486-, and 473-aa products, verifies their lengths and junctions, and checks the 857-aa product against the RefSeq translation. Optional `--proteome` accepts a local FASTA for exact peptide-substring checks.

The audit fixes the one-base DEL as:

- `NC_000016.10:g.4206759del`
- `ENST00000572111.1:c.1411del`
- `ENSP00000461179.1:p.Glu471ArgfsTer463`

All analysis files must declare coordinate type and strand. Plus-strand C-run and minus-strand G-run notation are not interchangeable.

## Evidence labels

Every analysis output must carry one of these labels:

- **computational_reproducibility:** reuses public data or summaries that informed the original conjecture;
- **external_molecular_replication:** uses samples and measurements that did not inform the conjecture, with outcomes fixed before inspecting associations;
- **exploratory:** any analysis outside the registered hypotheses.

Reusing GTEx, gnomAD, or public RNA-seq samples analyzed by Anthropic is not independent biological replication.

## Analysis modules

### 1. Reference and variant annotation

- Freeze reference build, transcript accessions, exon boundaries, variant representation, and protein products.
- Record GRCh38 and transcript-strand transformations explicitly.
- Use the normalized HGVS in `analysis/sequence_audit.md`.
- Validate local donor haplotypes rather than assuming the GRCh38 or UniProt sequence is universal.
- Report annotation-sensitive differences rather than selecting a favorable transcript model.

### 2. RNA-junction reproduction

- Reimplement full-exon and upstream-splice junction definitions from locked sequences.
- Quantify long-form and shared SRL reads using versioned references.
- Test exact-match and splice-aware mapping sensitivity.
- Report ambiguous, multi-mapping, and repeat-region reads.
- Preserve sample inclusion and exclusion manifests.

### 3. Allele-specific and linked-variant analysis

- Separate allele-specific expression from total transcript abundance.
- Evaluate linked marker rs9924822 without assuming it is mechanistically interchangeable with rs58255304.
- Treat association and colocalization as motivation, not causal identification.
- Do not infer individual-level causality from public summary statistics.

### 4. External replication assessment

A dataset qualifies as external molecular replication only if its samples and measurements did not contribute to the conjecture, inclusion and outcomes are fixed before genotype-outcome inspection, genotype and isoform measurements pass quality requirements, and the analysis is reported regardless of direction.

If no dataset meets these conditions, the final paper must state that independent evidence comes from the new laboratory experiment alone.

## Data provenance

Every dataset record includes accession, download date, version, checksum where available, inclusion criteria, preprocessing, and exclusions. Reference downloads are cached locally and should be assigned SHA-256 checksums in the released manifest. Controlled-access human data are never redistributed.

## Independent implementation

Key analyses should be independently reimplemented from the raw data and locked biological definitions. Replaying existing code alone is insufficient. At least one alternative mapping or summarization implementation must test whether the central RNA result depends on a particular algorithmic choice.

## Alternative explanations

The analysis plan explicitly addresses linked variants, mapping bias, transcript-annotation sensitivity, allele assignment, NMD, tissue composition, and batch effects. Bulk RNA-seq interpretations must not assume identical tissue composition across genotypes or studies.

## Power planning

```bash
python3 -m pip install -r analysis/requirements.txt
python3 analysis/power_planning.py --clone-sd 0.10 --batch-sd 0.10
```

The simulation uses conservative clone-level summaries with fixed background and genotype-by-background terms. It demonstrates planning scenarios only. Final power requires blinded variance estimates from the actual assay and differentiation workflow.

## Statistical scope

No genome-wide candidate search may be folded into the confirmatory analysis. New candidates discovered during reproduction belong in a separate exploratory report and cannot change the SRL primary endpoint.

## Planned outputs

- Sequence, transcript, protein, and diagnostic-peptide manifests.
- Accession-level sample manifest with provenance and checksums.
- Junction-count and allele-specific summary tables.
- Robustness report for mapping and annotation choices.
- Simulation-based power report using blinded variance estimates.
- Reproducibility figures with sample counts and uncertainty.
- A clear statement of which evidence is independent and which is not.
