# Computational reproducibility — protocol v1.2

## Validation layers

The repository separates:

1. **offline reference validation:** snapshots, CDS-aware sequence derivation, independent HGVS checks, and checksum manifests;
2. **computational reproducibility:** reanalysis of public data underlying the conjecture;
3. **external molecular replication:** genuinely unused samples with prospective outcomes;
4. **experimental causal validation:** new editing, molecular, functional, and rescue experiments;
5. **exploratory model predictions:** AlphaGenome and structural models, which cannot affect confirmatory decisions.

No layer is silently substituted for another.

## Offline reference audit

```bash
python3 analysis/derive_srl_products.py --output derived
```

This requires no network. It verifies all SHA-256 checksums, annotated CDS starts, independent Ensembl/NCBI HGVS records, four product sequences, committed FASTAs, and diagnostic peptides.

For the full reviewed-proteome check:

```bash
python3 analysis/download_reference_proteome.py --output .cache/uniprot_human_reviewed.fasta.gz
python3 analysis/derive_srl_products.py --output derived_with_proteome \
  --proteome .cache/uniprot_human_reviewed.fasta.gz
```

The dynamic UniProt response must match the locked SHA-256. A changed response is a new reference version, not a silent update.

## Systematic public-evidence audit

[`evidence_audit/conjecture_281_evidence_audit.md`](evidence_audit/conjecture_281_evidence_audit.md) audits Conjecture 281 claim by claim. The package includes a 35-row evidence matrix, source snapshots, SHA-256 locks, and scripts for gnomAD v4.1.1, Open Targets 26.09, GWAS Catalog, SRA RunInfo, and the Suhre et al. proteomics supplement.

Key distinctions:

- gnomAD genotype counts and the published plasma associations are reproduced, but remain associations in the same underlying datasets;
- QRS/LV-exon H4 = 0.9963335 is reported together with rs58255304 PIP = 0.2400639 and CLPP = 0.2037822, so variant-level causality is not inferred;
- the plasma peptide `ALYADTAPQDK` does not distinguish 932-aa from 857-aa protein;
- the conjecture-specific allele-specific RNA and long-read estimates remain not independently recomputed until exact sample manifests and read-level code are available;
- the QRS sample-size discrepancy (142,414 on the conjecture page versus 212,199 in the current GWAS Catalog) is explicit.

Reproduction commands and source limitations are documented in the audit. These analyses do not modify PREREG v1.2 or H1–H4.

## Full hierarchical power analysis

```bash
python3 -m pip install -r analysis/requirements.txt
python3 analysis/power_planning.py --simulations 500 --output results/power.json
```

The simulator explicitly generates two backgrounds, two genotypes per background, independent clones, batches within clones, and technical measurements. It fits fixed genotype, background, and genotype-by-background effects with random clone and batch components.

The primary estimand is the equal-weight average of the two background-specific genotype effects. Background-specific estimates and interaction are always reported. Sign reversal precludes a unified claim regardless of the average.

Current 500-simulation scenarios give 85% average-effect power for a homogeneous 20% reduction under planning SDs of 0.10/0.10/0.05. Null false positives are 7.2% and coverage is 92.8%, so final submission requires blinded pilot variances, null calibration, convergence auditing, and clone-level small-sample sensitivity. The stored JSON is a scenario report, not an empirical power guarantee.

## Consistency tests

```bash
python3 analysis/consistency_tests.py
python3 analysis/consistency_tests.py --word /path/to/protocol.docx
```

The tests cover checksum manifests, YAML/FASTA product lengths, design arithmetic, independent variant locks, diagnostic-peptide positions, current power summaries, exploratory splice outputs, evidence-audit source checksums and causal-claim limits, and an actual hierarchical mixed-model fit. The optional DOCX mode checks key values against Markdown and YAML.

## Public-data analysis rules

Every output is labeled `computational_reproducibility`, `external_molecular_replication`, or `exploratory`. Reusing GTEx, gnomAD, or public RNA-seq samples analyzed by Anthropic is not independent biological replication.

Every dataset record includes accession, download date, version, checksum where available, inclusion criteria, preprocessing, and exclusions. Controlled-access data are never redistributed.

Key analyses require independent implementation from raw data and locked biological definitions. Alternative explanations include linked variants, mapping bias, annotation sensitivity, allele assignment, NMD, tissue composition, and batch effects. No genome-wide search may alter the confirmatory SRL endpoint.

## Exploratory models

See `analysis/model_predictions/README.md`. AlphaGenome 2 and SpliceAI/Pangolin/MMSplice have been run as exploratory analyses with committed reports and outputs. SimpleFold2 files are sequence-locked inputs only; SimpleFold2 has not been run. Structural predictions do not demonstrate binding, affinity, stability, or physiological function.
