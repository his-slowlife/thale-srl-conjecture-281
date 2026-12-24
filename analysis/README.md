# Computational reproducibility — modular pre-host protocol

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
- the conjecture-specific allele-specific RNA and long-read estimates remain not independently recomputed until exact sample manifests and read-level code are available, which are requested in [`evidence_audit/data_request_conjecture_281.md`](evidence_audit/data_request_conjecture_281.md);
- Young et al. Supplementary Data 8 resolves the QRS sample sizes and scales: 142,414 is the multi-ancestry rs58255304 N, 172,518 is the European variant N, and 212,199 is the study-wide European maximum; DEL effects are +0.0267 SD and +0.2097 ms in separate analyses.

Reproduction commands and source limitations are documented in the audit. These dated analyses leave the archived v1.2 baseline unchanged and do not independently confirm H1–H4.

## Stage 0 feasibility — is the long exon expressed in the model?

```bash
python3 analysis/stage0_feasibility/srl_junction_feasibility.py
```

[`stage0_feasibility/stage0_feasibility.md`](stage0_feasibility/stage0_feasibility.md) measures the three competing donors that share the SRL acceptor at `chr16:4,204,634` across public SRA samples indexed by Snaptron, and compares hiPSC-cardiomyocytes with adult myocardium. All three junctions are annotated.

All three competing junctions are annotated, and 53.8% of 707 public hiPSC-CM samples carry at least one long-exon read, so the splice-route biology the conjecture describes is present in the model. Whether it is routed as in tissue is unresolved: conditioned on samples with at least 20 SRL junction reads, the per-sample long-exon share is 0.1985 against 0.1905, a difference of +0.008 with a 95% bootstrap interval of [−0.030, +0.054], while the mean bypass fraction differs by −0.117 with an interval excluding zero. That one interval is the least robust number in the analysis: its sign flips under a stricter sample labelling, and under the alternative endpoint definition that counts bypass against all SRL junction reads rather than long-exon reads only, the difference becomes +0.0066 with an interval covering zero. Those are two estimands over different sample sets, so neither refutes the other, but together they show the apparent difference is not robust across endpoint definitions and sample inclusion rules. No equivalence is claimed, and no population-level donor-routing claim is supported either. The constraint is depth: median SRL junction depth is 2 in hiPSC-CM against 82.5 in adult heart, and only 8.1% of hiPSC-CM samples reach a depth at which proportions are estimable. Fetal heart sits near adult tissue, so the shortfall is a property of the hiPSC-CM preparation rather than of developmental stage alone.

This is exploratory analysis of third-party public data. It does not authorize a maturation protocol, measure any donor line used here, or provide confirmatory evidence for the active pre-host hypotheses.

## Full hierarchical power analysis

```bash
python3 -m pip install -r analysis/requirements.txt
python3 analysis/power_planning.py --simulations 500 --output results/power.json
```

The simulator explicitly generates two backgrounds, two genotypes per background, independent clones, batches within clones, and technical measurements. It fits fixed genotype, background, and genotype-by-background effects with random clone and batch components.

The primary estimand is the equal-weight average of the two background-specific genotype effects. Background-specific estimates and interaction are always reported. Sign reversal precludes a unified claim regardless of the average.

The original 500-simulation scenarios give 85% normal-reference average-effect power for a homogeneous 20% reduction under planning SDs of 0.10/0.10/0.05. The stored JSON is a historical scenario report, not an empirical power guarantee.

[`power_calibration_v2/power_calibration_v2.md`](power_calibration_v2/power_calibration_v2.md) now reports 5,000 actual REML fits per primary scenario, 10,000 clone-level simulations, 2,000 × 499 clone-level parametric-bootstrap sensitivity, four-clone scenarios, and shared-batch sensitivity. For three nested clones, normal mixed-model null rejection is 8.00% and coverage 92.00%; clone-level t(8) gives 5.10%, 94.90%, and 77.84% power for the homogeneous 20% reduction. Four clones give 90.23% clone-level power under unchanged hypothetical variances. These results do not modify PREREG or authorize outcome-driven expansion. The committed fixture has now been executed in R/lmerTest and is reported in [`statistical_validation/`](statistical_validation/); this is a single-fixture implementation check, not final-layout calibration.

[`power_sensitivity_v3/power_sensitivity_v3.md`](power_sensitivity_v3/power_sensitivity_v3.md) adds 64 scenarios with 20,000 simulations each. It covers 20%/35%/50% H1/H2 effects over a grid in which clone SD and batch SD move together from 0.10 to 0.25 at a fixed technical SD of 0.05, plus a paired 1-Hz/3-Hz H3 interaction with explicit response heterogeneity. At a 20% effect, H1/H2 power is 76.86%/90.73% for three/four clones at SD 0.10 and 28.27%/38.52% at SD 0.20. H3 remains conditional and requires blinded response-variance estimates. Full CSV outputs, exact seeds, noncentral-t checks, and SHA-256 provenance are committed.

The 76.86% here and the 77.84% from calibration v2 estimate the same quantity by independent Monte Carlo runs; the exact noncentral-t value is 77.27%, published per cell in the `theoretical_power` column. Read the 20% row as a detection floor rather than an expectation: the conjecture's reported long-exon allelic ratio of 0.39 corresponds to roughly a 61% reduction, and at a 50% reduction three-clone power is 98.88% at SD 0.20 and 92.49% at SD 0.25. Power is therefore binding on H3 and on small molecular effects, not on the molecular effect sizes the conjecture actually predicts. No protein effect size is inferred from an RNA ratio.

The [proposed Statistical Analysis Addendum v1.0](../protocol/statistical_analysis_addendum_v1_0.md) translates these findings into a prospective, not-yet-active inference rule. It specifies clone-level t as primary only after approval before unblinding, requires the actual batch/plate manifest and exact-layout calibration, and defines a blinded 80%-power rule for three versus four clones. No actual laboratory layout or variance estimate is asserted.

## Figures

```bash
python3 analysis/generate_figures.py --font-dir /path/to/cormorant-garamond
```

The generator writes both SVGs **and** `analysis/figures/provenance.json` in one run. Commit them together: a figure committed without its regenerated manifest breaks the provenance chain and now fails CI.

The committed SVGs were produced with local static Cormorant Garamond 400/700 instances, recorded in the manifest's `font` field. **Those static instance files are not redistributed in this repository.** The variable TTF and WOFF2 subsets in `docs/assets/fonts/` serve the documentation track and are not the static Regular/Bold inputs expected by `--font-dir`. In the SVGs, `svg.fonttype: none` keeps text as text rather than paths, so the committed files reference the family by name. Without `--font-dir` the generator falls back to the Matplotlib serif family and produces different bytes and a different `font` field. Byte-identical regeneration therefore requires the same static font instances and the pinned Matplotlib version; the committed manifest remains verifiable by checksum regardless.

## Pre-host design and audit packages

Seven packages were added after the modular plan replaced the v1.2 narrative. The first four are rebuilt or hash-checked in CI; the last three are not, so a committed output that stops matching its code fails nothing.

| Package | What it is | In CI |
|---|---|---|
| [`prehost_design/`](prehost_design/) | Executable RNA and proteomics design packs, transcriptome and genome BLAST specificity screens, synthetic LC-MS robustness benchmark, full-haplotype editing reconstruction, and the [genome-wide pegRNA off-target screen](prehost_design/editing/offtarget/editing_offtarget_report.md) | rebuilt, with BLAST and R outputs hash-checked only |
| [`statistical_validation/`](statistical_validation/) | Executed R/lmerTest/pbkrtest checks: single-fixture baseline and [expanded Kenward–Roger calibration](statistical_validation/expanded_validation_report.md) | hash-checked; R is not rerun |
| [`donor_haplotype_screening/`](donor_haplotype_screening/donor_haplotype_report.md) | Local haplotype, LD and primer/pegRNA variant-overlap screen, plus a genotyping checklist for public hiPSC lines. No donor line is genotyped here | hash-checked |
| [`binder_structural_triage/`](binder_structural_triage/binder_structural_triage_report.md) | Optional AlphaFold DB accessibility triage of the 144 SRL-857 junction windows. No 857 structure or affinity claim | hash-checked |
| [`public_evidence/`](public_evidence/public_evidence_report.md) | What open proteomics atlases, population frequencies and archaic hominin genomes already show for `rs58255304`. Not the same thing as [`evidence_audit/`](evidence_audit/), which audits the conjecture's own claims | no |
| [`phenotype_qtl_audit/`](phenotype_qtl_audit/phenotype_qtl_report.md) | Phenotype and QTL audit of `rs58255304` and LD proxy `rs9924822` over GTEx v10, Open Targets, the GWAS Catalog, FinnGen R13, ClinVar and 1000 Genomes | no |
| [`proteoform_biophysics/`](proteoform_biophysics/README.md) | Physicochemical and Ca²⁺-buffering profile of the four products, AlphaFold DB v6 context, disorder prediction, ortholog conservation, and the web export | no |

Each of the three ungated packages ships its own committed snapshots and a rebuild script, so none of them needs the network. `phenotype_qtl_audit/` has been rerun from this repository: its tables, summary JSON and Markdown report reproduce exactly, while its PNG and SVG bytes depend on the local Matplotlib version and available fonts in the same way `analysis/figures/` does. `proteoform_biophysics/` additionally needs Biopython and `metapredict` v3.1.1, which pulls in PyTorch, so it carries heavier dependencies than `analysis/requirements.txt` and has not been rerun here.

## Consistency tests

```bash
python3 analysis/consistency_tests.py
python3 analysis/consistency_tests.py --word /path/to/protocol.docx
```

These run in CI on every push and pull request via [`.github/workflows/consistency.yml`](../.github/workflows/consistency.yml).

The tests cover checksum manifests, YAML/FASTA product lengths, design arithmetic, independent variant locks, diagnostic-peptide positions, original power summaries, completed calibration-v2 outputs, exploratory splice outputs, evidence-audit source checksums and causal-claim limits, the pre-host design outputs, the absence of git merge-conflict markers in tracked text files, resolution of relative links in Markdown files, and an actual hierarchical mixed-model fit. CI also rebuilds the pre-host design package with [`check_rebuild.py`](prehost_design/check_rebuild.py), which runs `run_all --skip-r` and requires every regenerated code, source and output hash to match the committed provenance. The committed reference-wide BLAST results and the committed R fixture output are reused by that rebuild, so BLAST and R/lmerTest are not rerun in CI and those outputs are hash-checked only. The optional DOCX mode checks an external copy of the protocol against its original key values, not later supplementary additions; no DOCX is committed here, so it runs only when a path is supplied by hand.

## Public-data analysis rules

Every output is labeled `computational_reproducibility`, `external_molecular_replication`, or `exploratory`. Reusing GTEx, gnomAD, or public RNA-seq samples analyzed by Anthropic is not independent biological replication.

Every dataset record includes accession, download date, version, checksum where available, inclusion criteria, preprocessing, and exclusions. Controlled-access data are never redistributed.

Key analyses require independent implementation from raw data and locked biological definitions. Alternative explanations include linked variants, mapping bias, annotation sensitivity, allele assignment, NMD, tissue composition, and batch effects. No genome-wide search may alter the confirmatory SRL endpoint.

## Exploratory models

See `analysis/model_predictions/README.md`. AlphaGenome 2 and SpliceAI/Pangolin/MMSplice have been run as exploratory analyses with committed reports and outputs. SimpleFold2 files are sequence-locked inputs only; SimpleFold2 has not been run. Structural predictions do not demonstrate binding, affinity, stability, or physiological function.

## `proteoform_assay/` — can 932 and 857 be told apart?

An exhaustive in-silico screen over eight proteases, up to two missed cleavages, and every 6- to 40-residue peptide in the four reconstructed products, scored for uniqueness among the products, uniqueness in the checksum-locked reviewed human proteome, and observability.

857 is 932 with a single 75-residue block removed, so only junction-spanning peptides can be 857-specific. No candidate on either side passes the strict screen, 932 included, so the two sides are compared by how far they miss: seven of nine usable 932 candidates carry one flag, against two of nine on the 857 junction, most of which carry three or four. Eight of nine 857 candidates lack any internal basic residue, which is a positive-mode liability rather than a barrier. Conventional positive-mode targeted bottom-up MS is therefore not supported as a reliable primary readout for 857, which is a statement about this prespecified screen and not a proof of impossibility.

Two further results shape the protocol. The subtraction route is broken: the 932/857 shared prefix lies entirely inside 486 and the shared suffix entirely inside 473, so no stretch of seven residues or more is unique to the 932/857 pair, and `total − 932` equals `857 + 486 + 473`. The intact route is not, because all four products separate by mass, the 932/857 average neutral sequence-mass gap being 8,046.4 Da or 7.98%. That separation is supported by calculation and unvalidated in matrix. The resulting architecture and its gates are in [`protocol/proteoform_assay_feasibility_v1_0.md`](../protocol/proteoform_assay_feasibility_v1_0.md).
