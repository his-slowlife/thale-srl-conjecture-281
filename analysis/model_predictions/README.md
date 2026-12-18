# Exploratory model predictions

These work packages are **outside the confirmatory H1–H4 endpoints**. Model outputs cannot change the registered primary endpoint, decision thresholds, or interpretation rules. No model predictions have been run or reported by the current repository.

## 1. AlphaGenome 2 — variant and splicing assessment

Official documentation confirms that AlphaGenome 2 supports variant scoring with RNA expression, splice-site, splice-site-usage, and splice-junction outputs. It requires an API key. The locked VCF-style deletion is:

```text
chromosome: chr16
position: 4206754
reference_bases: TC
alternate_bases: T
```

This is the left-anchored representation of the one-base deletion on the plus strand. It is consistent with NCBI SPDI `NC_000016.10:4206754:CCCCC:CCCC` and HGVS `NC_000016.10:g.4206759del`. Do not submit `ENST00000572111.1:c.1411del` as a genomic REF/ALT variant.

The supplied `alphagenome_srl.py` utility:

1. reads the API key only from `ALPHAGENOME_API_KEY`;
2. saves supported conditions and lists heart/cardiac/muscle candidates;
3. requires explicit selection of a supported condition rather than assuming a cardiomyocyte condition exists;
4. runs RNA_SEQ, SPLICE_SITES, SPLICE_SITE_USAGE, and SPLICE_JUNCTIONS scorers;
5. saves tidy scores, variant metadata, package version, condition, and imputation metadata.

Example:

```bash
python3 -m pip install alphagenome anndata pandas
export ALPHAGENOME_API_KEY="..."
python3 analysis/model_predictions/alphagenome_srl.py --list-conditions
python3 analysis/model_predictions/alphagenome_srl.py \
  --condition 'VERIFIED_SUPPORTED_CONDITION' \
  --output results/alphagenome
```

Indel scores require indel-appropriate controls and must not be interpreted using SNV-calibrated cutoffs. Inspect REF/ALT tracks and `imputation_mode`, not only scalar scores. A low score is not evidence of no biological effect.

## 2. SimpleFold2 — exploratory structural hypotheses

SimpleFold2 and an independent AlphaFold 3 baseline may be used to explore SRL–SERCA2a interfaces. The sequence lock uses:

- four committed SRL products in `reference/derived/`;
- human SERCA2a isoform `P16615-2`, 997 aa, in `reference/snapshots/ATP2A2_SERCA2a_P16615-2.fasta`.

Do not substitute canonical `P16615-1`, which is SERCA2b and 1042 aa.

`make_simplefold_inputs.py` creates OpenFold3-compatible complex queries with five prespecified seeds. It does not run a model or make a biological claim.

```bash
python3 analysis/model_predictions/make_simplefold_inputs.py --output results/simplefold_inputs
```

After installing the official package and obtaining the model weights, a host with suitable compute can run SimpleFold2 using its documented CLI. Record model checkpoint, code commit, backend, sampler settings, MSA mode, seeds, confidence outputs, and all generated structures.

### Interpretation limits

- SRL contains extensive low-complexity and acidic regions; predicted interfaces may be unreliable.
- SERCA2a is a membrane pump, while SRL is luminal. Co-folding does not recreate the membrane, ion gradients, glycosylation, or physiological dynamics.
- Structural confidence is not binding affinity.
- Best-of-N selection is not equivalent to an automatically selected prediction.
- Independent seeds and model families test robustness, not experimental truth.
- No structural output is evidence for or against H1–H4 unless a separate prospective experiment tests it.

CellGemma is deferred until suitable project-specific baseline expression data exist. Apple Foundation Models are not part of this biological model stack.

## Official references

- AlphaGenome 2 getting started: https://www.alphagenomedocs.com/getting_started.html
- AlphaGenome variant scoring and indel handling: https://www.alphagenomedocs.com/variant_scoring.html
- SimpleFold2 paper: https://arxiv.org/abs/2612.08478
- SimpleFold2 official repository: https://github.com/apple-aiml-research/ml-simplefold
- SERCA2a UniProt record: https://www.uniprot.org/uniprotkb/P16615/entry
