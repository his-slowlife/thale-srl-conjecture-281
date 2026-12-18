# Exploratory AlphaGenome 2 results for SRL rs58255304

**Run date:** 18 December 2026  
**Client:** `alphagenome` 2.1.0  
**Status:** exploratory model output; not independent biological replication and not a confirmatory result

## Input lock

- Variant: `chr16:4206754 TC>T` (left-anchored VCF representation).
- HGVS: `NC_000016.10:g.4206759del`.
- Conditions, all with observed RNA and splicing tracks available at the condition level:
  - `CL:0000746` — cardiac muscle cell;
  - `UBERON:0006566` — left ventricle myocardium;
  - `UBERON:0000948_CL:0002098` — heart regular cardiac myocyte.
- Scorers: `RNA_SEQ`, `SPLICE_SITES`, `SPLICE_SITE_USAGE`, `SPLICE_JUNCTIONS`.
- API credentials are not stored in this repository or result metadata.

AlphaGenome 2 handles indels through server-side indel stitching and coordinate alignment during scoring. Its documentation warns that indel score distributions differ from SNV distributions and recommends separate thresholds or length-matched controls. Splicing scores are unsigned magnitudes; RNA scores are signed ALT-minus-REF log effects. See the official [variant-scoring documentation](https://www.alphagenomedocs.com/variant_scoring.html) and [indel tutorial](https://www.alphagenomedocs.com/colabs/v2/working_with_indels.html).

## Main findings

### 1. Predicted SRL RNA response is context-dependent

The preferred observed RNA track was selected before interpreting direction. Positive values mean higher predicted expression for DEL relative to REF; negative values mean lower expression.

| Condition | Preferred observed RNA track | RNA log(ALT/REF) | Approximate DEL vs REF change |
|---|---|---:|---:|
| Cardiac muscle cell | Total RNA-seq, ENCODE paired-end | +0.2257 | +25.3% |
| Left ventricle myocardium | PolyA RNA-seq, GTEx paired-end | +0.0449 | +4.6% |
| Heart regular cardiac myocyte | Total RNA-seq, ENCODE paired-end | −0.0660 | −6.4% |

The direction is therefore **not uniform across cardiac contexts**. These scores are model predictions with a pseudocount and track-specific calibration limits, not measured expression changes.

### 2. The reconstructed upstream junction is affected in the expected direction

The target junction `chr16:4204634-4206952:-` corresponds to the upstream-splice route reconstructed for the 857-aa product. Raw predicted counts were extracted directly from REF and ALT outputs because the scalar splice-junction scorer is unsigned.

| Condition | Observed track used for the summary | REF count | ALT count | log(ALT/REF) | Approximate change for DEL |
|---|---|---:|---:|---:|---:|
| Cardiac muscle cell | Total RNA-seq, ENCODE | 0.7447 | 0.7092 | −0.0489 | −4.8% |
| Left ventricle myocardium | PolyA RNA-seq, GTEx | 0.2068 | 0.1637 | −0.2339 | −20.9% |
| Heart regular cardiac myocyte | Total RNA-seq, ENCODE | 0.001904 | 0.001619 | −0.1627 | −15.0% |

All three contexts show **REF > ALT**, directionally consistent with greater upstream-junction use in the reference INS state than in DEL. The largest target-junction effect occurs in left ventricle myocardium, where the target is also the top-scoring SRL junction in the observed GTEx track (`unsigned score = 0.2339`).

The top-scoring junction differs across contexts: `chr16:4197915-4197999` in cardiac muscle cells, the target upstream junction in left ventricle myocardium, and `chr16:4208104-4217674` in heart regular cardiac myocytes. This reinforces context dependence rather than supporting one uniform splicing mechanism.

### 3. Other SRL splicing scores

| Condition | Donor SPLICE_SITES, observed | Acceptor SPLICE_SITES, observed | SPLICE_SITE_USAGE used | Usage score |
|---|---:|---:|---|---:|
| Cardiac muscle cell | 0.1264 | 0.0271 | Total RNA-seq, observed | 0.0400 |
| Left ventricle myocardium | 0.0311 | 0.0085 | PolyA GTEx, observed | 0.0512 |
| Heart regular cardiac myocyte | 0.0380 | 0.0609 | Total RNA-seq, observed | 0.0164 |

These are unsigned maxima and do not identify which site increased or decreased. They should be used to prioritize inspection of raw tracks, not as evidence of a specific splice mechanism.

## Interpretation

The results provide **exploratory, directionally consistent support for differential use of the reconstructed upstream junction**. They do not establish:

- differential RNA processing in real cardiomyocytes;
- increased 857-aa RNA or protein abundance;
- production or stability of any reconstructed proteoform;
- a SERCA2a or calcium-handling phenotype;
- statistical significance or clinical relevance.

The heart regular cardiac myocyte target counts are close to zero, and the left-ventricle target counts are below one in the observed track. Relative log changes at such low predicted counts are particularly fragile. RNA directions differ across contexts, so a generalized statement that DEL increases SRL expression is not supported.

## Required next checks

1. Compare the predicted junction with actual SRL long-read and junction-read data.
2. Use length-matched control indels before interpreting effect magnitude; do not apply SNV-calibrated cutoffs.
3. Inspect all REF/ALT splice-site and usage tracks around the locked exon and record imputation mode per track.
4. Test the same junction experimentally using the sequence-locked assay.
5. Keep this analysis outside H1–H4 and the primary decision rules.

## Files

- `alphagenome_srl_summary.csv` — condition-level summary with track provenance.
- `target_upstream_junction_summary.csv` — raw REF/ALT counts for all three tracks in each condition.
- `provenance.json` — package version, variant, conditions, and scorers; no credentials.
- `extract_alphagenome_junctions.py` — reproducible raw-junction extraction.

The presence of these model outputs does not change the protocol's submission blockers or laboratory-validation requirements.
