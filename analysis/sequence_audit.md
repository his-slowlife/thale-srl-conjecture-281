# Sequence-level audit of SRL Conjecture 281

**Audit version:** 1.2  
**Date:** 18 December 2026  
**Status:** offline reference-sequence validation; not biological validation

## Conclusion

Four sequences are reconstructed unambiguously **relative to the selected, locked transcript and reference records**: 932-aa full-length long SRL, 857-aa upstream-splice SRL, 486-aa reference NMD-annotated SRL, and 473-aa canonical short SRL. This says nothing about their expression, stability, localization, or existence as intact proteins in cardiomyocytes.

The audit supports diagnostic-peptide development but does not validate an assay. A retained-region peptide cannot establish an intact proteoform. Two 932-aa peptide readouts from one digest are sequence-specific measurements, not independent analytical methods. Separate intact-protein evidence remains mandatory.

## 1. Variant lock

| Field | Locked representation |
|---|---|
| Assembly | GRCh38; SRL minus strand |
| Variant | rs58255304 |
| VCF | `chr16:4206754 TC>T` |
| Ensembl mapping | 16:4206755–4206759; CCCCC/CCC/CCCC on plus strand |
| Genomic HGVS | `NC_000016.10:g.4206759del` |
| Transcript HGVS | `ENST00000572111.1:c.1411del` |
| Protein consequence reported by Ensembl | `ENSP00000461179.1:p.Glu471ArgfsTer463` |
| NCBI SPDI | `NC_000016.10:4206754:CCCCC:CCCC` |

Independent snapshots from Ensembl Variant Recoder and NCBI RefSNP confirm the one-base genomic deletion. All files declare whether coordinates are genomic, cDNA, CDS, or protein positions. Plus-strand C-run and coding G-run notation are not interchangeable.

## 2. Offline reference lock

Ensembl sequence endpoints do not accept version suffixes such as `.1` in the sequence ID. Version locking therefore uses:

- committed lookup metadata containing transcript version, assembly, exons, strand, and translation;
- committed cDNA and protein FASTA snapshots;
- SHA-256 for every snapshot and derived sequence;
- annotated CDS-start calculation from exon/translation metadata rather than a first-ATG heuristic;
- independent Ensembl and NCBI HGVS snapshots.

Run from the repository root without network access:

```bash
python3 analysis/derive_srl_products.py --output derived
```

The script fails on any missing snapshot, checksum mismatch, transcript-version change, CDS inconsistency, HGVS discrepancy, product-length mismatch, committed-FASTA mismatch, or diagnostic-peptide mismatch.

## 3. Product reconstruction

### Reference INS product: 486 aa

`ENST00000572111.1` is annotated as `nonsense_mediated_decay`. Translation from the annotated CDS start produces 486 aa and exactly matches the saved Ensembl protein. The product shares the first 470 aa with the reconstructed 932-aa product and then has a distinct 16-aa C terminus.

### One-base DEL product: 932 aa

Deleting the base corresponding to `c.1411del` restores frame and produces 932 aa. The sequence agrees in length and diagnostic C-terminal region with UniProt `Q86TD4-1`, but differs at residues 294 and 296: GRCh38/RefSeq-derived N294/S296 versus UniProt S294/A296. These differences do not affect the diagnostic peptides below, but donor haplotypes and constructs must be sequenced individually.

### Upstream-splice product: 857 aa

Removing the 226-nt segment at cDNA positions 1221–1446 restores frame and produces 857 aa. The translation exactly matches `NP_001422369.1`, encoded by `NM_001435440.1`. The 932- and 857-aa products share a 404-aa N-terminal prefix and a 453-aa C-terminal suffix.

### Short product: 473 aa

`ENST00000399609.7` encodes the 473-aa canonical short product. Long and short products cannot be distinguished by shared C-terminal peptides.

## 4. Diagnostic peptide map

Candidates below are sequence-derived and require empirical heavy-standard, fragmentation, digestion, matrix, and sensitivity validation.

| Product | Protease | Candidate | Position | Role |
|---|---|---|---|---|
| 932 aa | Trypsin | `AEEPEEGHQGR` | 461–471 | Within the region absent from 857 |
| 932 aa | Trypsin | `ESPIIVAQEETEDANEEAPLR` | 472–492 | Retained-region/shared-C-terminal junction |
| 486 aa | Trypsin | `AEEPEEGHQGEGESHHCCPGR` | 461–481 | Frameshift-specific C terminus |
| 857 aa | AspN | `DPQEAEEPQEGGAPQEGGEPQEEETE` | 383–408 | 857-specific junction; long and acidic |
| 473 aa | Trypsin | `ALVLLGCLLASLLFSGQAEETEDANEEAPLR` | 3–33 | Short-form N-terminal junction |

No suitable zero- or one-missed-cleavage tryptic peptide unique to the 857-aa junction was identified under the initial 7–35-aa window. The 857-aa product therefore requires a junction-aware assay such as AspN-PRM or another validated method. Subtraction from total SRL is not confirmatory.

## 5. Reviewed-proteome cross-check

The audited reference is UniProt reviewed human proteins plus reviewed isoforms, **42,560 sequence records**, downloaded 18 December 2026. The earlier value of 42,581 counted every `>` character; 21 protein descriptions contain an additional `>` and are not additional records. The dynamic URL, byte count, record count, and SHA-256 are locked in `reference/proteome_manifest.json`. The snapshot is committed as `reference/snapshots/uniprot_human_reviewed.fasta.gz` with the same SHA-256, so the pre-host rebuild in CI does not depend on the dynamic UniProt API.

Download and verify the matching snapshot:

```bash
python3 analysis/download_reference_proteome.py --output .cache/uniprot_human_reviewed.fasta.gz
```

Then reproduce the exact-substring checks:

```bash
python3 analysis/derive_srl_products.py \
  --output derived_with_proteome \
  --proteome .cache/uniprot_human_reviewed.fasta.gz
```

If the current UniProt response differs, the downloader fails rather than silently replacing the audited reference. A new reference requires a new versioned manifest and review.

Both 932-aa candidates occurred only in `Q86TD4-1`; the 473-aa candidate occurred only in canonical `Q86TD4`. The 486- and 857-aa candidates were absent from the reviewed reference set. This does not guarantee specificity against every unreviewed, variant, contaminant, or laboratory-matrix sequence.

## 6. Confirmatory analytical gate

1. Lock donor-specific haplotypes and expected product sequences.
2. Obtain concordant sequence-specific 932-aa peptide measurements.
3. Use a separate immunopurification plus intact/top-down/middle-down or validated size-resolved method for integrity.
4. Estimate sample-preparation, digestion, recovery, and instrument variance using independent biological samples and standards.
5. Detect 857 aa directly through a junction-aware assay and search explicitly for 486 aa.
6. Establish heavy-standard response, linearity, lower limit of quantification, carryover, recovery, and matrix effects before unblinding.
7. If intact-protein or junction validation fails, mark the endpoint not evaluable; never substitute RNA silently.

## Sources

- Anthropic Conjecture 281: https://conjectures.claude.com/genome-gazing/281
- Ensembl Variant Recoder: https://rest.ensembl.org/variant_recoder/human/rs58255304
- NCBI RefSNP: https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/58255304
- RefSeq NM_001435440.1: https://www.ncbi.nlm.nih.gov/nuccore/NM_001435440.1
- UniProt Q86TD4: https://www.uniprot.org/uniprotkb/Q86TD4/entry
