# Sequence-level audit of SRL Conjecture 281

**Audit version:** 1.0  
**Date:** 18 December 2026  
**Status:** in-silico derivation and reference cross-check; not experimental validation

## Executive conclusion

The three long-form-related products proposed in the protocol can be reconstructed unambiguously at the sequence level:

- **932 aa:** full-length long-form product after the one-base DEL allele restores frame;
- **857 aa:** upstream-splice product, matching the RefSeq `NM_001435440.1` coding sequence;
- **486 aa:** reference-allele NMD-annotated product from `ENST00000572111.1`.

The canonical short SRL product is **473 aa** (`ENST00000399609.7` / UniProt `Q86TD4`).

However, the original concern is valid: **a shared or retained-region peptide does not establish an intact proteoform**. Tryptic PRM provides strong candidate peptides for the 932- and 486-aa products, but no suitable zero- or one-missed-cleavage tryptic peptide unique to the 857-aa junction was identified under the protocol's 7–35-aa window. The 857-aa product requires a separate junction-aware assay, such as AspN-PRM, plus orthogonal evidence of protein integrity.

## 1. Variant annotation lock

| Field | Locked representation |
|---|---|
| Assembly | GRCh38 / chromosome 16, SRL minus strand |
| Variant | rs58255304 |
| Conjecture shorthand | chr16:4,206,754 TC>T |
| Ensembl mapping | 16:4206755–4206759; CCCCC/CCC/CCCC on the plus strand |
| One-base DEL HGVS genomic | `NC_000016.10:g.4206759del` |
| One-base DEL HGVS transcript | `ENST00000572111.1:c.1411del` |
| One-base DEL protein consequence reported by Ensembl | `ENSP00000461179.1:p.Glu471ArgfsTer463` |
| Reference transcript | `ENST00000572111.1`, biotype `nonsense_mediated_decay` |
| Reference translation | `ENSP00000461179.1`, 486 aa |
| Short-form transcript | `ENST00000399609.7`, 473 aa |
| Upstream-splice RefSeq record | `NM_001435440.1`, coding `NP_001422369.1`, 857 aa |

The reference cDNA run contains five G bases. The one-base DEL used here removes cDNA position 1419, corresponding to `c.1411del` because the coding ATG begins at cDNA position 9.

**Orientation warning:** plus-strand C-run notation and minus-strand coding G-run notation must not be mixed. All assay files must declare whether coordinates are genomic, cDNA, CDS, or protein positions.

## 2. Product reconstruction

### 2.1 Reference INS product: 486 aa

Direct translation of `ENST00000572111.1` cDNA from its first ATG produces 486 aa before the stop codon and exactly matches the Ensembl reference protein. The predicted product shares the first 470 aa with the reconstructed 932-aa product and then has a distinct 16-aa C terminus.

### 2.2 One-base DEL product: 932 aa

Deleting cDNA position 1419 (`c.1411del`) from the reference transcript restores the reading frame. Translation produces **932 aa**, with the stop codon at codon 933.

The reconstructed sequence agrees with UniProt isoform `Q86TD4-1` in length and at the diagnostic C-terminal region. It differs at residues 294 and 296: GRCh38/RefSeq-derived `N294` and `S296`, versus `S294` and `A296` in the reviewed UniProt sequence. These differences do not affect the diagnostic peptides below, but they demonstrate why each donor haplotype must be sequenced rather than assuming one universal reference protein.

### 2.3 Upstream-splice product: 857 aa

Removing the 226-nt segment at `ENST00000572111.1` cDNA positions **1221–1446** restores frame and produces **857 aa**. The segment comprises 225 nt whose removal accounts for the 75-aa difference plus the reference-run base. The translated sequence exactly matches the `NM_001435440.1` / `NP_001422369.1` translation.

The 932- and 857-aa products share a 404-aa N-terminal prefix and a 453-aa C-terminal suffix. The 932-aa product contains a 75-aa segment absent from the 857-aa product.

### 2.4 Short product: 473 aa

The `ENST00000399609.7` translation is 473 aa and matches canonical UniProt `Q86TD4`. Long and short products cannot be distinguished by shared C-terminal peptides.

## 3. Diagnostic peptide map

Candidates below are sequence-derived, not evidence of experimental detectability. No candidate is accepted for confirmatory use until heavy-standard response, retention time, fragmentation, digestion recovery, matrix effects, and specificity pass the analytical gate.

| Product | Protease | Candidate peptide | Position | Interpretation |
|---|---|---|---|---|
| 932 aa | Trypsin | `AEEPEEGHQGR` | 461–471 | Within the 75-aa region absent from 857; unique among the four reconstructed SRL products |
| 932 aa | Trypsin | `ESPIIVAQEETEDANEEAPLR` | 472–492 | Spans the end of the retained region into the shared C terminus; unique among the four products |
| 486 aa | Trypsin | `AEEPEEGHQGEGESHHCCPGR` | 461–481 | Contains the frameshift-specific C-terminal sequence |
| 857 aa | AspN | `DPQEAEEPQEGGAPQEGGEPQEEETE` | 383–408 | Spans the 857-specific junction; long and acidic, so experimental observability is a material risk |
| 473 aa | Trypsin | `ALVLLGCLLASLLFSGQAEETEDANEEAPLR` | 3–33 | Spans the short-form N-terminal junction; long hydrophobic/acidic peptide requiring empirical validation |

### Human reviewed-proteome cross-check

A local sequence search was run against UniProt reviewed human proteins plus reviewed isoforms downloaded on 18 December 2026 (42,581 FASTA records). Both 932-aa tryptic candidates occurred only in `Q86TD4-1`; the 473-aa candidate occurred only in canonical `Q86TD4`. The 486- and 857-aa candidates were absent from that reviewed reference set, consistent with their reconstructed rather than curated status.

This is not a guarantee of uniqueness against every unreviewed, variant, or contaminant sequence. Search libraries used by the mass-spectrometry laboratory must additionally include common contaminants, edited-haplotype sequences, and all four reconstructed products.

## 4. Revised analytical gate

A confirmatory protein result requires all of the following:

1. **Sequence lock:** donor-specific haplotypes and expected proteoform sequences are frozen before assay development.
2. **At least two orthogonal 932-aa measurements:** two diagnostic peptides must give concordant quantitative estimates.
3. **Integrity evidence:** immunopurification followed by intact, top-down, middle-down, or equivalently validated size/sequence analysis must support the presence of the intact product. A retained-region peptide alone is insufficient.
4. **857-specific detection:** a junction-aware assay must directly detect the shortened product. Estimating 857 aa only as total SRL minus other products is not confirmatory.
5. **486-specific detection:** the reference-allele frameshift product must be sought explicitly rather than assumed absent from RNA annotation.
6. **Heavy-standard validation:** linearity, lower limit of quantification, carryover, digestion recovery, and matrix effects are established before genotype unblinding.
7. **Failure rule:** if intact-protein or junction-specific validation fails, the protein endpoint is **not evaluable**. RNA abundance must not be silently substituted as the primary protein endpoint.

## 5. Consequences for the protocol

- The primary endpoint is revised to **orthogonally confirmed full-length long SRL abundance**, not a single PRM peptide.
- The 857-aa fraction remains a key secondary endpoint but requires direct junction-aware detection.
- Assay feasibility is a pre-confirmatory gate and a required part of the grant's technical plan.
- Donor-specific missense differences and local haplotypes must be included in recombinant standards and rescue constructs.
- Analytical validation precedes any genotype-based biological interpretation.

## 6. Reproduction

Run:

```bash
python3 analysis/derive_srl_products.py --cache .cache/srl --output derived
```

The script downloads the public references, derives all four products, checks their lengths and junctions, verifies the 857-aa product against RefSeq, and emits diagnostic-peptide tables. Optional `--proteome` accepts a local FASTA for sequence-specificity checks.

## Sources

- Anthropic, Claude Conjecture 281: https://conjectures.claude.com/genome-gazing/281
- Ensembl transcript `ENST00000572111`: https://rest.ensembl.org/lookup/id/ENST00000572111?expand=1
- Ensembl transcript `ENST00000399609`: https://rest.ensembl.org/lookup/id/ENST00000399609?expand=1
- Ensembl Variant Recoder for rs58255304: https://rest.ensembl.org/variant_recoder/human/rs58255304
- RefSeq `NM_001435440.1`: https://www.ncbi.nlm.nih.gov/nuccore/NM_001435440.1
- UniProt `Q86TD4`: https://www.uniprot.org/uniprotkb/Q86TD4/entry
