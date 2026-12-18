# Exploratory splice-prediction triangulation for SRL rs58255304

**Run date:** 18 December 2026  
**Status:** completed exploratory computational analysis; not independent biological replication and not a confirmatory result  
**Protocol effect:** none — PREREG v1.2, H1–H4, endpoints, and decision rules are unchanged

## Input and coordinate lock

All predictors used the same GRCh38/hg38 deletion:

```text
chr16:4206754 TC>T
NC_000016.10:g.4206759del
```

The FASTA REF check returned `TC` at the VCF anchor. The VCF representation remains left-anchored; HGVS places the deleted base at the rightmost equivalent position in the homopolymer.

The reconstructed upstream-splice route removes 226 nt at `chr16:4206727–4206952`, producing the junction `chr16:4204634–4206952:-`. The corresponding alternative exon starts at `chr16:4206953`, which is the `+199` position reported by SpliceAI and Pangolin relative to the VCF anchor. No manual coordinate shift was applied.

A ±500-nt scoring window was chosen because the target donor is 199 nt from the VCF anchor and would be missed by the predictors' default ±50-nt window. SpliceAI and Pangolin were run in **raw/unmasked mode**, as recommended for alternative-splicing analysis.

## Reference and annotation provenance

| Component | Version / source | Role |
|---|---|---|
| Reference | UCSC hg38 `chr16.fa.gz`, GRCh38 coordinates | Shared REF/ALT sequence for all models |
| Full annotation | GENCODE v38, Ensembl 104 | Source of the committed SRL-only gene/transcript/exon GTF |
| SpliceAI | 1.3.1; bundled GENCODE v24 canonical `grch38.txt` | Donor/acceptor probabilities and delta scores |
| Pangolin | 1.0.2; official commit `5cf94b8db938c658391b4305cd7ce33297d44ff7` | P(splice), standard cross-tissue CLI and per-tissue extraction |
| Pangolin annotation | GENCODE v38 `Ensembl_canonical`; SRL canonical `ENST00000399609.7` | gffutils database built with the official `create_db.py` |
| MMSplice | 2.3.0; GENCODE v38 SRL GTF with all three included transcripts | Exon-level `delta_logit_psi` and module scores |

The SpliceAI and Pangolin canonical annotations do not contain the `ENST00000572111.1` exon `4206727–4208104`; this is why raw scores are essential for the alternative-splicing question. MMSplice did score that exon because the SRL-only GTF retained all three annotated transcripts.

SHA-256 checksums and download URLs are in `splice_input_manifest.json`. Exact package versions are in `requirements-splice.txt` and `splice_provenance.json`. The committed compact GTF retains only gene/transcript/exon features; Pangolin and MMSplice outputs were verified as byte-identical to runs using the full SRL feature set.

## Main result: directional convergence at the upstream donor

Values below are ALT/DEL relative to REF/INS. Scores from different models have different meanings and must not be compared as if they were calibrated effect sizes.

| Model / context | REF output | DEL output | Effect | Interpretation |
|---|---:|---:|---:|---|
| SpliceAI, upstream donor `chr16:4206953` | 0.443341 | 0.301954 | −0.141387 donor probability | Lower predicted donor strength for DEL |
| Pangolin heart, same position | 0.160918 | 0.120462 | −0.040456 splice probability | Lower predicted splice strength for DEL |
| Pangolin liver, same position | 0.147015 | 0.136949 | −0.010067 | Same direction, smaller magnitude |
| Pangolin brain, same position | 0.178419 | 0.141313 | −0.037106 | Same direction |
| Pangolin testis, same position | 0.238360 | 0.174016 | −0.064343 | Same direction; largest tissue loss |
| AlphaGenome 2, cardiac muscle cell, observed total RNA | 0.744723 | 0.709166 | −0.048922 log(DEL/REF) | Lower predicted target-junction count |
| AlphaGenome 2, left ventricle, observed GTEx polyA | 0.206815 | 0.163674 | −0.233943 | Lower predicted target-junction count |
| AlphaGenome 2, regular cardiac myocyte, observed total RNA | 0.001904 | 0.001619 | −0.162698 | Same direction, but very low-count and fragile |

Thus, the direction at the reconstructed upstream junction is **consistent across AlphaGenome 2, SpliceAI, and all four Pangolin tissue outputs**. This is computational triangulation of a model hypothesis, not evidence that the junction changes in human cardiomyocytes.

The standard Pangolin CLI reports the most extreme change across heart/liver/brain/testis rather than a heart-specific or cross-tissue mean. At `+199`, its rounded loss is `−0.06`, driven by testis. The full-precision per-tissue table prevents this value from being mislabeled as a cardiac effect.

## Competing full-exon donor signal

The strongest Pangolin change in the prespecified window is not the target loss but a **gain at `−27`, `chr16:4206727`**, the full-exon donor boundary:

| Model / context | REF | DEL | DEL − REF |
|---|---:|---:|---:|
| SpliceAI donor | 0.612889 | 0.650639 | +0.037750 |
| Pangolin heart P(splice) | 0.247467 | 0.424429 | +0.176961 |
| Pangolin liver | 0.237302 | 0.378333 | +0.141030 |
| Pangolin brain | 0.244896 | 0.451184 | +0.206288 |
| Pangolin testis | 0.370675 | 0.590541 | +0.219866 |

The standard Pangolin CLI therefore reports a maximum gain of `+0.22` at `−27` and a maximum loss of `−0.06` at `+199`. Increased full-exon donor strength together with decreased upstream-donor strength is directionally compatible with the proposed INS-versus-DEL isoform balance, but the two model families differ markedly in magnitude. Neither output estimates isoform proportions directly.

## MMSplice result is not a direct test of the upstream junction

MMSplice returned one scored exon:

```text
transcript: ENST00000572111.1
exon: chr16:4206726-4208104:- (native MMSplice interval notation)
region: exonic
delta_logit_psi: +0.0266048
pathogenicity: 0.406614
efficiency: -0.058149
```

The main `delta_logit_psi` is near zero and far from the documentation's absolute value of 2 used to describe strong effects. It does **not** measure usage of the reconstructed upstream junction and therefore neither confirms nor refutes the SpliceAI/Pangolin donor findings. The auxiliary pathogenicity and efficiency columns are retained as raw output but are not calibrated endpoints for this conjecture.

## Masking and indel-alignment sensitivity

- Raw SpliceAI: `DS_DL = 0.14`, `DP_DL = +199`.
- Masked SpliceAI: `DS_DL = 0.00`; the full-exon donor gain remains `DS_DG = 0.04`.
- Raw Pangolin: maximum loss `−0.06` at `+199`; maximum gain `+0.22` at `−27`.
- Masked Pangolin: the `+199` loss is zeroed; the `−27` gain remains because this donor is absent from the canonical annotation.

Masking therefore removes the key upstream-donor loss. It is a pathogenicity-oriented sensitivity analysis, not an appropriate primary representation of this alternative-splicing hypothesis.

Both SpliceAI and Pangolin insert zero-valued ALT output at the deleted base during per-base indel alignment. The resulting loss at `+1` is a **padding artifact**, not a biological splice prediction. It is flagged in the per-base files and excluded from mechanistic interpretation.

## What this analysis does and does not establish

It supports prioritizing the locked upstream junction for direct RNA assays. It does not establish:

- differential SRL RNA processing in real cells or human myocardium;
- production or stability of the 857-aa protein;
- a change in SERCA2a abundance or calcium handling;
- statistical significance, clinical relevance, or a geroprotective effect.

The predictors are independent software/model families, but not independent biological experiments. Shared reference annotations, related sequence-to-splice assumptions, overlapping training resources, and the absence of matched indel controls limit the strength of triangulation. Low AlphaGenome target counts are particularly fragile. Model agreement must not be described as independent experimental replication.

## Required next controls

1. Run prespecified length-matched one-base deletion controls in nearby sequence with comparable baseline donor strength, plus local negative and known splice-positive controls.
2. Keep REF/ALT outputs, model versions, annotation versions, and indel-alignment rules for every control; do not select controls after seeing the target result.
3. Compare the target junction with public junction reads and long-read RNA evidence, then test it prospectively with junction-specific RT-PCR/ddPCR and long-read sequencing.
4. Preserve the distinction between RNA processing, proteoform production, SERCA2a function, and geroscience interpretation.

## Reproduction

Use Python 3.11. The tested legacy-compatible interval stack is `pyranges==0.0.125`, `ncls==0.0.68`, and `sorted-nearest==0.0.39`; newer combinations produced an integer-dtype error in MMSplice. Pangolin is installed from the official source commit, not the unrelated PyPI package named `pangolin`.

```bash
python3.11 -m venv .venv-splice
. .venv-splice/bin/activate
python -m pip install 'setuptools<58' wheel
python -m pip install -r analysis/model_predictions/splice_triangulation/requirements-splice.txt
python -m pip install --no-build-isolation pyvcf==0.6.8
python -m pip install torch==2.2.2+cpu --index-url https://download.pytorch.org/whl/cpu

git clone https://github.com/tkzeng/Pangolin.git
cd Pangolin
git checkout 5cf94b8db938c658391b4305cd7ce33297d44ff7
python -m pip install .
cd ..

# Download and verify the shared reference using splice_input_manifest.json.
curl -L https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr16.fa.gz -o chr16.fa.gz
gzip -dc chr16.fa.gz > chr16.fa
```

From the repository root, with the virtual environment activated:

```bash
D=analysis/model_predictions/splice_triangulation

# Build the canonical-transcript database with Pangolin's official script:
python "$(command -v create_db.py)" "$D/inputs/gencode.v38.SRL.gtf"

spliceai -I "$D/inputs/rs58255304.vcf" \
  -O "$D/raw/spliceai_rs58255304.vcf" -R chr16.fa -A grch38 -D 500 -M 0
spliceai -I "$D/inputs/rs58255304.vcf" \
  -O "$D/raw/spliceai_rs58255304_masked.vcf" -R chr16.fa -A grch38 -D 500 -M 1

pangolin "$D/inputs/rs58255304.csv" chr16.fa "$D/inputs/gencode.v38.SRL.db" \
  "$D/raw/pangolin_rs58255304" -d 500 -m False
pangolin "$D/inputs/rs58255304.csv" chr16.fa "$D/inputs/gencode.v38.SRL.db" \
  "$D/raw/pangolin_rs58255304_masked" -d 500 -m True

python "$D/run_mmsplice.py" --gtf "$D/inputs/gencode.v38.SRL.gtf" \
  --reference chr16.fa --vcf "$D/inputs/rs58255304.vcf" \
  --output "$D/raw/mmsplice_rs58255304.csv"

python "$D/extract_spliceai_per_base.py" --reference chr16.fa \
  --output "$D/spliceai_rs58255304_per_base.csv"
python "$D/pangolin_per_tissue.py" --reference chr16.fa \
  --output "$D/pangolin_rs58255304_per_tissue.csv"
python "$D/compare_splice_predictions.py"
```

The committed Pangolin files contain the standard CLI extrema. To repeat the full per-site masked audit, add `-s 0`; the target `+199` loss is then explicitly zeroed. The large all-sites raw track is not committed.

The PyVCF 0.6.8 VCF writer is incompatible with the tested modern Python runtime. Pangolin was therefore run through its officially supported CSV route; this changes neither the variant nor the model outputs.

## File map

- `inputs/` — locked VCF/CSV and SRL GTF.
- `splice_input_manifest.json` — source URLs, reference checks, and SHA-256 values.
- `requirements-splice.txt`, `splice_provenance.json` — environment and model provenance.
- `raw/` — unmodified CLI model outputs.
- `extract_spliceai_per_base.py`, `pangolin_per_tissue.py` — regenerate full-precision REF/ALT tracks locally; the large tracks are not committed.
- `splice_prediction_comparison.csv` — committed, validated model-specific summary with full-precision values at the prespecified sites; scales are not interchangeable.
- `compare_splice_predictions.py` — after regenerating both tracks, asserts raw/full-precision concordance, masking behavior, target direction, and the MMSplice near-zero result.
