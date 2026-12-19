# Stage 0 feasibility — SRL long-exon donor competition in public RNA-seq

**Query date:** 19 December 2026
**Source:** Snaptron `srav3h`, the public SRA junction index
**Status:** exploratory analysis of third-party public data; no PREREG change
**Evidence label:** computational reproducibility, not biological replication

This package addresses the first risk in the grant risk register: whether the long SRL exon is expressed at all in the hiPSC-cardiomyocyte model on which H1 and H2 depend. It is not a measurement of any donor line used in this study, and it does not modify PREREG v1.2, H1–H4, endpoints, or decision rules.

## What is measured

Three competing 5′ splice sites share one acceptor at `chr16:4,204,634` (GRCh38, minus strand). The donor choice among them is exactly the molecular event Conjecture 281 describes, so it can be observed directly in public RNA-seq rather than inferred.

| Junction | Snaptron coordinates | Product | Annotated | Samples | Reads |
|---|---|---|---:|---:|---:|
| `J_full_exon` | `chr16:4204635-4206726:-` | full long exon → **932 aa** (DEL) / **486 aa** (INS) | yes | 5,544 | 74,582 |
| `J_bypass` | `chr16:4204635-4206952:-` | upstream bypass → **857 aa** | yes | 3,853 | 28,256 |
| `J_short_form` | `chr16:4204635-4242006:-` | long exon skipped → short isoform | yes | 11,370 | 491,779 |

All three are annotated junctions, so this is not a novel-junction artifact. Snaptron reports the first intronic base, so its `4204635` denotes the boundary this repository writes as `4204634`; that is the coordinate-convention difference the [evidence audit](../evidence_audit/conjecture_281_evidence_audit.md) already flagged for the FUSION endpoint, not a discrepancy.

## Result 1 — the splice-route biology is preserved in hiPSC-CM

Conditioning on samples with at least 20 SRL junction reads, so that library depth cancels within the gene:

| Metric | iPSC/ESC-derived CM (n = 57) | Adult heart / myocardium (n = 1,377) |
|---|---:|---:|
| Long-exon share, `(full+bypass)/all` | **18.79%** | **18.78%** |
| Bypass share, `bypass/(full+bypass)` | 32.11% | 28.19% |
| Median per-sample bypass fraction | **0.250** | **0.250** |

The long-exon share agrees to two decimal places, and the per-sample bypass fraction has the same median in both groups. A Mann–Whitney test on the per-sample fraction gives **p = 0.154**: no detectable difference in donor choice.

The pooled per-read Fisher test gives p = 0.036, and is reported in the JSON only to show the size of the distortion. Treating reads as independent units is pseudoreplication, the same error the evidence audit flags in the conjecture's own read-level counts, so the per-sample test governs.

**Interpretation.** The competing-donor mechanism operates in hiPSC-cardiomyocytes in the same proportions as in adult myocardium. The model is not biologically disqualified for the H1 endpoint.

## Result 2 — the binding constraint is depth, not biology

| Group | n | % with any long-exon read | Median SRL junction depth | % at depth ≥ 20 |
|---|---:|---:|---:|---:|
| Adult heart / myocardium | 1,546 | 93.5% | **82.5** | 89.1% |
| Skeletal muscle | 1,997 | 80.8% | 47 | 72.7% |
| Fetal heart | 86 | 84.9% | 44 | 67.4% |
| **iPSC/ESC-derived CM** | **707** | **53.8%** | **2** | **8.1%** |
| iPSC/ESC (non-CM) | 939 | 23.3% | 2 | 3.7% |

Standard RNA-seq yields a median of two SRL junction reads per hiPSC-CM sample, and fewer than one in twelve samples reaches a depth at which splice-route proportions can be estimated at all.

Note that **fetal heart tissue sits close to adult tissue**, not close to hiPSC-CM. The shortfall therefore cannot be explained by developmental stage alone; it is a property of the hiPSC-CM preparation, which bears on purity, dissociation, and culture format as much as on maturity.

Maturation helps, but does not close the gap. Splitting hiPSC-CM samples on maturation-associated keywords in their metadata:

| | n | % at depth ≥ 20 | Median depth |
|---|---:|---:|---:|
| Maturation keyword present | 73 | 21.9% | 4 |
| Absent | 634 | 6.5% | 2 |

A roughly threefold enrichment from a crude text heuristic is suggestive, not a protocol recommendation.

## Consequences for the protocol

1. **The choice of junction-specific digital PCR is now quantitatively justified.** At a median of two junction reads per sample, bulk RNA-seq cannot support the native-locus RNA endpoint, whatever the sequencing budget. The registered decision to use sequence-locked junction dPCR with allele-matched templates is a requirement rather than a preference, and the Stage 0 gate should be powered against the depth distribution above, not against adult-tissue intuition.

2. **The protein endpoint gets harder, not easier.** Low transcript abundance propagates to the 932-aa and 857-aa proteoforms, and H2 already carries the heaviest analytical risk: two sequence-specific 932-aa readouts, direct 857-junction detection, and a separate intact or size-resolved method. This result strengthens the case for treating the Stage 0 minigene as a parallel line of evidence rather than a fallback, since it yields a mechanistic answer independent of native expression level.

3. **A public calibration dataset exists.** The study *"A Comparative Assessment of iPSC Derived Cardiomyocytes with Heart Tissues in Humans"* contributes 60 hiPSC-CM samples with 264 full-exon and 128 bypass reads, and compares hiPSC-CM against heart tissue directly. It is the natural external reference against which a host laboratory can calibrate expected Stage 0 yield before generating any data.

4. **The maturation and purity criteria in Stage 0 remain prospective.** Nothing here authorizes a specific maturation protocol, culture age, or purity threshold. Those must still be locked with the host laboratory before unblinding.

## Limits

- Snaptron junction counts are not normalized to library size. Absolute depth comparisons across groups are confounded by sequencing depth; shares computed within SRL are not, which is why the primary comparison is depth-conditioned and ratio-based.
- A sample appears in a junction record only if it has at least one read there. This inflates the apparent long-exon share in the lowest depth bins by selection, visible in `depth_distribution.csv`, and is why bins below 20 reads are not used for inference.
- Group labels come from keyword matching over free-text SRA metadata and are approximate. Misclassification is certain at the margins.
- These are third-party donor lines, differentiation protocols, and library preparations, not the two donor backgrounds this study will use.
- Snaptron is a dynamic resource. A later run may index more samples; a changed result is a new dated analysis, not a silent replacement of this one.

## Reproduction

```bash
python3 -m pip install -r analysis/requirements.txt
python3 analysis/stage0_feasibility/srl_junction_feasibility.py
```

The script queries Snaptron, resolves the three junctions, fetches sample metadata in batches, classifies samples, and writes `srl_junction_samples.csv`, `group_summary.csv`, `depth_distribution.csv`, `junction_feasibility.json`, and `provenance.json`. Network responses are cached under `.cache/`, which is not committed. Output checksums are locked in `provenance.json` and verified by `analysis/consistency_tests.py`.
